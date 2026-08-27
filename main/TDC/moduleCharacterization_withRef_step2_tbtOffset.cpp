#include "interface/AnalysisUtils.h"
#include "interface/Na22SpectrumAnalyzer.h"
#include "interface/Na22SpectrumAnalyzerSingleBar_TOFHIR2.h"
#include "interface/Co60SpectrumAnalyzer_2Peaks.h"
#include "interface/FitUtils.h"
#include "interface/SetTDRStyle.h"
#include "interface/referenceCharacterization_helper.h"
#include "CfgManager/interface/CfgManager.h"
#include "CfgManager/interface/CfgManagerT.h"

#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <time.h>
#include <stdio.h>
#include <sys/stat.h>
#include <stdlib.h>
#include <algorithm>
#include <iterator>
#include <filesystem>
#include <limits>

#include "TFile.h"
#include "TChain.h"
#include "TH1F.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TGraphErrors.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TLegend.h"
#include "TSpectrum.h"


// ------ MAIN --------
// --------------------
int main(int argc, char** argv)
{
  setTDRStyle();
  gStyle->SetOptStat(1111);
  gErrorIgnoreLevel = kError;
  typedef std::numeric_limits<double> dbl;
  std::cout.precision(dbl::max_digits10);
  if( argc < 2 )
  {
    std::cout << ">>> code usage:   " << argv[0] << " configFile.cfg" << std::endl;
    return -1;
  }

  // fixed values
  float minEnergyRatio = 0.5;
  float maxEnergyRatio = 1.5;
  int nbins = 400;
  int nbins2d = 100;
  int nbinsProf = 50;
  float minT = -3.0e3;
  float maxT = 0.;
  bool optional_plots = false;
  
  // - parse the config file
  CfgManager opts;
  opts.ParseConfigFile(argv[1]);
  std::string plotDir = opts.GetOpt<std::string>("Output.plotDir");
  std::vector<float> Vov = opts.GetOpt<std::vector<float> >("Plots.Vov");
  std::vector<int> energyMins = opts.GetOpt<std::vector<int> >("Plots.energyMins");
  std::vector<int> energyMaxs = opts.GetOpt<std::vector<int> >("Plots.energyMaxs");
  std::string minEnergiesFileName = opts.GetOpt<std::string>("Cuts.minEnergiesFileName");
  const int selectedVth = opts.GetOpt<int>("Cuts.selectedVth");
  std::string refFileName= opts.GetOpt<std::string>("Output.refFileName");
  std::vector<int> barList = opts.GetOpt<std::vector<int> >("Plots.barList");
  const std::string tbtOffsetFileName = opts.GetOpt<std::string>("Input.tbt_offset");



  // ==========================================================
  // Optional TBT channel-offset correction
  // ==========================================================

  TBTOffsetMap tbtOffsetMap;

  bool applyTBTOffsetCorrection = false;

  if(!tbtOffsetFileName.empty() && tbtOffsetFileName != "0")
  { 
  const bool offsetsLoaded = ReadTBTOffsets(tbtOffsetFileName,tbtOffsetMap);

  if(!offsetsLoaded)
  {
    std::cerr
      << "[ERROR] TBT offset correction was requested, "
      << "but the offset file could not be loaded:\n"
      << tbtOffsetFileName
      << std::endl;

    return -1;
  }

  // Check every expected DUT channel explicitly
  for(int barID = 0; barID < 16; ++barID)
  {
    for(const std::string side : {"L","R"})
    {
      const auto key = std::make_pair(barID,side);

      if(tbtOffsetMap.find(key) == tbtOffsetMap.end())
      {
        std::cerr
          << "[ERROR] Missing TBT offset for DUT bar "
          << barID
          << ", side "
          << side
          << std::endl;

        return -1;
      }
    }
  }

  applyTBTOffsetCorrection = true;

  std::cout
    << "[INFO] TBT offset correction ENABLED\n"
    << "       Calibration file: "
    << tbtOffsetFileName
    << "\n       Loaded offsets: "
    << tbtOffsetMap.size()
    << std::endl;
}
else
{
  std::cout << "[INFO] TBT offset correction DISABLED" << std::endl;
} 

//------------------------------------------------------------



  std::filesystem::create_directories(plotDir);
  const std::vector<std::string> LRLabels = {"L","R","L-R"};
  std::map<float,int> map_energyMins;
  std::map<float,int> map_energyMaxs;
  for(unsigned int ii = 0; ii < Vov.size(); ++ii) {
    map_energyMins[Vov[ii]] = energyMins[ii];
    map_energyMaxs[Vov[ii]] = energyMaxs[ii];
  }
  
  // - read minimum energy for each bar from the minEnergies config file
  std::map < std::pair<int, float>, float> minE;
  std::cout << "> Reading minimum energy from :" <<minEnergiesFileName << std::endl;
  if( minEnergiesFileName != "" )
    {
      std::ifstream minEnergiesFile;
      minEnergiesFile.open(minEnergiesFileName);
      if(!minEnergiesFile.is_open()) {
	std::cerr << "[ERROR] Cannot open file: " << minEnergiesFileName << std::endl;
	return -1; }
      std::string line;
      int bar;
      float ov;
      float value;
      while (getline(minEnergiesFile, line)) {
	if (line.empty()) continue;
	std::istringstream ss(line);
	if( !(ss >> bar >> ov >> value) ) {
	  std::cout <<"[ERROR] Corrupted line in min energy file" <<std::endl;
	  continue;
	}       
	minE[std::make_pair(bar,ov)] = value;
      }
      // -- fill missing entries
      for (unsigned int iBar = 0; iBar < 16; ++iBar) {
	for (unsigned int ii = 0; ii < Vov.size(); ++ii) {
	  auto key = std::make_pair(iBar, Vov[ii]);
	  if (minE.find(key) == minE.end()) {
	    minE[key] = map_energyMins[Vov[ii]]; }
	}
      }
    }
  else
    {
      for(unsigned int iBar = 0; iBar < 16; ++iBar)
	for(unsigned int ii = 0; ii < Vov.size(); ++ii)
	  minE[std::make_pair(iBar, Vov[ii])] = map_energyMins[Vov[ii]];
    }

  // - open step1 file
  TFile* inFile = TFile::Open(refFileName.c_str(),"READ");
  if(!inFile || inFile->IsZombie()) {
    std::cerr << "[ERROR] Cannot open input file: " << refFileName << std::endl;
    return -1; }

  // - trees and labels
  std::map<std::string,TTree*> trees;
  std::vector<std::string> stepLabels;
  std::map<std::string,float> map_Vovs;
  std::map<std::string,float> map_ths;

  // - read ranges from the ref root file - dedicated tree
  TTree* rangeTree = dynamic_cast<TTree*>(inFile->Get("ranges"));
  std::map<std::string, std::map<int,std::vector<float>*>> ranges;
  if(!rangeTree) {
    std::cerr << "[ERROR] No ranges tree found\n";
    return -1; }
  int bar;
  int vth;
  float VovR;
  char LR[16];
  float rmin;
  float rmax;
  rangeTree->SetBranchAddress("bar",&bar);
  rangeTree->SetBranchAddress("vth",&vth);
  rangeTree->SetBranchAddress("Vov",&VovR);
  rangeTree->SetBranchAddress("LR",LR);
  rangeTree->SetBranchAddress("rmin",&rmin);
  rangeTree->SetBranchAddress("rmax",&rmax);
  for(Long64_t i=0; i<rangeTree->GetEntries(); ++i) {
    rangeTree->GetEntry(i);     
    int index = (10000 * int(VovR*100.)) + (100 * vth) + bar;      
    ranges[LR][index] = new std::vector<float>{rmin,rmax}; }
  
  // - loop on ROOT keys
  TIter next(inFile->GetListOfKeys());
  TObject* object = nullptr;  
  while((object = next()))
    {
      std::string name = object->GetName();
      // -- trees
      if(name.find("data_") != std::string::npos)
	{
	  TTree* tree = dynamic_cast<TTree*>(inFile->Get(name.c_str()));
	  if(!tree) continue;
	  std::vector<std::string> tokens = GetTokens(name,'_');	  
	  if(tokens.size() < 4) continue;
	  std::string label = Form("%s_%s_%s", tokens[1].c_str(), tokens[2].c_str(), tokens[3].c_str());
	  trees[label] = tree;
	}
      // -- histograms used only to recover Vov/th labels
      if(name.find("h1_energy_b") != std::string::npos)
	{
	  std::vector<std::string> tokens = GetTokens(name,'_');
	  if(tokens.size() < 5) continue;
	  std::string stepLabel = tokens[3] + "_" + tokens[4];
	  stepLabels.push_back(stepLabel);
	  std::string string_Vov = tokens[3];
	  string_Vov.erase(0,3);
	  std::string string_th = tokens[4];
	  string_th.erase(0,2);
	  map_Vovs[stepLabel] = atof(string_Vov.c_str());
	  map_ths[stepLabel] = atof(string_th.c_str());
	}
    }
  
  // - sort and remove duplicates
  std::sort(stepLabels.begin(),stepLabels.end());
  stepLabels.erase(std::unique(stepLabels.begin(),stepLabels.end()),stepLabels.end());
  // - define output files
  std::string outFileName = opts.GetOpt<std::string>("Output.outFileNameStep2");
  TFile* outFile = TFile::Open(outFileName.c_str(),"UPDATE");
  outFile->cd();
  
  // ========================
  // 1st loop 
  //  - build corrected reference time
  //  - apply energy correctons to the reference module time
  // =========================
  // - vars
  TF1* f;
  
  // 0a. DUT energy
  std::map<double,TH1F*> h1_eL;
  std::map<double,TH1F*> h1_eR;  
  std::map<double,TF1*> f_eL;
  std::map<double,TF1*> f_eR;

  // 0b. tdiff objects
  std::map<double,TH1F*>     h1_deltaT_tL_tR;
  std::map<double,TH1F*>     h1_eRatio;
  std::map<double,TF1*>      f_eRatio;
  std::map<double,TF1*>      f_LR;
  std::map<double,TProfile*> p1_deltaT_tL_tR_vs_eRatio;

  // 0c. phase histo
  std::map<double,TH1F*> h1_phaseAve;
  std::map<double,TH1F*> h1_phaseR;
  std::map<double,TH1F*> h1_phaseL;
  std::map<double,TH2F*> h2_phaseL_vs_phaseRefAve;
  std::map<double,TH2F*> h2_phaseR_vs_phaseRefAve;
  std::map<double,TH2F*> h2_phaseL_vs_phaseR;
  std::map<double,TProfile*> p1_phaseL_vs_phaseR;

  // 1. DUT - REF raw 
  // -    DUT module infos - tAverage REF 
  std::map<double,TH1F*> h1_deltaT_tL_tAveRef;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRef;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRef_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRef_vs_eR;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRef_vs_eAveRef;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRef_vs_eAveRef;

  // 2. DUT - REF_cor 
  // -    DUT module infos - tAverage REF corrected for TW
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_vs_eR;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_vs_eAveRef;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_vs_eAveRef;

  // 3. get DUT TW
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_vs_eL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_vs_eR;
  std::map<double,TF1*> f_LAve_eL;
  std::map<double,TF1*> f_RAve_eR;

  // 4. phase correction checks
  std::map<double,TProfile*> p1_qTL_vs_t1fineL;
  std::map<double,TProfile*> p1_qTR_vs_t1fineR;
  std::map<double,TH2F*> h2_qTL_vs_t1fineL;
  std::map<double,TH2F*> h2_qTR_vs_t1fineR;
  std::map<double,TProfile*> p1_qTL_vs_qTL_mod;
  std::map<double,TProfile*> p1_qTR_vs_qTR_mod;
  std::map<double,TH2F*> h2_qTL_vs_qTL_mod;
  std::map<double,TH2F*> h2_qTR_vs_qTR_mod;
  std::map<double,TProfile*> p1_DeltaTRaw_vs_qTL_mod;
  std::map<double,TProfile*> p1_DeltaTRaw_vs_qTR_mod;
  std::map<double,TH2F*> h2_DeltaTRaw_vs_qTL_mod;
  std::map<double,TH2F*> h2_DeltaTRaw_vs_qTR_mod;
  std::map<double,TProfile*> p1_t1fineL_vs_qTL;
  std::map<double,TProfile*> p1_t1fineR_vs_qTR;
  std::map<double,TH2F*> h2_t1fineL_vs_qTL;
  std::map<double,TH2F*> h2_t1fineR_vs_qTR;
  std::map<double,TProfile*> p1_t1fineL_ref_vs_qTL_ref;
  std::map<double,TProfile*> p1_t1fineR_ref_vs_qTR_ref;  
  std::map<double,TH2F*> h2_t1fineL_ref_vs_qTL_ref;
  std::map<double,TH2F*> h2_t1fineR_ref_vs_qTR_ref;  
  
  std::map<double,TProfile*> p1_DeltaT_raw_vs_t1fineL;
  std::map<double,TProfile*> p1_DeltaT_raw_vs_t1fineR;
  std::map<double,TH2F*> h2_DeltaT_raw_vs_t1fineL;
  std::map<double,TH2F*> h2_DeltaT_raw_vs_t1fineR;
  std::map<double,TH1F*> h1_Delta_qT1_L;
  std::map<double,TH1F*> h1_Delta_qT1_R;

  std::map<double,TProfile*> p1_t1fineL_vs_qTL_REF;
  std::map<double,TProfile*> p1_t1fineR_vs_qTR_REF;
  std::map<double,TH2F*> h2_t1fineL_vs_qTL_REF;
  std::map<double,TH2F*> h2_t1fineR_vs_qTR_REF; 


  std::map<double,TProfile*> p1_deltaT_tL_tR_vs_t1fineL;
  std::map<double,TH2F*> h2_deltaT_tL_tR_vs_t1fineL;


  // -- plots for tbt and slope studies
  std::map<double,TH1F*> h1_tbtRaw_L;
  std::map<double,TH1F*> h1_tbtRaw_R;
  std::map<double,TH1F*> h1_tbt_L;
  std::map<double,TH1F*> h1_tbt_R;
  std::map<double,TH2F*> h2_tbt_vs_energy_L;
  std::map<double,TH2F*> h2_tbt_vs_energy_R;
  std::map<double,TProfile*> p1_tbt_vs_energy_L;
  std::map<double,TProfile*> p1_tbt_vs_energy_R;
  std::map<double,TH2F*> h2_DeltaTime2_vs_energy_L;
  std::map<double,TH2F*> h2_DeltaTime2_vs_energy_R;
  std::map<double,TF1*> f_tbt_vs_energy_L;
  std::map<double,TF1*> f_tbt_vs_energy_R;
  std::map<double,TH1F*> h1_DeltaTime2_L;
  std::map<double,TH1F*> h1_DeltaTime2_R;
  std::map<double,TProfile*> p1_DeltaTime2_vs_energy_L;
  std::map<double,TProfile*> p1_DeltaTime2_vs_energy_R;  
  std::map<double,TF1*> f_DeltaTime2_vs_energy_L;
  std::map<double,TF1*> f_DeltaTime2_vs_energy_R;
  
  std::map<double,TH2F*> h2_deltaTL_tAveRefCor_vs_inv_Slope;
  std::map<double,TProfile*> p1_deltaTL_tAveRefCor_vs_inv_Slope;
  std::map<double,TF1*> f_deltaTL_tAveRefCor_vs_inv_Slope;
  std::map<double,TH2F*> h2_deltaTR_tAveRefCor_vs_inv_Slope;
  std::map<double,TProfile*> p1_deltaTR_tAveRefCor_vs_inv_Slope;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_vs_inv_Slope;  
  std::map<double,TH2F*> h2_slopeL_energyL;
  std::map<double,TProfile*> p1_slopeL_energyL;
  std::map<double,TH2F*> h2_slopeR_energyR;
  std::map<double,TProfile*> p1_slopeR_energyR;
  std::map<double,TH2F*> h2_slopeL_t1fineL;
  std::map<double,TProfile*> p1_slopeL_t1fineL;
  std::map<double,TH2F*> h2_slopeR_t1fineR;
  std::map<double,TProfile*> p1_slopeR_t1fineR;
  std::map<double,TH2F*> h2_slopeL_tbtL;
  std::map<double,TProfile*> p1_slopeL_tbtL;
  std::map<double,TH2F*> h2_slopeR_tbtR;
  std::map<double,TProfile*> p1_slopeR_tbtR;  
  std::map<double,TH1F*> h1_Slope_L;
  std::map<double,TH1F*> h1_Slope_R;

  // -- maps for TDC studies:
  std::map<int,T1FineRangeInfo> dutT1FineMap;
  std::map<int,T1FineRangeInfo> refT1FineMap;

  std::unordered_set<int> barSet(barList.begin(), barList.end());
  std::map<int,std::map<int,bool> > accept;
  for(auto& mapIt : trees)
    {
      ModuleEventWithRefClass* anEvent = new ModuleEventWithRefClass();
      mapIt.second -> SetBranchAddress("event",&anEvent);
      int nEntries = mapIt.second->GetEntries();
      for(int entry = 0; entry < nEntries; ++entry)
	{
	  if( entry%100000 == 0 ) {
	    std::cout << ">>> 1st loop: " << mapIt.first << " reading entry " << entry << " / " << nEntries << " (" << 100.*entry/nEntries << "%)" << "\r" << std::flush;
	  }
	  mapIt.second -> GetEntry(entry);      
	  if (!barSet.count(anEvent->barID)) continue;
	  
	  int index1( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) + anEvent->barID );
	  double index1_ref( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) );
	  double index1_TACID_REF_L( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) + (1000000*anEvent->tacID_L_ref) );
	  double index1_TACID_REF_R( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) + (1000000*anEvent->tacID_R_ref) );
	  
	  accept[index1][entry] = false;	  
	  int energyBinAverage = FindBin(0.5*(anEvent->energyL+anEvent->energyR),ranges["L-R"][index1])+1;
	  double  index2( 10000000*energyBinAverage+index1 );

	  //if(selectedVth >= 0 && anEvent->vth != selectedVth) continue;
	  //if(anEvent->tacID_L != 0 || anEvent->tacID_R != 0) continue;
	  //if(anEvent->barID != 7) continue;
	  if(anEvent->energyL < ranges["L"][index1]->at(0)) continue;
          if(anEvent->energyR < ranges["R"][index1]->at(0)) continue;

	  // ========== SELECTIONS ===========
	  double deltaTL        = anEvent->timeL_ref - (0.5*(anEvent->timeL     + anEvent->timeR));
	  double deltaTR        = anEvent->timeR_ref - (0.5*(anEvent->timeL     + anEvent->timeR));
	  double tAve_ref       = 0.5*( anEvent->timeL_ref     +  anEvent->timeR_ref     );
	  double deltaTL_AveRef = anEvent->timeL - tAve_ref;
	  double deltaTR_AveRef = anEvent->timeR - tAve_ref;
	  bool pass = PassSelection(anEvent, deltaTL, deltaTR, deltaTL_AveRef, deltaTR_AveRef, ranges, index1, anEvent->energyL, anEvent->energyR);
	  if (pass==false) continue;
	 
	  // =========== TCoarse transition SELECTIONS =========== 
	  //if(abs(anEvent->t1coarseL - anEvent->t1coarseL_ref) > 0.5 ) continue;
          //if(abs(anEvent->t1coarseR - anEvent->t1coarseR_ref) > 0.5 ) continue;
          //if(abs(anEvent->t1coarseL_ref - anEvent->t1coarseR_ref)) continue;
	  //if(abs(anEvent->t1coarseL - anEvent->t1coarseR)) continue;

	  accept[index1][entry] = true;
	  // =================================

	 // -- maps for TDC studies: 
	  UpdateT1FineMap(dutT1FineMap,anEvent->vth,anEvent->barID,0,anEvent->tacID_L,anEvent->t1fineL,anEvent->qT1L);
	  UpdateT1FineMap(dutT1FineMap,anEvent->vth,anEvent->barID,1,anEvent->tacID_R,anEvent->t1fineR,anEvent->qT1R);
          UpdateT1FineMap_REF(refT1FineMap,anEvent->vth,0,anEvent->tacID_L_ref,anEvent->t1fineL_ref,anEvent->qT1L_ref);
	  UpdateT1FineMap_REF(refT1FineMap,anEvent->vth,1,anEvent->tacID_R_ref,anEvent->t1fineR_ref,anEvent->qT1R_ref);

	  double index_tacID_L = index2 + 1000000000*(anEvent->tacID_L);
	  double index_tacID_R = index2 + 1000000000*(anEvent->tacID_R);
	  
/*
          if (anEvent->barID == 8 && anEvent->vth == 10 ) {
	   if(abs(anEvent->t1coarseL - anEvent->t1coarseL_ref) > 0.5 || abs(anEvent->t1coarseR - anEvent->t1coarseR_ref) > 0.5){	  
                  std::cout << "==================== EVENT DEBUG ====================\n";
                  std::cout << std::fixed << std::setprecision(3);
                  std::cout
                  << std::setw(15) << "t1fineL_ref:"        << std::setw(12) << anEvent->t1fineL_ref
                  << " | " << std::setw(15) << "t1fineR_ref:"        << std::setw(12) << anEvent->t1fineR_ref
                  << " | " << std::setw(15) << "Mean t1fine_ref:" << std::setw(12) << 0.5*(anEvent->t1fineL_ref + anEvent->t1fineR_ref)
                  << "\n";
                  std::cout
                  << std::setw(15) << "qT1_ref_L:" << std::setw(12) << anEvent->qT1L_ref
                  << " | " << std::setw(15) << "qT1_ref_R:" << std::setw(12) << anEvent->qT1R_ref
                  << "\n";
                  std::cout
                  << std::setw(15) << "t1coarse_ref_L:" << std::setw(12) << anEvent->t1coarseL_ref
                  << " | " << std::setw(15) << "t1coarse_ref_R:" << std::setw(12) << anEvent->t1coarseR_ref
                  << "\n";
		  std::cout
                  << std::setw(15) << "t1fine_DUT_L:"        << std::setw(12) << anEvent->t1fineL
                  << " | " << std::setw(15) << "t1fine_DUT_R:"        << std::setw(12) << anEvent->t1fineR
                  << "\n";
		  std::cout
                  << std::setw(15) << "qT1_DUT_L:" << std::setw(12) << anEvent->qT1L
                  << " | " << std::setw(15) << "qT1_DUT_R:" << std::setw(12) << anEvent->qT1R
                  << "\n";
                  std::cout
                  << std::setw(15) << "t1coarse_DUT_L:" << std::setw(12) << anEvent->t1coarseL
                  << " | " << std::setw(15) << " t1coarse_DUT_R:" << std::setw(12) << anEvent->t1coarseR
                  << "\n";
                  std::cout
                  << std::setw(15) << "t_ref_L:" << std::setw(12) << anEvent->timeL_ref
                  << " | " << std::setw(15) << "t_ref_R:" << std::setw(12) << anEvent->timeR_ref
                  << "\n";
                  std::cout
                  << std::setw(15) << "t_DUT_L:" << std::setw(12) << anEvent->timeL
                  << " | " << std::setw(15) << "t_DUT_R:" << std::setw(12) << anEvent->timeR
                  << "\n";
                  //std::cout
                  //<< std::setw(15) << "dT_corr_L:" << std::setw(12) << (deltaT_L_raw - TW_corr_L)
                  //<< " | " << std::setw(15) << "dT_corr_R:" << std::setw(12) << (deltaT_R_raw - TW_corr_R)
                  //<< "\n";
                  std::cout << "=====================================================\n\n";
	   }
    	  }	  
*/


	  if( !h1_eL.count(index2) )
	    {
	      std::string labelLR_energyBin(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage));

	      // --- 0a. DUT energy
	      h1_eL[index2] = new TH1F(Form("h1_eL_%s",labelLR_energyBin.c_str()),";energy_{L};Events",nbins, 0.,1024.);
	      h1_eR[index2] = new TH1F(Form("h1_eR_%s",labelLR_energyBin.c_str()),";energy_{R};Events",nbins, 0.,1024.);
	      
	      // --- 0a. DUT time difference
	      h1_eRatio[index2] = new TH1F(Form("h1_eRatio_%s",labelLR_energyBin.c_str()),";energy_{L}/energy_{R};Events",nbins, minEnergyRatio, maxEnergyRatio);
	      h1_deltaT_tL_tR[index2] = new TH1F(Form("h1_deltaT_tL_tR_%s",labelLR_energyBin.c_str()),";t_{L} - t_{R}; Events",nbins, -1000, 1000);
	      p1_deltaT_tL_tR_vs_eRatio[index2] = new TProfile(Form("p1_deltaT_tL_tR_vs_eRatio_%s",labelLR_energyBin.c_str()),";energy_{L}/energy_{R};t_{L} - t_{R}", nbinsProf, minEnergyRatio, maxEnergyRatio);	      
	      
	      // --- 0c. DUT phase
	      h1_phaseL[index2]   = new TH1F(Form("h1_phaseL_%s",     labelLR_energyBin.c_str()), ";phase_{L};Events"  ,nbins, 100.,1000.);
	      h1_phaseR[index2]   = new TH1F(Form("h1_phaseR_%s",     labelLR_energyBin.c_str()), ";phase_{R};Events"  ,nbins, 100.,1000.);
	      h1_phaseAve[index2] = new TH1F(Form("h1_phaseAve_%s",labelLR_energyBin.c_str()),    ";phase_{avg};Events",nbins, 100.,1000.);
              h2_phaseL_vs_phaseRefAve[index2] = new TH2F(Form("h2_phaseL_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{L}^{DUT};phase_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,0,1024);
	      h2_phaseR_vs_phaseRefAve[index2] = new TH2F(Form("h2_phaseR_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{R}^{DUT};phase_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,0,1024);
              h2_phaseL_vs_phaseR[index2] = new TH2F(Form("h2_phaseL_vs_phaseR_%s",labelLR_energyBin.c_str()), ";phase_{L}^{DUT};phase_{R}^{DUT};Events", nbins2d, 0, 1024, nbins2d,0,1024);
              p1_phaseL_vs_phaseR[index2] = new TProfile(Form("p1_phaseL_vs_phaseR_%s",labelLR_energyBin.c_str()),";phase_{L}^{DUT};phase_{R}^{DUT}", nbins2d, 0, 1024);

	      // --- 1. DUT - REF raw
	      h1_deltaT_tL_tAveRef[index2] = new TH1F(Form("h1_deltaT_tL_tAveRef_%s",labelLR_energyBin.c_str()),";t_{L} - t_{avg}^{REF}; Events",nbins, maxT,-minT);
	      h1_deltaT_tR_tAveRef[index2] = new TH1F(Form("h1_deltaT_tR_tAveRef_%s",labelLR_energyBin.c_str()),";t_{R} - t_{avg}^{REF}; Events",nbins, maxT,-minT);
	      h2_deltaT_tL_tAveRef_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRef_vs_eL_%s",labelLR_energyBin.c_str()), ";energy_{L};t_{L} - t_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);
	      h2_deltaT_tR_tAveRef_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRef_vs_eR_%s",labelLR_energyBin.c_str()), ";energy_{R};t_{R} - t_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);
	      h2_deltaT_tL_tAveRef_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tL_tAveRef_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{L} - t_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);
              h2_deltaT_tR_tAveRef_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tR_tAveRef_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{R} - t_{avg}^{REF};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);

	      // --- 2. DUT - REF with correction 
	      h1_deltaT_tL_tAveRefCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_%s",labelLR_energyBin.c_str()),";t_{L} - t_{avg}^{REF, cor}; Events",nbins, maxT,-minT);
	      h1_deltaT_tR_tAveRefCor[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_%s",labelLR_energyBin.c_str()),";t_{R} - t_{avg}^{REF, cor}; Events",nbins, maxT,-minT);
	      h2_deltaT_tL_tAveRefCor_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_vs_eL_%s",labelLR_energyBin.c_str()), ";energy_{L};t_{L} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tR_tAveRefCor_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_vs_eR_%s",labelLR_energyBin.c_str()), ";energy_{R};t_{R} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tL_tAveRefCor_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{L} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);
              h2_deltaT_tR_tAveRefCor_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{R} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, nbins2d,maxT,-minT);

	      // --- 3. get DUT TW 	      
	      p1_deltaT_tL_tAveRefCor_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L};t_{L} - t_{avg}^{REF, cor}",204,0,1023);
	      p1_deltaT_tR_tAveRefCor_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R};t_{R} - t_{avg}^{REF, cor}",204,0,1023);

	      // --- 4. phase correction checks:
	      h1_Delta_qT1_L[index2]  = new TH1F(Form("h1_Delta_qT1_L_%s", labelLR_energyBin.c_str()), ";#Delta qT1_{L};Events"  ,800, -2.,2.);
	      h1_Delta_qT1_R[index2]  = new TH1F(Form("h1_Delta_qT1_R_%s", labelLR_energyBin.c_str()), ";#Delta qT1_{R};Events"  ,800, -2.,2.);
              p1_deltaT_tL_tR_vs_t1fineL[index2]  = new TProfile(Form("p1_deltaT_tL_tR_vs_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L} - t_{R}",68,0.,1023.);
	      h2_deltaT_tL_tR_vs_t1fineL[index2]  = new TH2F(Form("h2_deltaT_tL_tR_vs_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L} - t_{R};Events", 68, 0., 1023.,nbins, -1000, 1000);

	      if (optional_plots){
	      p1_qTL_vs_t1fineL[index2] = new TProfile(Form("p1_qTL_vs_t1fineL_%s",labelLR_energyBin.c_str()),"",200,-10,6260.);
              p1_qTR_vs_t1fineR[index2] = new TProfile(Form("p1_qTR_vs_t1fineR_%s",labelLR_energyBin.c_str()),"",200,-10,6260.);
              h2_qTL_vs_t1fineL[index2] = new TH2F(Form("h2_qTL_vs_t1fineL_%s",labelLR_energyBin.c_str()),"",200,-10,6260., 68, 0., 1024.);
              h2_qTR_vs_t1fineR[index2] = new TH2F(Form("h2_qTR_vs_t1fineR_%s",labelLR_energyBin.c_str()),"",200,-10,6260., 68, 0., 1024.);

              p1_qTL_vs_qTL_mod[index2] = new TProfile(Form("p1_qTL_vs_qTL_mod_%s",labelLR_energyBin.c_str()),"",200,-10,6260.);
              p1_qTR_vs_qTR_mod[index2] = new TProfile(Form("p1_qTR_vs_qTR_mod_%s",labelLR_energyBin.c_str()),"",200,-10,6260.);
              h2_qTL_vs_qTL_mod[index2] = new TH2F(Form("h2_qTL_vs_qTL_mod_%s",labelLR_energyBin.c_str()),"",200,-10,6260., 200, 0., 2.);
              h2_qTR_vs_qTR_mod[index2] = new TH2F(Form("h2_qTR_vs_qTR_mod_%s",labelLR_energyBin.c_str()),"",200,-10,6260., 200, 0., 2.);

  	      p1_DeltaTRaw_vs_qTL_mod[index2] = new TProfile(Form("p1_DeltaTRaw_vs_qTL_mod_%s",labelLR_energyBin.c_str()),"",100,-10,6260.);
              p1_DeltaTRaw_vs_qTR_mod[index2] = new TProfile(Form("p1_DeltaTRaw_vs_qTR_mod_%s",labelLR_energyBin.c_str()),"",100,-10,6260.);
              h2_DeltaTRaw_vs_qTL_mod[index2] = new TH2F(Form("h2_DeltaTRaw_vs_qTL_mod_%s",labelLR_energyBin.c_str()),"",100,-10,6260., 2*nbins2d, maxT, -minT);
              h2_DeltaTRaw_vs_qTR_mod[index2] = new TH2F(Form("h2_DeltaTRaw_vs_qTR_mod_%s",labelLR_energyBin.c_str()),"",100,-10,6260., 2*nbins2d, maxT, -minT);

	      //p1_t1fineL_vs_qTL[index2] = new TProfile(Form("p1_t1fineL_vs_qTL_%s",labelLR_energyBin.c_str()),"",68,0,1024.);
	      //p1_t1fineR_vs_qTR[index2] = new TProfile(Form("p1_t1fineR_vs_qTR_%s",labelLR_energyBin.c_str()),"",68,0,1024.);
              //h2_t1fineL_vs_qTL[index2] = new TH2F(Form("h2_t1fineL_vs_qTL_%s",labelLR_energyBin.c_str()),"",68,0.,1024., 200, 0., 2.);
              //h2_t1fineR_vs_qTR[index2] = new TH2F(Form("h2_t1fineR_vs_qTR_%s",labelLR_energyBin.c_str()),"",68,0.,1024., 200, 0., 2.);

	      p1_t1fineL_ref_vs_qTL_ref[index1_ref] = new TProfile(Form("p1_t1fineL_ref_vs_qTL_ref_%s",labelLR_energyBin.c_str()),"",68,0,1024.);
              p1_t1fineR_ref_vs_qTR_ref[index1_ref] = new TProfile(Form("p1_t1fineR_ref_vs_qTR_ref_%s",labelLR_energyBin.c_str()),"",68,0,1024.);
              h2_t1fineL_ref_vs_qTL_ref[index1_ref] = new TH2F(Form("h2_t1fineL_ref_vs_qTL_ref_%s",labelLR_energyBin.c_str()),"",68,0.,1024., 200, 0., 2.);
              h2_t1fineR_ref_vs_qTR_ref[index1_ref] = new TH2F(Form("h2_t1fineR_ref_vs_qTR_ref_%s",labelLR_energyBin.c_str()),"",68,0.,1024., 200, 0., 2.);
	      }//optional_plots


	      // -- plots tbt and slope studies:
              h1_tbtRaw_L[index2] = new TH1F(Form("h1_tbtRaw_L_%s", labelLR_energyBin.c_str()), ";tbt_{L} Raw [ns];Counts"  ,4000,-10.,10.);
              h1_tbtRaw_R[index2] = new TH1F(Form("h1_tbtRaw_R_%s", labelLR_energyBin.c_str()), ";tbt_{R} Raw [ns];Counts"  ,4000,-10.,10.);

	      h1_tbt_L[index2] = new TH1F(Form("h1_tbt_L_%s", labelLR_energyBin.c_str()), ";tbt_{L} [ns];Counts"  ,4000,-10.,10.);
              h1_tbt_R[index2] = new TH1F(Form("h1_tbt_R_%s", labelLR_energyBin.c_str()), ";tbt_{R} [ns];Counts"  ,4000,-10.,10.);
              h2_tbt_vs_energy_L[index2] = new TH2F(Form("h2_tbt_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];tbt_{L} [ns];Events",100,0.,1024.,4000,-10.,10.);
	      h2_tbt_vs_energy_R[index2] = new TH2F(Form("h2_tbt_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];tbt_{R} [ns];Events",100,0.,1024.,4000,-10.,10.);
	      p1_tbt_vs_energy_L[index2] = new TProfile(Form("p1_tbt_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];tbt_{L} [ns]",100,0.,1024.); 
              p1_tbt_vs_energy_R[index2] = new TProfile(Form("p1_tbt_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];tbt_{R} [ns]",100,0.,1024.);

	      h2_DeltaTime2_vs_energy_L[index2] = new TH2F(Form("h2_DeltaTime2_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];#Delta Time2_{L} [ps];Events",204,0.,1023.,500,-5000.,5000.);
              h2_DeltaTime2_vs_energy_R[index2] = new TH2F(Form("h2_DeltaTime2_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];#Delta Time2_{R} [ps];Events",204,0.,1023.,500,-5000.,5000.);
	      p1_DeltaTime2_vs_energy_L[index2] =new TProfile(Form("p1_DeltaTime2_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];#Delta Time2_{L} [ps] ",204,0.,1023.);
	      p1_DeltaTime2_vs_energy_R[index2] =new TProfile(Form("p1_DeltaTime2_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];#Delta Time2_{R} [ps] ",204,0.,1023.);
	      h1_DeltaTime2_L[index2] = new TH1F(Form("h1_DeltaTime2_L_%s", labelLR_energyBin.c_str()), ";#Delta Time2_{L} [ps];Counts"  ,500,-5000.,5000.);
	      h1_DeltaTime2_R[index2] = new TH1F(Form("h1_DeltaTime2_R_%s", labelLR_energyBin.c_str()), ";#Delta Time2_{R} [ps];Counts"  ,500,-5000.,5000.);
	    

	                    
	      // --- Slope histogram:
              // -----------------------
              h1_Slope_L[index2] = new TH1F(Form("h1_Slope_L_%s", labelLR_energyBin.c_str()), ";slope_{L} [#mu A/ps];Events"  ,1200,-0.03,0.03);
              h1_Slope_R[index2] = new TH1F(Form("h1_Slope_R_%s", labelLR_energyBin.c_str()), ";slope_{R} [#mu A/ps];Events"  ,1200,-0.03,0.03);

	      // --- Delta T vs 1/slope:
	      // -----------------------
	      h2_deltaTL_tAveRefCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaTL_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ps/#mu A];t_{L} - t_{avg}^{REF, cor} [ps];Events",204,0.,1023.,500,-5000.,5000.);
              h2_deltaTR_tAveRefCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaTR_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ps/#mu A];t_{R} - t_{avg}^{REF, cor} [ps];Events",204,0.,1023.,500,-5000.,5000.);	      
	      p1_deltaTL_tAveRefCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaTL_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ps/#mu A];t_{L} - t_{avg}^{REF, cor} [ps] ",204,0.,1023.);
	      p1_deltaTR_tAveRefCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaTR_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ps/#mu A];t_{R} - t_{avg}^{REF, cor} [ps] ",204,0.,1023.);
              

	      // --- Slope vs energy:
              // -----------------------              	      
              h2_slopeL_energyL[index2] = new TH2F(Form("h2_slopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L} [#mu A/ps];Events",50,0.,1023.,1200,-0.03,0.03);	   
              h2_slopeR_energyR[index2] = new TH2F(Form("h2_slopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R} [#mu A/ps];Events",50,0.,1023.,1200,-0.03,0.03);
              p1_slopeL_energyL[index2] =new TProfile(Form("p1_slopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L} [#mu A/ps] ",50,0.,1023.);
	      p1_slopeR_energyR[index2] =new TProfile(Form("p1_slopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R} [#mu A/ps] ",50,0.,1023.);
  

              // --- Slope vs t1fine:
              // ----------------------- 	      
              h2_slopeL_t1fineL[index2] = new TH2F(Form("h2_slopeL_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L};slope_{L} [#mu A/ps];Events",68,0.,1023.,1200,-0.03,0.03);
	      h2_slopeR_t1fineR[index2] = new TH2F(Form("h2_slopeR_t1fineR_%s",labelLR_energyBin.c_str()),";t1fine_{R};slope_{R} [#mu A/ps];Events",68,0.,1023.,1200,-0.03,0.03);
	      p1_slopeL_t1fineL[index2] =new TProfile(Form("p1_slopeL_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L};slope_{L} [#mu A/ps] ",68,0.,1023.);
	      p1_slopeR_t1fineR[index2] =new TProfile(Form("p1_slopeR_t1fineR_%s",labelLR_energyBin.c_str()),";t1fine_{R};slope_{R} [#mu A/ps] ",68,0.,1023.);
  
	      // --- Slope vs tbt:
              // -----------------------
              h2_slopeL_tbtL[index2] = new TH2F(Form("h2_slopeL_tbtL_%s",labelLR_energyBin.c_str()),";tbt_{L} [ps];slope_{L} [#mu A/ps];Events",500,-100,2000,1200,-0.03,0.03);
	      h2_slopeR_tbtR[index2] = new TH2F(Form("h2_slopeR_tbtR_%s",labelLR_energyBin.c_str()),";tbt_{R} [ps];slope_{R} [#mu A/ps];Events",500,-100,2000,1200,-0.03,0.03);
              p1_slopeL_tbtL[index2] =new TProfile(Form("p1_slopeL_tbtL_%s",labelLR_energyBin.c_str()),";tbt_{L} [ps];slope_{L} [#mu A/ps] ",500,-100,2000.);
              p1_slopeR_tbtR[index2] =new TProfile(Form("p1_slopeR_tbtR_%s",labelLR_energyBin.c_str()),";tbt_{R} [ps];slope_{R} [#mu A/ps] ",500,-100,2000.);
	   
	    }
          
	  
	  if (optional_plots){
	  if( !p1_DeltaT_raw_vs_t1fineL.count(index_tacID_L) )
            {
              std::string labelL_energyBin_tacID(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d_tacID%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage, anEvent->tacID_L));
              p1_DeltaT_raw_vs_t1fineL[index_tacID_L] = new TProfile(Form("p1_DeltaT_raw_vs_t1fineL_%s",labelL_energyBin_tacID.c_str()),"",68,0,1023.);
              h2_DeltaT_raw_vs_t1fineL[index_tacID_L] = new TH2F(Form("h2_DeltaT_raw_vs_t1fineL_%s",labelL_energyBin_tacID.c_str()),"",68,0,1023., 2*nbins, maxT,-minT);

              p1_t1fineL_vs_qTL[index_tacID_L] = new TProfile(Form("p1_t1fineL_vs_qTL_%s",labelL_energyBin_tacID.c_str()),"",200,0,1024.);
              h2_t1fineL_vs_qTL[index_tacID_L] = new TH2F(Form("h2_t1fineL_vs_qTL_%s",labelL_energyBin_tacID.c_str()),"",200,0.,1024., 240, -0.4, 2.);
	      
	    }
          
	  if( !p1_DeltaT_raw_vs_t1fineR.count(index_tacID_R) )
            {
              std::string labelR_energyBin_tacID(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d_tacID%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage, anEvent->tacID_R));
              p1_DeltaT_raw_vs_t1fineR[index_tacID_R] = new TProfile(Form("p1_DeltaT_raw_vs_t1fineR_%s",labelR_energyBin_tacID.c_str()),"",68,0,1023.);
              h2_DeltaT_raw_vs_t1fineR[index_tacID_R] = new TH2F(Form("h2_DeltaT_raw_vs_t1fineR_%s",labelR_energyBin_tacID.c_str()),"",68,0,1023., 2*nbins, maxT,-minT);

              p1_t1fineR_vs_qTR[index_tacID_R] = new TProfile(Form("p1_t1fineR_vs_qTR_%s",labelR_energyBin_tacID.c_str()),"",200,0,1024.);
              h2_t1fineR_vs_qTR[index_tacID_R] = new TH2F(Form("h2_t1fineR_vs_qTR_%s",labelR_energyBin_tacID.c_str()),"",200,0.,1024., 240, -0.4, 2.);

	    }


          if( !p1_t1fineL_vs_qTL_REF.count(index1_TACID_REF_L) )
            {
              std::string labelL_tacID_REF(Form("Vov%.02f_th%02d_tacID%02d",anEvent->Vov,anEvent->vth, anEvent->tacID_L_ref));
              p1_t1fineL_vs_qTL_REF[index1_TACID_REF_L] = new TProfile(Form("p1_t1fineL_vs_qTL_REF%s",labelL_tacID_REF.c_str()),"",200,0,1024.);
              h2_t1fineL_vs_qTL_REF[index1_TACID_REF_L] = new TH2F(Form("h2_t1fineL_vs_qTL_REF%s",labelL_tacID_REF.c_str()),"",200,0.,1024., 240, -0.4, 2.);
            }


          if( !p1_t1fineR_vs_qTR_REF.count(index1_TACID_REF_R) )
            {
              std::string labelR_tacID_REF(Form("Vov%.02f_th%02d_tacID%02d",anEvent->Vov,anEvent->vth, anEvent->tacID_R_ref));
              p1_t1fineR_vs_qTR_REF[index1_TACID_REF_R] = new TProfile(Form("p1_t1fineR_vs_qTR_REF%s",labelR_tacID_REF.c_str()),"",200,0,1024.);
              h2_t1fineR_vs_qTR_REF[index1_TACID_REF_R] = new TH2F(Form("h2_t1fineR_vs_qTR_REF%s",labelR_tacID_REF.c_str()),"",200,0.,1024., 240, -0.4, 2.);
	    }

	  }//optional_plots



	  // -- average quantitites
	  double tAve_ref_cor    = 0.5*( anEvent->timeL_ref_cor +  anEvent->timeR_ref_cor );
	  double energyRefAve    = 0.5*( anEvent->energyL_ref   +  anEvent->energyR_ref   );  

	  // -- 2. DUT time - REFavg_cor
	  double deltaTL_AveRefCor = anEvent->timeL - tAve_ref_cor;
	  double deltaTR_AveRefCor = anEvent->timeR - tAve_ref_cor;

	  // ========================================================
          // TBT channel-offset correction
          //
          // anEvent->totL/R and the offsets are expressed in ns.
          // ========================================================

          double tbtOffsetL = 0.;
          double tbtOffsetR = 0.;
 
          if(applyTBTOffsetCorrection)
          {
          const auto keyL =std::make_pair(anEvent->barID,std::string("L"));
          const auto keyR =std::make_pair(anEvent->barID,std::string("R"));
    
          const auto offsetLIterator = tbtOffsetMap.find(keyL);
	  const auto offsetRIterator = tbtOffsetMap.find(keyR);
  
          if(offsetLIterator == tbtOffsetMap.end() || offsetRIterator == tbtOffsetMap.end())
          {
          std::cerr << "[ERROR] Missing TBT offset during event loop " << "for DUT bar "<< anEvent->barID << std::endl;     
	  
	  return -1;
	  }

          tbtOffsetL = offsetLIterator->second;
          tbtOffsetR = offsetRIterator->second;
	  } 

	  // Raw TBT values in ns
	  const double tbtLRaw = static_cast<double>(anEvent->totL);
	  const double tbtRRaw =static_cast<double>(anEvent->totR);
 
	  // Offset-corrected TBT values in ns
	  const double tbtLCor = tbtLRaw-tbtOffsetL;
	  const double tbtRCor = tbtRRaw-tbtOffsetR;


	  // -- 4. Additional plot for phase correction checks
	  long long qT_t0_L = anEvent->timeL % 6250;
          long long qT_t0_R = anEvent->timeR % 6250;

	  double DeltaTime2_L = deltaTL_AveRefCor + 1000*(tbtLCor);
          double DeltaTime2_R = deltaTR_AveRefCor + 1000*(tbtRCor);

/*
          // -- slope:
          double DAC_to_uA = 0.313;
          double delta_th_uA = (DAC_to_uA*(anEvent->vth - 10));
	  double tbtL_ps = 1000.*anEvent->totL;
          double tbtR_ps = 1000.*anEvent->totR;
          double slope_L = abs((delta_th_uA)/(tbtL_ps));
          double slope_R = abs((delta_th_uA)/(tbtR_ps));

	  const double invSlopeL = 1/slope_L;
          const double invSlopeR = 1/slope_R;
*/


	  // ========================================================
          // Local rising-edge slope estimate
          // ========================================================

          const double DACToMicroAmpere = 0.313;
          double deltaThreshold_uA = DACToMicroAmpere*static_cast<double>(anEvent->vth-10);
 
          // Raw TBT converted from ns to ps
          double tbtL_ps = 1000.*static_cast<double>(anEvent->totL);
          double tbtR_ps = 1000.*static_cast<double>(anEvent->totR);
 
          bool validSlopeL = false;
          bool validSlopeR = false;
 
          double signedSlopeL_uA_per_ps = 0.;
          double signedSlopeR_uA_per_ps = 0.;

          double absoluteSlopeL_uA_per_ps = 0.;
          double absoluteSlopeR_uA_per_ps = 0.;
 
          double invAbsoluteSlopeL_ps_per_uA = 0.;
          double invAbsoluteSlopeR_ps_per_uA = 0.;
 
          const double minimumDeltaThreshold_uA = 1.e-12;
          const double minimumDeltaTime_ps = 1.e-6;

          // ith2 = ith1 gives Delta threshold = 0:
          // inverse slope is undefined.
          if(std::abs(deltaThreshold_uA) > minimumDeltaThreshold_uA)
          {
            if(std::isfinite(tbtL_ps) && std::abs(tbtL_ps) > minimumDeltaTime_ps)
            {
              signedSlopeL_uA_per_ps = deltaThreshold_uA/tbtL_ps;
              absoluteSlopeL_uA_per_ps = std::abs(signedSlopeL_uA_per_ps);
	      invAbsoluteSlopeL_ps_per_uA = 1./absoluteSlopeL_uA_per_ps; 
     	      validSlopeL = std::isfinite(absoluteSlopeL_uA_per_ps) &&  std::isfinite(invAbsoluteSlopeL_ps_per_uA);
	    }   
 
	    if(std::isfinite(tbtR_ps) && std::abs(tbtR_ps) >  minimumDeltaTime_ps)
	    { 
              signedSlopeR_uA_per_ps = deltaThreshold_uA/tbtR_ps;
              absoluteSlopeR_uA_per_ps = std::abs(signedSlopeR_uA_per_ps);
              invAbsoluteSlopeR_ps_per_uA = 1./absoluteSlopeR_uA_per_ps;
              validSlopeR = std::isfinite(absoluteSlopeR_uA_per_ps) &&  std::isfinite(invAbsoluteSlopeR_ps_per_uA);
	    }
	  }


/*
          std::cout << "==================== EVENT DEBUG ====================\n";
                  std::cout << std::fixed << std::setprecision(3);
                  std::cout
                  << std::setw(15) << "timeL: "        << std::setw(12) << anEvent->timeL
                  << " | " << std::setw(15) << "DeltaTime1: " << std::setw(12) << deltaTL_AveRefCor
                  << "\n";	  
		  std::cout
                  << std::setw(15) << "totL: " << anEvent->totL << " | " << std::setw(15) << "DeltaTime2_L: " << DeltaTime2_L 
		  << " | " << std::setw(15) << "DeltaTime2_L - deltaTL_AveRefCor: " << DeltaTime2_L - deltaTL_AveRefCor 
		 << "\n";
*/

	  // -- fill histograms --
	 
	  // -- 0a. DUT energy
	  h1_eL[index2] -> Fill( anEvent->energyL );
	  h1_eR[index2] -> Fill( anEvent->energyR );
	 
	  // -- 0b. DUT time difference
	  h1_eRatio[index2] -> Fill(anEvent->energyL/anEvent->energyR);
	  h1_deltaT_tL_tR[index2] -> Fill(anEvent->timeL - anEvent->timeR);
	  p1_deltaT_tL_tR_vs_eRatio[index2] -> Fill(anEvent->energyL/anEvent->energyR, anEvent->timeL - anEvent->timeR);
	 
	  // -- 0c. phase
	  h1_phaseL[index2]   -> Fill( anEvent->t1fineL );
	  h1_phaseR[index2]   -> Fill( anEvent->t1fineR );
	  h1_phaseAve[index2] -> Fill( 0.5*(anEvent->t1fineL + anEvent->t1fineR) );
	  h2_phaseL_vs_phaseRefAve[index2] -> Fill (anEvent->t1fineL, 0.5*(anEvent->t1fineL_ref + anEvent->t1fineR_ref));
	  h2_phaseR_vs_phaseRefAve[index2] -> Fill (anEvent->t1fineR, 0.5*(anEvent->t1fineL_ref + anEvent->t1fineR_ref));
	  h2_phaseL_vs_phaseR[index2]-> Fill (anEvent->t1fineL, anEvent->t1fineR);
          p1_phaseL_vs_phaseR[index2]-> Fill (anEvent->t1fineL, anEvent->t1fineR);

	  // -- 1. DUT time - REFavg_raw
	  h1_deltaT_tL_tAveRef[index2] -> Fill( deltaTL_AveRef );
	  h1_deltaT_tR_tAveRef[index2] -> Fill( deltaTR_AveRef );
	  h2_deltaT_tL_tAveRef_vs_eL[index2]       -> Fill( anEvent->energyL,  anEvent->timeL - tAve_ref);
	  h2_deltaT_tR_tAveRef_vs_eR[index2]       -> Fill( anEvent->energyR,  anEvent->timeR - tAve_ref);
	  h2_deltaT_tL_tAveRef_vs_eAveRef[index2]  -> Fill( energyRefAve,      anEvent->timeL - tAve_ref);
	  h2_deltaT_tR_tAveRef_vs_eAveRef[index2]  -> Fill( energyRefAve,      anEvent->timeR - tAve_ref);

	  // -- 2. DUT time - REFavg_cor
	  h1_deltaT_tL_tAveRefCor[index2] -> Fill( deltaTL_AveRefCor );
	  h1_deltaT_tR_tAveRefCor[index2] -> Fill( deltaTR_AveRefCor );	 
	  h2_deltaT_tL_tAveRefCor_vs_eL[index2]       -> Fill( anEvent->energyL,  deltaTL_AveRefCor);
	  h2_deltaT_tR_tAveRefCor_vs_eR[index2]       -> Fill( anEvent->energyR,  deltaTR_AveRefCor);
	  h2_deltaT_tL_tAveRefCor_vs_eAveRef[index2]  -> Fill( energyRefAve,      deltaTL_AveRefCor);
	  h2_deltaT_tR_tAveRefCor_vs_eAveRef[index2]  -> Fill( energyRefAve,      deltaTR_AveRefCor);

	  // --- 3. get DUT TW 
	  p1_deltaT_tL_tAveRefCor_vs_eL[index2] -> Fill( anEvent->energyL, deltaTL_AveRefCor );
	  p1_deltaT_tR_tAveRefCor_vs_eR[index2] -> Fill( anEvent->energyR, deltaTR_AveRefCor );

	  // --- 4. phase correction checks
	  h1_Delta_qT1_L[index2] -> Fill ((anEvent->qT1L) - 0.5*(anEvent->qT1L_ref + anEvent->qT1R_ref));
	  h1_Delta_qT1_R[index2] -> Fill ((anEvent->qT1R) - 0.5*(anEvent->qT1L_ref + anEvent->qT1R_ref));
          p1_deltaT_tL_tR_vs_t1fineL[index2] -> Fill (anEvent->t1fineL, anEvent->timeL -anEvent->timeR);
	  h2_deltaT_tL_tR_vs_t1fineL[index2] -> Fill (anEvent->t1fineL, anEvent->timeL -anEvent->timeR); 
	   

          if (optional_plots){
	  p1_qTL_vs_t1fineL[index2] -> Fill (qT_t0_L, anEvent->t1fineL);
	  p1_qTR_vs_t1fineR[index2] -> Fill (qT_t0_R, anEvent->t1fineR);
          h2_qTL_vs_t1fineL[index2] -> Fill (qT_t0_L, anEvent->t1fineL);
          h2_qTR_vs_t1fineR[index2] -> Fill (qT_t0_R, anEvent->t1fineR);	  
          
          p1_qTL_vs_qTL_mod[index2] -> Fill (qT_t0_L, anEvent->qT1L);
	  p1_qTR_vs_qTR_mod[index2] -> Fill (qT_t0_R, anEvent->qT1R);
          h2_qTL_vs_qTL_mod[index2] -> Fill (qT_t0_L, anEvent->qT1L);
          h2_qTR_vs_qTR_mod[index2] -> Fill (qT_t0_R, anEvent->qT1R);
         
	  p1_DeltaTRaw_vs_qTL_mod[index2] -> Fill (qT_t0_L, deltaTL_AveRefCor);
	  p1_DeltaTRaw_vs_qTR_mod[index2] -> Fill (qT_t0_R, deltaTR_AveRefCor);
	  h2_DeltaTRaw_vs_qTL_mod[index2] -> Fill (qT_t0_L, deltaTL_AveRefCor);
          h2_DeltaTRaw_vs_qTR_mod[index2] -> Fill (qT_t0_R, deltaTR_AveRefCor);

	 // p1_t1fineL_vs_qTL[index2] -> Fill (anEvent->t1fineL, anEvent->qT1L);
         // p1_t1fineR_vs_qTR[index2] -> Fill (anEvent->t1fineR, anEvent->qT1R);
         // h2_t1fineL_vs_qTL[index2] -> Fill (anEvent->t1fineL, anEvent->qT1L);
         // h2_t1fineR_vs_qTR[index2] -> Fill (anEvent->t1fineR, anEvent->qT1R);

          p1_t1fineL_ref_vs_qTL_ref[index1_ref] -> Fill (anEvent->t1fineL_ref, anEvent->qT1L_ref);
          p1_t1fineR_ref_vs_qTR_ref[index1_ref] -> Fill (anEvent->t1fineR_ref, anEvent->qT1R_ref);
          h2_t1fineL_ref_vs_qTL_ref[index1_ref] -> Fill (anEvent->t1fineL_ref, anEvent->qT1L_ref);
          h2_t1fineR_ref_vs_qTR_ref[index1_ref] -> Fill (anEvent->t1fineR_ref, anEvent->qT1R_ref);
	 

          p1_DeltaT_raw_vs_t1fineL[index_tacID_L] ->Fill (anEvent->t1fineL, deltaTL_AveRefCor);
	  h2_DeltaT_raw_vs_t1fineL[index_tacID_L] ->Fill (anEvent->t1fineL, deltaTL_AveRefCor);
          p1_DeltaT_raw_vs_t1fineR[index_tacID_R] ->Fill (anEvent->t1fineR, deltaTR_AveRefCor);
          h2_DeltaT_raw_vs_t1fineR[index_tacID_R] ->Fill (anEvent->t1fineR, deltaTR_AveRefCor);

          p1_t1fineL_vs_qTL[index_tacID_L] -> Fill (anEvent->t1fineL, anEvent->qT1L);
          p1_t1fineR_vs_qTR[index_tacID_R] -> Fill (anEvent->t1fineR, anEvent->qT1R);
          h2_t1fineL_vs_qTL[index_tacID_L] -> Fill (anEvent->t1fineL, anEvent->qT1L);
          h2_t1fineR_vs_qTR[index_tacID_R] -> Fill (anEvent->t1fineR, anEvent->qT1R);
	  
          p1_t1fineL_vs_qTL_REF[index1_TACID_REF_L] -> Fill (anEvent->t1fineL_ref, anEvent->qT1L_ref);
	  p1_t1fineR_vs_qTR_REF[index1_TACID_REF_R] -> Fill (anEvent->t1fineR_ref, anEvent->qT1R_ref);
          h2_t1fineL_vs_qTL_REF[index1_TACID_REF_L] -> Fill (anEvent->t1fineL_ref, anEvent->qT1L_ref);
          h2_t1fineR_vs_qTR_REF[index1_TACID_REF_R] -> Fill (anEvent->t1fineR_ref, anEvent->qT1R_ref);	  
	  }//optional_plots
	  
	  // -- fill plot tbt and slope studies
          h1_tbtRaw_L[index2] -> Fill (anEvent->totL);
          h1_tbtRaw_R[index2] -> Fill (anEvent->totR);

          h1_tbt_L[index2] -> Fill (tbtLCor);
	  h1_tbt_R[index2] -> Fill (tbtRCor);
	  h2_tbt_vs_energy_L[index2] -> Fill (anEvent->energyL,tbtLCor);
	  h2_tbt_vs_energy_R[index2] -> Fill (anEvent->energyR,tbtRCor);
          p1_tbt_vs_energy_L[index2] -> Fill (anEvent->energyL,tbtLCor);
	  p1_tbt_vs_energy_R[index2] -> Fill (anEvent->energyR,tbtRCor); 

	  h1_DeltaTime2_L[index2] -> Fill (DeltaTime2_L);
	  h1_DeltaTime2_R[index2] -> Fill (DeltaTime2_R);
	  h2_DeltaTime2_vs_energy_L[index2] -> Fill (anEvent->energyL, DeltaTime2_L);
	  h2_DeltaTime2_vs_energy_R[index2] -> Fill (anEvent->energyR, DeltaTime2_R);
	  p1_DeltaTime2_vs_energy_L[index2] -> Fill (anEvent->energyL, DeltaTime2_L);
	  p1_DeltaTime2_vs_energy_R[index2] -> Fill (anEvent->energyR, DeltaTime2_R);



	  h2_deltaTL_tAveRefCor_vs_inv_Slope[index2] -> Fill (invAbsoluteSlopeL_ps_per_uA, deltaTL_AveRefCor);
	  h2_deltaTR_tAveRefCor_vs_inv_Slope[index2] -> Fill (invAbsoluteSlopeR_ps_per_uA, deltaTR_AveRefCor);
          p1_deltaTL_tAveRefCor_vs_inv_Slope[index2] -> Fill (invAbsoluteSlopeL_ps_per_uA, deltaTL_AveRefCor);
          p1_deltaTR_tAveRefCor_vs_inv_Slope[index2] -> Fill (invAbsoluteSlopeR_ps_per_uA, deltaTR_AveRefCor);
          h2_slopeL_energyL[index2] -> Fill (anEvent->energyL, absoluteSlopeL_uA_per_ps);
	  h2_slopeR_energyR[index2] -> Fill (anEvent->energyR, absoluteSlopeR_uA_per_ps);
          p1_slopeL_energyL[index2] -> Fill (anEvent->energyL, absoluteSlopeL_uA_per_ps);
	  p1_slopeR_energyR[index2] -> Fill (anEvent->energyR, absoluteSlopeR_uA_per_ps);
	  h2_slopeL_t1fineL[index2] -> Fill (anEvent->t1fineL, absoluteSlopeL_uA_per_ps);
	  h2_slopeR_t1fineR[index2] -> Fill (anEvent->t1fineR, absoluteSlopeR_uA_per_ps);
	  p1_slopeL_t1fineL[index2] -> Fill (anEvent->t1fineL, absoluteSlopeL_uA_per_ps);
	  p1_slopeR_t1fineR[index2] -> Fill (anEvent->t1fineR, absoluteSlopeR_uA_per_ps);
          h2_slopeL_tbtL[index2] -> Fill (tbtL_ps, absoluteSlopeL_uA_per_ps);
	  h2_slopeR_tbtR[index2] -> Fill (tbtR_ps, absoluteSlopeR_uA_per_ps);
          p1_slopeL_tbtL[index2] -> Fill (tbtL_ps, absoluteSlopeL_uA_per_ps);
          p1_slopeR_tbtR[index2] -> Fill (tbtR_ps, absoluteSlopeR_uA_per_ps);	  
          h1_Slope_L[index2] -> Fill (absoluteSlopeL_uA_per_ps);
          h1_Slope_R[index2] -> Fill (absoluteSlopeR_uA_per_ps);	  


	} // end loop over entries
    }
  
  // - draw 1st loop plots
  for(auto& it : h1_eL)
    {      
      double index2 = it.first;
      int index1 = int(index2)%10000000;
      double energyMinL =ranges["L"][index1]->at(0);
      double energyMinR = ranges["R"][index1]->at(0);
      outFile->cd();
      
      // -- 0a. DUT energy
      f_eL[index2] = FitAndSaveHisto(outFile, h1_eL[index2], plotDir,1.0,0.5, 1, kLandau);
      f_eR[index2] = FitAndSaveHisto(outFile, h1_eR[index2], plotDir,1.0,0.5, 1, kLandau);
      
      // -- 0b. DUT time difference
      f_eRatio[index2] = FitAndSaveHisto(outFile, h1_eRatio[index2], plotDir);
      f = FitAndSaveHisto(outFile,h1_deltaT_tL_tR[index2], plotDir);
      f_LR[index2] = FitAndSaveProfile(outFile, p1_deltaT_tL_tR_vs_eRatio[index2], plotDir);
      
      // -- 0c. phase
      SaveHistoToCanvas(outFile, h1_phaseL[index2], plotDir);
      SaveHistoToCanvas(outFile, h1_phaseR[index2], plotDir);
      SaveHistoToCanvas(outFile, h1_phaseAve[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_phaseL_vs_phaseRefAve[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_phaseR_vs_phaseRefAve[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_phaseL_vs_phaseR[index2], p1_phaseL_vs_phaseR[index2], plotDir);	      

      // -- 1. DUT time - REFavg_raw
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tAveRef[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_deltaT_tR_tAveRef[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRef_vs_eL[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRef_vs_eR[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRef_vs_eAveRef[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRef_vs_eAveRef[index2], plotDir);
      
      // -- 2. DUT time - REFavg_cor
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tAveRefCor[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_deltaT_tR_tAveRefCor[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_vs_eL[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_vs_eR[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_vs_eAveRef[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_vs_eAveRef[index2], plotDir);
      
      // --- 3. get DUT TW
      //f_LAve_eL[index2] = FitAndSaveProfile(outFile, p1_deltaT_tL_tAveRefCor_vs_eL[index2], plotDir);
      //f_RAve_eR[index2]	= FitAndSaveProfile(outFile, p1_deltaT_tR_tAveRefCor_vs_eR[index2], plotDir);
      f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,1,20,3.,1);
      f_RAve_eR[index2] =FitAndSaveAmplitudeWalkProfile(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,1,20,3.,1);
      if (f_LAve_eL[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_vs_eL[index2],p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,f_LAve_eL[index2]);
      }
      if (f_RAve_eR[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_vs_eR[index2],p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,f_RAve_eR[index2]);
      }
    
      // --- 4. phase correction checks
     // SaveHistoToCanvas(outFile, h1_Delta_qT1_L[index2], plotDir);
     // SaveHistoToCanvas(outFile, h1_Delta_qT1_R[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_Delta_qT1_L[index2], plotDir,5,5);
      f = FitAndSaveHisto(outFile, h1_Delta_qT1_R[index2], plotDir,5,5);
     
      SaveProfileOverlayToCanvas(outFile, h2_deltaT_tL_tR_vs_t1fineL[index2], p1_deltaT_tL_tR_vs_t1fineL[index2], plotDir);	      

      if (optional_plots){
      SaveProfileOverlayToCanvas(outFile, h2_DeltaTRaw_vs_qTL_mod[index2], p1_DeltaTRaw_vs_qTL_mod[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_DeltaTRaw_vs_qTR_mod[index2], p1_DeltaTRaw_vs_qTR_mod[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_qTL_vs_qTL_mod[index2], p1_qTL_vs_qTL_mod[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_qTR_vs_qTR_mod[index2], p1_qTR_vs_qTR_mod[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_DeltaTRaw_vs_qTL_mod[index2], p1_DeltaTRaw_vs_qTL_mod[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_DeltaTRaw_vs_qTR_mod[index2], p1_DeltaTRaw_vs_qTR_mod[index2], plotDir);
      //SaveProfileOverlayToCanvas(outFile, h2_t1fineL_vs_qTL[index2],p1_t1fineL_vs_qTL[index2], plotDir);
      //SaveProfileOverlayToCanvas(outFile, h2_t1fineR_vs_qTR[index2],p1_t1fineR_vs_qTR[index2], plotDir);
      }//optional_plots
    
      // -- plots tbt and slope studies
      f = FitAndSaveHisto(outFile,h1_tbtRaw_L[index2], plotDir);
      f = FitAndSaveHisto(outFile,h1_tbtRaw_R[index2], plotDir);

      f = FitAndSaveHisto(outFile,h1_tbt_L[index2], plotDir);
      f = FitAndSaveHisto(outFile,h1_tbt_R[index2], plotDir);
      
      //SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_L[index2],p1_tbt_vs_energy_L[index2], plotDir);
      //SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_R[index2],p1_tbt_vs_energy_R[index2], plotDir); 
      f_tbt_vs_energy_L[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_tbt_vs_energy_L[index2],plotDir,energyMinL,1,20,3.,1);
      f_tbt_vs_energy_R[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_tbt_vs_energy_R[index2],plotDir,energyMinR,1,20,3.,1);

      if (f_tbt_vs_energy_L[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_L[index2],p1_tbt_vs_energy_L[index2],plotDir,f_tbt_vs_energy_L[index2]);
      }
      if (f_tbt_vs_energy_R[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_R[index2],p1_tbt_vs_energy_R[index2],plotDir,f_tbt_vs_energy_R[index2]);     
      }

      //f = FitAndSaveHisto(outFile,h1_DeltaTime2_L[index2], plotDir);
      //f = FitAndSaveHisto(outFile,h1_DeltaTime2_R[index2], plotDir); 
      //SaveProfileOverlayToCanvas(outFile,h2_DeltaTime2_vs_energy_L[index2],p1_DeltaTime2_vs_energy_L[index2], plotDir);
      //SaveProfileOverlayToCanvas(outFile,h2_DeltaTime2_vs_energy_R[index2],p1_DeltaTime2_vs_energy_R[index2], plotDir);     
      SaveHistoToCanvas(outFile,h1_DeltaTime2_L[index2], plotDir);
      SaveHistoToCanvas(outFile,h1_DeltaTime2_R[index2], plotDir);
      //SaveHisto2ToCanvas(outFile, h2_DeltaTime2_vs_energy_L[index2], plotDir);
      //SaveHisto2ToCanvas(outFile, h2_DeltaTime2_vs_energy_R[index2], plotDir); 
      f_DeltaTime2_vs_energy_L[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_DeltaTime2_vs_energy_L[index2],plotDir,energyMinL,1,20,3.,1);
      f_DeltaTime2_vs_energy_R[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_DeltaTime2_vs_energy_R[index2],plotDir,energyMinR,1,20,3.,1);
            
      if (f_DeltaTime2_vs_energy_L[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_DeltaTime2_vs_energy_L[index2],p1_DeltaTime2_vs_energy_L[index2],plotDir,f_DeltaTime2_vs_energy_L[index2]);
      }
      if (f_DeltaTime2_vs_energy_R[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_DeltaTime2_vs_energy_R[index2],p1_DeltaTime2_vs_energy_R[index2],plotDir,f_DeltaTime2_vs_energy_R[index2]);
      }




      SaveHistoToCanvas(outFile,h1_Slope_L[index2], plotDir);
      SaveHistoToCanvas(outFile,h1_Slope_R[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeL_tbtL[index2],p1_slopeL_tbtL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeR_tbtR[index2],p1_slopeR_tbtR[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeL_t1fineL[index2],p1_slopeL_t1fineL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeR_t1fineR[index2],p1_slopeR_t1fineR[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeL_energyL[index2],p1_slopeL_energyL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeR_energyR[index2],p1_slopeR_energyR[index2],plotDir);
      f_deltaTL_tAveRefCor_vs_inv_Slope[index2] = FitAndSaveProfile(outFile, p1_deltaTL_tAveRefCor_vs_inv_Slope[index2], plotDir);
      f_deltaTR_tAveRefCor_vs_inv_Slope[index2] = FitAndSaveProfile(outFile, p1_deltaTR_tAveRefCor_vs_inv_Slope[index2], plotDir);    
      SaveProfileOverlayToCanvas(outFile,h2_deltaTL_tAveRefCor_vs_inv_Slope[index2],p1_deltaTL_tAveRefCor_vs_inv_Slope[index2],plotDir,f_deltaTL_tAveRefCor_vs_inv_Slope[index2]);
      SaveProfileOverlayToCanvas(outFile,h2_deltaTR_tAveRefCor_vs_inv_Slope[index2],p1_deltaTR_tAveRefCor_vs_inv_Slope[index2],plotDir,f_deltaTR_tAveRefCor_vs_inv_Slope[index2]);    

    }



 // - draw plots:
  for(auto& it : p1_t1fineL_ref_vs_qTL_ref)
    {
      double index1_ref = it.first;
      outFile->cd();
      
      SaveProfileOverlayToCanvas(outFile, h2_t1fineL_ref_vs_qTL_ref[index1_ref],p1_t1fineL_ref_vs_qTL_ref[index1_ref], plotDir);
      SaveProfileOverlayToCanvas(outFile, h2_t1fineR_ref_vs_qTR_ref[index1_ref],p1_t1fineR_ref_vs_qTR_ref[index1_ref], plotDir);
    }

  
  
  if (optional_plots){
  for (const auto& it : p1_DeltaT_raw_vs_t1fineL)
  {
     auto index = it.first;
     outFile->cd();

     SaveProfileOverlayToCanvas(outFile,h2_DeltaT_raw_vs_t1fineL[index],p1_DeltaT_raw_vs_t1fineL[index],plotDir);
     SaveProfileOverlayToCanvas(outFile,h2_t1fineL_vs_qTL[index],p1_t1fineL_vs_qTL[index],plotDir);
  }
 
  for (const auto& it : p1_DeltaT_raw_vs_t1fineR)
  {
     auto index = it.first;
     outFile->cd();

     SaveProfileOverlayToCanvas(outFile,h2_DeltaT_raw_vs_t1fineR[index],p1_DeltaT_raw_vs_t1fineR[index],plotDir);
     SaveProfileOverlayToCanvas(outFile,h2_t1fineR_vs_qTR[index],p1_t1fineR_vs_qTR[index],plotDir);
  } 
 
  for (const auto& it : p1_t1fineL_vs_qTL_REF)
  {
     auto index = it.first;
     outFile->cd();

     SaveProfileOverlayToCanvas(outFile,h2_t1fineL_vs_qTL_REF[index],p1_t1fineL_vs_qTL_REF[index],plotDir);
  }
 
  for (const auto& it : p1_t1fineR_vs_qTR_REF)
  {
     auto index = it.first;
     outFile->cd();

     SaveProfileOverlayToCanvas(outFile,h2_t1fineR_vs_qTR_REF[index],p1_t1fineR_vs_qTR_REF[index],plotDir);
  }
  
  }//optional_plots

  SaveT1FineMapToTxt(dutT1FineMap,"/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max");
  SaveT1FineMapToTxt_REF(refT1FineMap,"/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_REF_min_max");
   
 

  // ========================
  // 2nd loop 
  //  - build corrected DUT time
  //  - derive phase corrections
  // =========================
  // 1. DUT - corrected REF
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_eCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_eCor;

  // 2. check residual dependence on energy DUT and energy REF
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_vs_eR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_eCor_vs_eL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_eCor_vs_eR;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_vs_eAveRef;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_vs_eAveRef;

  // 3. derive phase corrections 
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve;  
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve;  

  // 4. time difference TW corrected and derive phase corrections
  std::map<double,TH1F*>     h1_deltaT_tL_tR_eRatioCor;
  std::map<double,TProfile*> p1_deltaT_tL_tR_eRatioCor_vs_phaseMean;  
  std::map<double,TH2F*> h2_deltaT_tL_tR_eRatioCor_vs_phaseMean;  

  for(auto mapIt : trees)
    {
      ModuleEventWithRefClass* anEvent = new ModuleEventWithRefClass();
      mapIt.second -> SetBranchAddress("event",&anEvent);
      int nEntries = mapIt.second->GetEntries();
      for(int entry = 0; entry < nEntries; ++entry)
	{
	  if( entry%100000 == 0 ) {
	    std::cout << ">>> 2nd loop: " << mapIt.first << " reading entry " << entry << " / " << nEntries << " (" << 100.*entry/nEntries << "%)" << "\r" << std::flush;
	  }
	  mapIt.second -> GetEntry(entry);      
	  if (!barSet.count(anEvent->barID)) continue;
	  int index1( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) + anEvent->barID );
	  if( !accept[index1][entry] ) continue ;
	  int energyBinAverage = FindBin(0.5*(anEvent->energyL+anEvent->energyR),ranges["L-R"][index1])+1;
	  double  index2( 10000000*energyBinAverage+index1 );
	  if(!f_LAve_eL[index2] || !f_RAve_eR[index2]){
	    accept[index1][entry] = false;
	    continue;
	  }	  
	  if(h1_deltaT_tL_tAveRefCor_eCor[index2] == NULL)
	    {
	      std::string labelLR_energyBin(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage));
	      // --- 1. DUT - corrected REF
	      h1_deltaT_tL_tAveRefCor_eCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_eCor_%s",labelLR_energyBin.c_str()), ";t_{L}^{cor} - t_{avg}^{REF,cor}; Events", nbins, maxT, -minT);
	      h1_deltaT_tR_tAveRefCor_eCor[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_eCor_%s",labelLR_energyBin.c_str()), ";t_{R}^{cor} - t_{avg}^{REF,cor}; Events", nbins, maxT, -minT);

	      // --- 2. check residual dependence on energy DUT and energy REF
	      h2_deltaT_tL_tAveRefCor_eCor_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_vs_eL_%s",labelLR_energyBin.c_str()), ";energy_{L};t_{L}^{cor} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tR_tAveRefCor_eCor_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_vs_eR_%s",labelLR_energyBin.c_str()), ";energy_{R};t_{R}^{cor} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);
	      p1_deltaT_tL_tAveRefCor_eCor_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_eCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L};t_{L}^{cor} - t_{avg}^{REF,cor}",nbinsProf,0,1024);
              p1_deltaT_tR_tAveRefCor_eCor_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_eCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R};t_{R}^{cor} - t_{avg}^{REF,cor}",nbinsProf,0,1024);
	      h2_deltaT_tL_tAveRefCor_eCor_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{L}^{cor} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);
              h2_deltaT_tR_tAveRefCor_eCor_vs_eAveRef[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_vs_eAveRef_%s",labelLR_energyBin.c_str()), ";energy_{avg}^{REF};t_{R}^{cor} - t_{avg}^{REF,cor};Events", nbins2d, 0, 1024, 2*nbins2d,maxT,-minT);

	      // --- 3. derive phase corrections
	      p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]       = new TProfile(Form("p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";phase_{L};t_{L}^{cor} - t_{avg}^{REF, cor}",nbinsProf,0,1024);
	      p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]       = new TProfile(Form("p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";phase_{R};t_{R}^{cor} - t_{avg}^{REF, cor}",nbinsProf,0,1024);
	      p1_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2]  = new TProfile(Form("p1_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{avg}^{REF};t_{L}^{cor} - t_{avg}^{REF, cor}",nbinsProf,0,1024);	      
	      p1_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2]  = new TProfile(Form("p1_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{avg}^{REF};t_{R}^{cor} - t_{avg}^{REF, cor}",nbinsProf,0,1024);
	      h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]      = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";phase_{L};t_{L}^{cor} - t_{avg}^{REF, cor};Events",nbins2d,0,1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]      = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";phase_{R};t_{R}^{cor} - t_{avg}^{REF, cor};Events",nbins2d,0,1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{avg}^{REF};t_{L}^{cor} - t_{avg}^{REF, cor}",nbins2d,0,1024, 2*nbins2d,maxT,-minT);
	      h2_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()), ";phase_{avg}^{REF};t_{R}^{cor} - t_{avg}^{REF, cor}",nbins2d,0,1024, 2*nbins2d,maxT,-minT);

	      // --- 4. time difference TW corrected and derive phase corrections 
	      h1_deltaT_tL_tR_eRatioCor[index2] = new TH1F(Form("h1_deltaT_tL_tR_eRatioCor_%s",labelLR_energyBin.c_str()),";(t_{L} - t_{R})^{cor}; Events",nbins, -1000, 1000);
	      p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2] = new TProfile(Form("p1_deltaT_tL_tR_eRatioCor_vs_phaseMean_%s",labelLR_energyBin.c_str()), ";phase_{avg};t_{L}^{cor} - t_{R}^{cor}",nbinsProf, 100, 1000);
	      h2_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2] = new TH2F(Form("h2_deltaT_tL_tR_eRatioCor_vs_phaseMean_%s",labelLR_energyBin.c_str()), ";phase_{avg};t_{L}^{cor} - t_{R}^{cor}",nbins2d, 100, 1000, nbins2d,maxT,-minT);
	    }
	  // -- define quantities
	  double tAve_ref_cor   = 0.5*( anEvent->timeL_ref_cor +  anEvent->timeR_ref_cor );
	  double energyRefAve   = 0.5*( anEvent->energyL_ref   + anEvent->energyR_ref    );
	  double phaseRefAve    = 0.5*( anEvent->t1fineL_ref   + anEvent->t1fineR_ref    );	  	  
	  // -- apply DUT TW on DUT-REFavg
	  double eLCor         = f_LAve_eL[index2] -> Eval(anEvent->energyL) - f_LAve_eL[index2] -> Eval(f_eL[index2]->GetParameter(1));
	  double eRCor         = f_RAve_eR[index2] -> Eval(anEvent->energyR) - f_RAve_eR[index2] -> Eval(f_eR[index2]->GetParameter(1));	  
	  double deltaTL_eLCor = anEvent->timeL - tAve_ref_cor - eLCor;
	  double deltaTR_eRCor = anEvent->timeR - tAve_ref_cor - eRCor;
	  // -- apply DUT TW on DUT tDiff
	  double eRatioCor          = f_LR[index2] -> Eval( anEvent->energyL/anEvent->energyR ) - f_LR[index2] -> Eval( f_eRatio[index2]->GetParameter(1) );
	  double deltaTLR_eRatioCor = anEvent->timeL - anEvent->timeR - eRatioCor;
	  
	  // --- fill histograms
	  // 1. DUT - corrected REF
	  h1_deltaT_tL_tAveRefCor_eCor[index2] -> Fill( deltaTL_eLCor );
	  h1_deltaT_tR_tAveRefCor_eCor[index2] -> Fill( deltaTR_eRCor );

	  // 2. check residual dependence on energy DUT and energy REF
	  h2_deltaT_tL_tAveRefCor_eCor_vs_eL[index2]      -> Fill( anEvent->energyL ,  deltaTL_eLCor );
	  h2_deltaT_tR_tAveRefCor_eCor_vs_eR[index2]      -> Fill( anEvent->energyR ,  deltaTR_eRCor );
          p1_deltaT_tL_tAveRefCor_eCor_vs_eL[index2]      -> Fill( anEvent->energyL ,  deltaTL_eLCor );
          p1_deltaT_tR_tAveRefCor_eCor_vs_eR[index2]      -> Fill( anEvent->energyR ,  deltaTR_eRCor );	  
	  h2_deltaT_tL_tAveRefCor_eCor_vs_eAveRef[index2] -> Fill( energyRefAve ,      deltaTL_eLCor );
          h2_deltaT_tR_tAveRefCor_eCor_vs_eAveRef[index2] -> Fill( energyRefAve ,      deltaTR_eRCor );

	  // 3. derive phase corrections
	  p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2] -> Fill( anEvent->t1fineL, deltaTL_eLCor );
	  p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2] -> Fill( anEvent->t1fineR, deltaTR_eRCor );
	  p1_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2] -> Fill( phaseRefAve, deltaTL_eLCor );
	  p1_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2] -> Fill( phaseRefAve, deltaTR_eRCor );
	  h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2] -> Fill( anEvent->t1fineL, deltaTL_eLCor );
	  h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2] -> Fill( anEvent->t1fineR, deltaTR_eRCor );
	  h2_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2] -> Fill( phaseRefAve, deltaTL_eLCor );
          h2_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2] -> Fill( phaseRefAve, deltaTR_eRCor );

	  // 4. time difference TW corrected and derive phase corrections 
	  h1_deltaT_tL_tR_eRatioCor[index2]      -> Fill(deltaTLR_eRatioCor);
	  p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2] -> Fill( 0.5*(anEvent->t1fineL + anEvent->t1fineR), deltaTLR_eRatioCor);
	  h2_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2] -> Fill( 0.5*(anEvent->t1fineL + anEvent->t1fineR), deltaTLR_eRatioCor);
	}
    }
  // - save and draw objects  2nd loop
  for(auto& it : h1_deltaT_tL_tAveRefCor_eCor)
    {
      double index2 = it.first;
      outFile->cd();
      // 1. DUT - corrected REF
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tAveRefCor_eCor[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_deltaT_tR_tAveRefCor_eCor[index2], plotDir);

      // 2. check residual dependence on energy DUT and energy REF
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_vs_eL[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_eCor_vs_eR[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_eCor_vs_eL[index2],p1_deltaT_tL_tAveRefCor_eCor_vs_eL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_eCor_vs_eR[index2],p1_deltaT_tR_tAveRefCor_eCor_vs_eR[index2],plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_vs_eAveRef[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_eCor_vs_eAveRef[index2], plotDir);
      
      // 3. derive phase corrections
      SaveProfileToCanvas(outFile, p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2], plotDir);
      SaveProfileToCanvas(outFile, p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2], plotDir);
      SaveProfileToCanvas(outFile, p1_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2], plotDir);
      SaveProfileToCanvas(outFile, p1_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_vs_phaseRefAve[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tR_tAveRefCor_eCor_vs_phaseRefAve[index2], plotDir);

      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2],p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2],p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2],plotDir);
      
      // 4. time difference TW corrected and derive phase corrections
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tR_eRatioCor[index2], plotDir);
      SaveProfileToCanvas(outFile, p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2] , plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2], plotDir);
    }

  // ========================
  // 3rd loop
  // - apply phase corrections
  // =================

  // 1. apply phase corrections
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_eCor_phaseCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_eCor_phaseCor;
  std::map<double,TH1F*> h1_deltaT_tAve_tAveRefCor_eCor_phaseCor;
  std::map<double,TH1F*> h1_deltaT_tL_tR_eRatioCor_phaseMeanCor;

  // 2. check residual dependence on phase
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR;  
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseAveRef;
  
  minT = 0;
  maxT = 3000;
  for(auto mapIt : trees)
    {
      ModuleEventWithRefClass* anEvent = new ModuleEventWithRefClass();
      mapIt.second -> SetBranchAddress("event",&anEvent);
      int nEntries = mapIt.second->GetEntries();
      for(int entry = 0; entry < nEntries; ++entry)
	{
	  if( entry%100000 == 0 ) {
	    std::cout << ">>> 3rd loop: " << mapIt.first << " reading entry " << entry << " / " << nEntries << " (" << 100.*entry/nEntries << "%)" << "\r" << std::flush;
	  }
	  mapIt.second -> GetEntry(entry);      
	  if (!barSet.count(anEvent->barID)) continue;
	  int index1( (10000*int(anEvent->Vov*100.)) + (100*anEvent->vth) + anEvent->barID );
	  if( !accept[index1][entry] ) continue ;
	  int energyBinAverage = FindBin(0.5*(anEvent->energyL+anEvent->energyR),ranges["L-R"][index1])+1;
	  double  index2( 10000000*energyBinAverage+index1 );
	  if(h1_deltaT_tL_tAveRefCor_eCor_phaseCor[index2] == NULL)
	    {
	      std::string labelLR_energyBin(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage));
	      // --- 1. apply phase corrections
	      h1_deltaT_tL_tAveRefCor_eCor_phaseCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_eCor_phaseCor_%s",labelLR_energyBin.c_str()), ";t_{L}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins, minT, maxT);
	      h1_deltaT_tR_tAveRefCor_eCor_phaseCor[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_eCor_phaseCor_%s",labelLR_energyBin.c_str()), ";t_{R}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins, minT, maxT);
	      h1_deltaT_tAve_tAveRefCor_eCor_phaseCor[index2] = new TH1F(Form("h1_deltaT_tAve_tAveRefCor_eCor_phaseCor_%s",labelLR_energyBin.c_str()), ";t_{avg}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins, minT, maxT);
	      h1_deltaT_tL_tR_eRatioCor_phaseMeanCor[index2] = new TH1F(Form("h1_deltaT_tL_tR_eRatioCor_phaseMeanCor_%s",labelLR_energyBin.c_str()), ";t_{L}^{cor, ph} - t_{R}^{cor, ph}; Events", nbins, -1000,1000);

	      // --- 2. check residual dependence on phase
	      h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseAveRef[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseAveRef_%s",labelLR_energyBin.c_str()), ";t1fine_{avg}^{REF}; t_{L}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins2d, 0,1024, nbins2d,minT,maxT);
	      h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL_%s",labelLR_energyBin.c_str()), ";t1fine_{L}; t_{L}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins2d, 0,1024, nbins2d, minT, maxT);
	      h2_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR_%s",labelLR_energyBin.c_str()), ";t1fine_{R}; t_{R}^{cor, ph} - t_{avg}^{REF,cor}; Events", nbins2d, 0,1024, nbins2d, minT, maxT);
	      p1_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";phase_{L};t_{L}^{cor, ph} - t_{avg}^{REF,cor}",nbinsProf,0,1024);
	      p1_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";phase_{R};t_{R}^{cor, ph} - t_{avg}^{REF,cor}",nbinsProf,0,1024);
	    }
	  // -- define quantities
	  double tAve_ref_cor   = 0.5*( anEvent->timeL_ref_cor +  anEvent->timeR_ref_cor );
	  double phaseRefAve    = 0.5*( anEvent->t1fineL_ref   + anEvent->t1fineR_ref    );	  	  
	  // -- apply DUT TW on DUT-REFavg
	  double eLCor         = f_LAve_eL[index2] -> Eval(anEvent->energyL) - f_LAve_eL[index2] -> Eval(f_eL[index2]->GetParameter(1));
	  double eRCor         = f_RAve_eR[index2] -> Eval(anEvent->energyR) - f_RAve_eR[index2] -> Eval(f_eR[index2]->GetParameter(1));	  
	  // -- apply DUT TW on DUT tDiff
	  double eRatioCor          = f_LR[index2] -> Eval( anEvent->energyL/anEvent->energyR ) - f_LR[index2] -> Eval( f_eRatio[index2]->GetParameter(1) );

	  // -- correction DUT vs phase
	  int phaseBinL      = p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]->FindBin( anEvent->t1fineL );
	  int phaseBinL_offs = p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]->FindBin( h1_phaseL[index2]->GetMean());
	  double phaseLCor   = p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]->GetBinContent(phaseBinL) - p1_deltaT_tL_tAveRefCor_eCor_vs_phaseL[index2]->GetBinContent(phaseBinL_offs);	  
	  int phaseBinR      = p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]->FindBin( anEvent->t1fineR );
	  int phaseBinR_offs = p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]->FindBin(  h1_phaseR[index2]->GetMean() );
	  double phaseRCor   = p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]->GetBinContent(phaseBinR) - p1_deltaT_tR_tAveRefCor_eCor_vs_phaseR[index2]->GetBinContent(phaseBinR_offs);

	  double phaseMean      = 0.5*(anEvent->t1fineL + anEvent->t1fineR );
	  int phaseBinLR        = p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2]->FindBin( phaseMean );
	  int phaseBinLR_offs   = p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2]->FindBin( h1_phaseAve[index2]->GetMean() );
	  double phaseMeanCor   = p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2]->GetBinContent(phaseBinLR) - p1_deltaT_tL_tR_eRatioCor_vs_phaseMean[index2]->GetBinContent(phaseBinLR_offs);

	  // -- DUT time L-R - TW cor - phase cor
	  double deltaTLR_eRatioCor_phaseMeanCor = anEvent->timeL - anEvent->timeR - eRatioCor - phaseMeanCor;
	  
	  // -- DUT time - REFavg - eRefCor - eCor - phaseCor
	  double deltaTL_eLCor_phaseLCor = anEvent->timeL - tAve_ref_cor - eLCor - phaseLCor;
	  double deltaTR_eRCor_phaseRCor = anEvent->timeR - tAve_ref_cor - eRCor - phaseRCor;

	  // -- (DUT avg time - DUT avg eCor - DUT avg phaseCor) - (REF avg time - REF avg eCor)
	  double deltaT_tAve_tAveRefCor_eCor_phaseCor = (0.5* (anEvent->timeL+anEvent->timeR) - 0.5*(eLCor+eRCor)  - 0.5*(phaseLCor+phaseRCor)) - tAve_ref_cor;

	  // -- fill histograms
	  // 1. apply phase corrections
	  h1_deltaT_tL_tAveRefCor_eCor_phaseCor[index2] -> Fill( deltaTL_eLCor_phaseLCor );
	  h1_deltaT_tR_tAveRefCor_eCor_phaseCor[index2] -> Fill( deltaTR_eRCor_phaseRCor );	  
	  h1_deltaT_tAve_tAveRefCor_eCor_phaseCor[index2] -> Fill( deltaT_tAve_tAveRefCor_eCor_phaseCor );
	  h1_deltaT_tL_tR_eRatioCor_phaseMeanCor[index2]  -> Fill( deltaTLR_eRatioCor_phaseMeanCor);
	  
	  // --- 2. check residual dependence on phase
	  h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2] -> Fill( anEvent->t1fineL,    deltaTL_eLCor_phaseLCor);
	  h2_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2] -> Fill( anEvent->t1fineR,    deltaTR_eRCor_phaseRCor);
          p1_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2] -> Fill( anEvent->t1fineL,    deltaTL_eLCor_phaseLCor);
          p1_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2] -> Fill( anEvent->t1fineR,    deltaTR_eRCor_phaseRCor);	  
	  h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseAveRef[index2] -> Fill( phaseRefAve ,    deltaTL_eLCor_phaseLCor);
	} // end loop entries
    } // end loop tree

  // draw 3rd loop 
  for(auto& it : h1_deltaT_tL_tAveRefCor_eCor_phaseCor)
    {
      double index2 = it.first;
      outFile->cd();
      // 1. apply phase corrections
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tAveRefCor_eCor_phaseCor[index2], plotDir);      
      f = FitAndSaveHisto(outFile, h1_deltaT_tR_tAveRefCor_eCor_phaseCor[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_deltaT_tAve_tAveRefCor_eCor_phaseCor[index2], plotDir);
      f = FitAndSaveHisto(outFile, h1_deltaT_tL_tR_eRatioCor_phaseMeanCor[index2], plotDir);
      
      // 2. check residual dependence on phase  
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseAveRef[index2], plotDir);
      SaveHisto2ToCanvas(outFile, h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2], plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2],p1_deltaT_tL_tAveRefCor_eCor_phaseCor_vs_phaseL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2],p1_deltaT_tR_tAveRefCor_eCor_phaseCor_vs_phaseR[index2],plotDir);
    }

  int bytes = outFile -> Write();
  SortPlotsByQuantity(plotDir);
  std::cout << "============================================"  << std::endl;
  std::cout << "nr of  B written:  " << int(bytes)             << std::endl;
  std::cout << "nr of KB written:  " << int(bytes/1024.)       << std::endl;
  std::cout << "nr of MB written:  " << int(bytes/1024./1024.) << std::endl;
  std::cout << "============================================"  << std::endl;
}
