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
#include <cmath>
#include <sstream>
#include <unordered_set>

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









struct SlopeBinning
{
  int nBins1D;
  int nBins2D;
  int nBinsProfile;

  double slopeMin;
  double slopeMax;

  double invSlopeMin;
  double invSlopeMax;

  double tbtMin;
  double tbtMax;
};

// PER IL CASO NO TBT OFFSET
SlopeBinning GetSlopeBinning(const int vth)
{
  switch(vth)
  {
    case 11:
      return {200,100,100,0.,1.7,0.,2.6,0.,1.1};

    case 12:
      return {200,100,100,0.,3.2,0.,1.3,0.,1.1};

    case 13:
      return {200,100,100,0.,4.7,0.,0.90, 0.,1.1};

    case 18:
      return {200,100,100,0.,13.5,0.,0.35,0.,1.1};

    case 25:
      return {200,100,100, 0.,18.5,0.,0.20,0.,1.1};

    case 32:
      return {200,100,100,0.,25.0,0.,0.14,0.,1.1};

    default:
      // fallback diagnostic
      return {200,100,100,0.,30.,0.,5.,0.,1.1};
  }
}

// Energy slice for the study of the Delta T raw vs 1/Slope (event-by-event)
const std::vector<double> slopeEnergyBinEdges = {350.,400.,450.,500.,550.,600.,650.,700.,750.};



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
  const std::string slopeLookupFileName = opts.GetOpt<std::string>("Input.slope_lookup");
  const std::string refinedAWCAllFileName = opts.GetOpt<std::string>("Input.awc_refined_all"); 
  const std::string refinedAWCSidesFileName = opts.GetOpt<std::string>("Input.awc_refined_sides"); 
 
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




  // ==========================================================
  // Slope-vs-energy lookup calibration
  // ==========================================================

  SlopeLookupMap slopeLookupMap;
  bool useSlopeLookup = false;
 
  if(!slopeLookupFileName.empty() && slopeLookupFileName != "0")
  {
    const bool lookupLoaded = ReadSlopeLookupParameters(slopeLookupFileName,slopeLookupMap);

    if(!lookupLoaded)
    {
      std::cerr
      << "[ERROR] Slope lookup calibration was requested, "
      << "but the calibration file could not be loaded:\n"
      << slopeLookupFileName
      << std::endl;

      return -1;
    }

    useSlopeLookup = true;

    std::cout
    << "[INFO] Slope lookup calibration ENABLED\n"
    << "       Calibration file: "
    << slopeLookupFileName
    << "\n       Loaded parametrizations: "
    << slopeLookupMap.size()
    << std::endl;
  }
  else
  {
    std::cout
    << "[INFO] Slope lookup calibration DISABLED"
    << std::endl;
  }

//------------------------------------------------------------------

// ==========================================================
// Universal refined AWC - Case B
// ==========================================================
RefinedAWCMeanMap refinedAWCAllMeanMap;
bool useUniversalAWCAll = false;

if(!refinedAWCAllFileName.empty() && refinedAWCAllFileName != "0")
{ 
  const bool refinedAWCLoaded = ReadRefinedAWCMeanPayload(refinedAWCAllFileName,barList,refinedAWCAllMeanMap);
    
  if(!refinedAWCLoaded)
  {
    std::cerr
      << "[ERROR] Cannot load refined AWC payload:\n"
      << refinedAWCAllFileName
      << std::endl;

    return -1;
  }

  useUniversalAWCAll = true;

  std::cout
    << "[INFO] Case B - Universal All-Channels AWC ENABLED\n"
    << "       Payload: "
    << refinedAWCAllFileName
    << std::endl;
}





// ==========================================================
// Universal refined AWC - Case C: separated sides
// ==========================================================

RefinedAWCMeanMap refinedAWCSidesMeanMap;
bool useUniversalAWCSides = false;

if(!refinedAWCSidesFileName.empty() && refinedAWCSidesFileName != "0")
{
  const bool refinedAWCSidesLoaded = ReadRefinedAWCMeanPayload(refinedAWCSidesFileName,barList,refinedAWCSidesMeanMap); 
    
  if(!refinedAWCSidesLoaded)
  {
    std::cerr
      << "[ERROR] Cannot load separated-sides refined AWC payload:\n"
      << refinedAWCSidesFileName
      << std::endl;

    return -1;
  }

  useUniversalAWCSides = true;

  std::cout
    << "[INFO] Case C - Universal Separated-Sides AWC ENABLED\n"
    << "       Payload: "
    << refinedAWCSidesFileName
    << std::endl;
}


//----------------------------------------------------------------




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
  std::map<double,TH1F*> h1_deltaT_tL_tR;
  std::map<double,TH1F*> h1_eRatio;
  std::map<double,TF1*> f_eRatio;
  std::map<double,TF1*> f_LR;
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
  std::map<double,TH1F*> h1_invSlope_L;
  std::map<double,TH1F*> h1_invSlope_R;
  std::map<double,TProfile*> p1_invSlopeL_energyL;
  std::map<double,TH2F*> h2_invSlopeL_energyL;
  std::map<double,TProfile*> p1_invSlopeR_energyR;
  std::map<double,TH2F*> h2_invSlopeR_energyR;

  // ==========================================================
	// Lookup-table slope method
  // ==========================================================
  std::map<double,TH2F*> h2_deltaTL_tAveRefCor_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaTL_tAveRefCor_vs_invSlopeLookup;
  std::map<double,TF1*> f_deltaTL_tAveRefCor_vs_invSlopeLookup;
  std::map<double,TH2F*> h2_deltaTR_tAveRefCor_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaTR_tAveRefCor_vs_invSlopeLookup;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_vs_invSlopeLookup;
  //std::map<double,std::vector<TH2F*>> h2_deltaTL_tAveRefCor_vs_invSlope_energySlice;
  //std::map<double,std::vector<TProfile*>> p1_deltaTL_tAveRefCor_vs_invSlope_energySlice;
  //std::map<double,std::vector<TH2F*>> h2_deltaTR_tAveRefCor_vs_invSlope_energySlice;
  //std::map<double,std::vector<TProfile*>> p1_deltaTR_tAveRefCor_vs_invSlope_energySlice;
  const int nSlopeEnergyBins = slopeEnergyBinEdges.size() - 1;  


  // -- maps for TDC studies:
  //std::map<int,T1FineRangeInfo> dutT1FineMap;
  //std::map<int,T1FineRangeInfo> refT1FineMap;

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
	  if(anEvent->barID < 3 || anEvent->barID > 12 ) continue;
	  if(anEvent->vth != 32) continue;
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
	  if(abs(anEvent->t1coarseL - anEvent->t1coarseL_ref) > 0.5 ) continue;
          if(abs(anEvent->t1coarseR - anEvent->t1coarseR_ref) > 0.5 ) continue;
          if(abs(anEvent->t1coarseL_ref - anEvent->t1coarseR_ref)) continue;
	  //if(abs(anEvent->t1coarseL - anEvent->t1coarseR)) continue;

	  accept[index1][entry] = true;
	  // =================================

	 // -- maps for TDC studies: 
	 // UpdateT1FineMap(dutT1FineMap,anEvent->vth,anEvent->barID,0,anEvent->tacID_L,anEvent->t1fineL,anEvent->qT1L);
	 // UpdateT1FineMap(dutT1FineMap,anEvent->vth,anEvent->barID,1,anEvent->tacID_R,anEvent->t1fineR,anEvent->qT1R);
         // UpdateT1FineMap_REF(refT1FineMap,anEvent->vth,0,anEvent->tacID_L_ref,anEvent->t1fineL_ref,anEvent->qT1L_ref);
	 // UpdateT1FineMap_REF(refT1FineMap,anEvent->vth,1,anEvent->tacID_R_ref,anEvent->t1fineR_ref,anEvent->qT1R_ref);
	  double index_tacID_L = index2 + 1000000000*(anEvent->tacID_L);
	  double index_tacID_R = index2 + 1000000000*(anEvent->tacID_R);
	  

//--------------------------------------------------------------------------------------	  
	  
	  if( !h1_eL.count(index2) )
	    {
	      std::string labelLR_energyBin(Form("bar%02d_Vov%.02f_th%02d_energyBin%02d",anEvent->barID,anEvent->Vov,anEvent->vth,energyBinAverage));

	      const SlopeBinning slopeBinning = GetSlopeBinning(anEvent->vth);
              // ==========================================================
              // Adaptive range for 1/S_LUT
              // ==========================================================
              double invSlopeLookupMinL = slopeBinning.invSlopeMin;
              double invSlopeLookupMaxL = slopeBinning.invSlopeMax;
	      double invSlopeLookupMinR = slopeBinning.invSlopeMin;
	      double invSlopeLookupMaxR = slopeBinning.invSlopeMax;   
              SlopeLookupParameters lookupParametersBookL;
              SlopeLookupParameters lookupParametersBookR;
  
              const bool lookupBookL = useSlopeLookup && GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"L",anEvent->vth,anEvent->Vov,energyBinAverage,lookupParametersBookL);
              const bool lookupBookR = useSlopeLookup && GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"R",anEvent->vth,anEvent->Vov,energyBinAverage,lookupParametersBookR);
       
              // ----------------------------------------------------------
              // Left
              // ----------------------------------------------------------
              if(lookupBookL)
              {
                const double slopeAtEmin = lookupParametersBookL.p0 + lookupParametersBookL.p1 * lookupParametersBookL.fitEmin;
                const double slopeAtEmax = lookupParametersBookL.p0 + lookupParametersBookL.p1 * lookupParametersBookL.fitEmax;
   
                if(slopeAtEmin > 0. && slopeAtEmax > 0.)
                {
                  const double x1 = 1. / slopeAtEmin;
                  const double x2 = 1. / slopeAtEmax;
                  const double xmin = std::min(x1,x2);
                  const double xmax = std::max(x1,x2);
                  const double width = xmax - xmin;
 
                  if(width > 1.e-12)
                  {
                    const double padding = 0.10 * width;
                    invSlopeLookupMinL = xmin - padding;
                    invSlopeLookupMaxL = xmax + padding;
    
		  }  
		}
	      }

              // ----------------------------------------------------------
              // Right
              // ----------------------------------------------------------
              if(lookupBookR)
              {
                const double slopeAtEmin = lookupParametersBookR.p0 + lookupParametersBookR.p1 * lookupParametersBookR.fitEmin;
                const double slopeAtEmax = lookupParametersBookR.p0 + lookupParametersBookR.p1 * lookupParametersBookR.fitEmax;
   
                if(slopeAtEmin > 0. && slopeAtEmax > 0.)
                {
                  const double x1 = 1. / slopeAtEmin;
                  const double x2 = 1. / slopeAtEmax;
                  const double xmin = std::min(x1,x2);
                  const double xmax = std::max(x1,x2);
                  const double width = xmax - xmin;
  
                  if(width > 1.e-12)
                  {
                    const double padding = 0.10 * width;
                    invSlopeLookupMinR = xmin - padding;
                    invSlopeLookupMaxR = xmax + padding;
    
		  }  
		}
	      } 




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
	      p1_deltaT_tL_tAveRefCor_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L};t_{L} - t_{avg}^{REF, cor}",nbinsProf,0,1024);
	      p1_deltaT_tR_tAveRefCor_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R};t_{R} - t_{avg}^{REF, cor}",nbinsProf,0,1024);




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
              h2_tbt_vs_energy_L[index2] = new TH2F(Form("h2_tbt_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];tbt_{L} [ns];Events",50,0.,1024.,4000,-10.,10.);
	      h2_tbt_vs_energy_R[index2] = new TH2F(Form("h2_tbt_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];tbt_{R} [ns];Events",50,0.,1024.,4000,-10.,10.);
	      p1_tbt_vs_energy_L[index2] = new TProfile(Form("p1_tbt_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];tbt_{L} [ns]",50,0.,1024.); 
              p1_tbt_vs_energy_R[index2] = new TProfile(Form("p1_tbt_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];tbt_{R} [ns]",50,0.,1024.);

	      h2_DeltaTime2_vs_energy_L[index2] = new TH2F(Form("h2_DeltaTime2_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];#Delta Time2_{L} [ps];Events",204,0.,1023.,500,-5000.,5000.);
              h2_DeltaTime2_vs_energy_R[index2] = new TH2F(Form("h2_DeltaTime2_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];#Delta Time2_{R} [ps];Events",204,0.,1023.,500,-5000.,5000.);
	      p1_DeltaTime2_vs_energy_L[index2] =new TProfile(Form("p1_DeltaTime2_vs_energy_L_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];#Delta Time2_{L} [ps] ",204,0.,1023.);
	      p1_DeltaTime2_vs_energy_R[index2] =new TProfile(Form("p1_DeltaTime2_vs_energy_R_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];#Delta Time2_{R} [ps] ",204,0.,1023.);
	      h1_DeltaTime2_L[index2] = new TH1F(Form("h1_DeltaTime2_L_%s", labelLR_energyBin.c_str()), ";#Delta Time2_{L} [ps];Counts"  ,500,-5000.,5000.);
	      h1_DeltaTime2_R[index2] = new TH1F(Form("h1_DeltaTime2_R_%s", labelLR_energyBin.c_str()), ";#Delta Time2_{R} [ps];Counts"  ,500,-5000.,5000.);
	    

	                    
	      // --- Slope histogram:
              // -----------------------
              h1_Slope_L[index2] = new TH1F(Form("h1_Slope_L_%s", labelLR_energyBin.c_str()), ";slope_{L} [#muA/ns];Events",slopeBinning.nBins1D,slopeBinning.slopeMin,slopeBinning.slopeMax);
              h1_Slope_R[index2] = new TH1F(Form("h1_Slope_R_%s", labelLR_energyBin.c_str()), ";slope_{R} [#muA/ns];Events",slopeBinning.nBins1D,slopeBinning.slopeMin,slopeBinning.slopeMax);
              h1_invSlope_L[index2] = new TH1F(Form("h1_invSlope_L_%s", labelLR_energyBin.c_str()), ";slope_{L}^{-1} [ns/#muA];Events"  ,slopeBinning.nBins1D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
              h1_invSlope_R[index2] = new TH1F(Form("h1_invSlope_R_%s", labelLR_energyBin.c_str()), ";slope_{R}^{-1} [ns/#muA];Events"  ,slopeBinning.nBins1D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);

	      // --- Delta T vs 1/slope:
	      // -----------------------
	      h2_deltaTL_tAveRefCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaTL_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#mu A];t_{L} - t_{avg}^{REF, cor} [ps];Events",slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);
              h2_deltaTR_tAveRefCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaTR_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#mu A];t_{R} - t_{avg}^{REF, cor} [ps];Events",slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);	      
	      p1_deltaTL_tAveRefCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaTL_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#mu A];t_{L} - t_{avg}^{REF, cor} [ps] ",slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
	      p1_deltaTR_tAveRefCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaTR_tAveRefCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#mu A];t_{R} - t_{avg}^{REF, cor} [ps] ",slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
  

/*
	      // ========================================================
              // TEST 2:
              // DeltaT raw vs inverse slope in narrow energy slices
              // ========================================================
 
              h2_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2].resize(nSlopeEnergyBins,nullptr);
              p1_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2].resize(nSlopeEnergyBins,nullptr); 
              h2_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2].resize(nSlopeEnergyBins,nullptr);
              p1_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2].resize(nSlopeEnergyBins,nullptr);
   
              for(int iE = 0; iE < nSlopeEnergyBins; ++iE)
	      {
	      const double eMin =slopeEnergyBinEdges[iE];
              const double eMax = slopeEnergyBinEdges[iE+1];
 
 
              h2_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE] = new TH2F(Form("h2_deltaTL_vs_invSlope_energySlice%02d_%s",iE,labelLR_energyBin.c_str()),Form(";1/slope_{L} [ns/#muA];t_{L} - t_{avg}^{REF,cor} [ps];Events"),slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);
     
              p1_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE] = new TProfile(Form("p1_deltaTL_vs_invSlope_energySlice%02d_%s",iE,labelLR_energyBin.c_str()),Form("E_{L}: %.0f - %.0f ADC;1/slope_{L} [ns/#muA];t_{L} - t_{avg}^{REF,cor} [ps]",eMin,eMax),slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
        
              h2_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE] = new TH2F(Form("h2_deltaTR_vs_invSlope_energySlice%02d_%s",iE,labelLR_energyBin.c_str()),Form(";1/slope_{R} [ns/#muA];""t_{R} - t_{avg}^{REF,cor} [ps];""Events"),slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);
 
              p1_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE] = new TProfile(Form("p1_deltaTR_vs_invSlope_energySlice%02d_%s",iE,labelLR_energyBin.c_str()),Form("E_{R}: %.0f - %.0f ADC;1/slope_{R} [ns/#muA];t_{R} - t_{avg}^{REF,cor} [ps]",eMin,eMax),slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);

	      }      
*/

              // ------------------------------------------------------
	      //  Slope vs energy:
              // ------------------------------------------------------              	      
              h2_slopeL_energyL[index2] = new TH2F(Form("h2_slopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L} [#muA/ns];Events",50,0.,1023.,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);	   
              h2_slopeR_energyR[index2] = new TH2F(Form("h2_slopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R} [#muA/ns];Events",50,0.,1023.,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);
              p1_slopeL_energyL[index2] =new TProfile(Form("p1_slopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L} [#muA/ns] ",50,0.,1023.);
	      //p1_slopeL_energyL[index2]->SetErrorOption("s");
	      p1_slopeR_energyR[index2] =new TProfile(Form("p1_slopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R} [#muA/ns] ",50,0.,1023.);
	      //p1_slopeR_energyR[index2]->SetErrorOption("s");
  
 
              // ------------------------------------------------------
	      //  Inv Slope vs Energy:
              // ------------------------------------------------------
	      h2_invSlopeL_energyL[index2] = new TH2F(Form("h2_invSlopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L}^{-1} [ns/#muA];Events",50,0.,1023.,slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
              h2_invSlopeR_energyR[index2] = new TH2F(Form("h2_invSlopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R}^{-1} [ns/#muA];Events",50,0.,1023.,slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
              p1_invSlopeL_energyL[index2] = new TProfile(Form("p1_invSlopeL_energyL_%s",labelLR_energyBin.c_str()),";Energy_{L} [ADC];slope_{L}^{-1} [ns/#muA] ",50,0.,1023.);
	      p1_invSlopeL_energyL[index2]->SetErrorOption("s");
              p1_invSlopeR_energyR[index2] = new TProfile(Form("p1_invSlopeR_energyR_%s",labelLR_energyBin.c_str()),";Energy_{R} [ADC];slope_{R}^{-1} [ns/#muA] ",50,0.,1023.); 
              p1_invSlopeR_energyR[index2]->SetErrorOption("s");


	      // ------------------------------------------------------
              //  Slope vs t1fine:
              // ------------------------------------------------------
	      h2_slopeL_t1fineL[index2] = new TH2F(Form("h2_slopeL_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L} [ADC];slope_{L} [#muA/ns];Events",68,0.,1023.,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);
	      h2_slopeR_t1fineR[index2] = new TH2F(Form("h2_slopeR_t1fineR_%s",labelLR_energyBin.c_str()),";t1fine_{R} [ADC];slope_{R} [#muA/ns];Events",68,0.,1023.,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);
	      p1_slopeL_t1fineL[index2] =new TProfile(Form("p1_slopeL_t1fineL_%s",labelLR_energyBin.c_str()),";t1fine_{L} [ADC];slope_{L} [#muA/ns] ",68,0.,1023.);
	      p1_slopeR_t1fineR[index2] =new TProfile(Form("p1_slopeR_t1fineR_%s",labelLR_energyBin.c_str()),";t1fine_{R} [ADC];slope_{R} [#muA/ns] ",68,0.,1023.);
  

	      // ------------------------------------------------------
	      //  Slope vs tbt:
              // ------------------------------------------------------
              h2_slopeL_tbtL[index2] = new TH2F(Form("h2_slopeL_tbtL_%s",labelLR_energyBin.c_str()),";tbt_{L} [ns];slope_{L} [#muA/ns];Events",100,slopeBinning.tbtMin,slopeBinning.tbtMax,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);
	      h2_slopeR_tbtR[index2] = new TH2F(Form("h2_slopeR_tbtR_%s",labelLR_energyBin.c_str()),";tbt_{R} [ns];slope_{R} [#muA/ns];Events",100,slopeBinning.tbtMin,slopeBinning.tbtMax,slopeBinning.nBins2D,slopeBinning.slopeMin,slopeBinning.slopeMax);
              p1_slopeL_tbtL[index2] =new TProfile(Form("p1_slopeL_tbtL_%s",labelLR_energyBin.c_str()),";tbt_{L} [ns];slope_{L} [#muA/ns] ",100,slopeBinning.tbtMin,slopeBinning.tbtMax);
              p1_slopeR_tbtR[index2] =new TProfile(Form("p1_slopeR_tbtR_%s",labelLR_energyBin.c_str()),";tbt_{R} [ns];slope_{R} [#muA/ns] ",100,slopeBinning.tbtMin,slopeBinning.tbtMax);
	  

              // ------------------------------------------------------  
	      // Delta T Raw vs Inv Slope from Lookup Table (LUT)
	      // ------------------------------------------------------
              h2_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaTL_tAveRefCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L} - t_{avg}^{REF,cor} [ps];Events",50,invSlopeLookupMinL,invSlopeLookupMaxL,500,-5000.,5000.);
              p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaTL_tAveRefCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L} - t_{avg}^{REF,cor} [ps]",50,invSlopeLookupMinL,invSlopeLookupMaxL);
              h2_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] =new TH2F(Form("h2_deltaTR_tAveRefCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R} - t_{avg}^{REF,cor} [ps];Events",50,invSlopeLookupMinR,invSlopeLookupMaxR,500,-5000.,5000.); 
              p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaTR_tAveRefCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R} - t_{avg}^{REF,cor} [ps]",50,invSlopeLookupMinR,invSlopeLookupMaxR);
       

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
          // TBT channel-offset correction: anEvent->totL/R and the offsets are expressed in ns.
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
	  const double tbtLCor = tbtLRaw - tbtOffsetL;
	  const double tbtRCor = tbtRRaw - tbtOffsetR;

	  // -- 4. Additional plot for phase correction checks
	  long long qT_t0_L = anEvent->timeL % 6250;
          long long qT_t0_R = anEvent->timeR % 6250;

	  double DeltaTime2_L = deltaTL_AveRefCor + 1000*(tbtLRaw);
          double DeltaTime2_R = deltaTR_AveRefCor + 1000*(tbtRRaw);

	  // ========================================================
          // Local rising-edge slope estimate
          // ========================================================

          const double DACToMicroAmpere = 0.313;
          double deltaThreshold_uA = DACToMicroAmpere * static_cast<double>( anEvent->vth - 10 );
 
          // Raw TBT converted from ns to ps (in caso moltiplicare per 1000)
          //double tbtL_ns = static_cast<double>( anEvent->totL );
          //double tbtR_ns = static_cast<double>( anEvent->totR );
          double tbtL_ns = tbtLRaw;
	  double tbtR_ns = tbtRRaw;

          bool validSlopeL = false;
          bool validSlopeR = false;
 
          double SlopeL_uA_per_ns = 0.;
          double SlopeR_uA_per_ns = 0.;

          double invSlopeL_ns_per_uA = 0.;
          double invSlopeR_ns_per_uA = 0.;
 
          const double minimumDeltaThreshold_uA = 1.e-12;
          const double minimumDeltaTime_ns = 1.e-6;

        // --- Left side
        if(anEvent->vth > 10 && deltaThreshold_uA > minimumDeltaThreshold_uA && std::isfinite(tbtL_ns) && tbtL_ns > minimumDeltaTime_ns)
	{
        SlopeL_uA_per_ns = deltaThreshold_uA / tbtL_ns;
        invSlopeL_ns_per_uA = tbtL_ns / deltaThreshold_uA;
        validSlopeL = std::isfinite(SlopeL_uA_per_ns) && std::isfinite(invSlopeL_ns_per_uA);
	}   

        // --- Right side
        if(anEvent->vth > 10 && deltaThreshold_uA > minimumDeltaThreshold_uA && std::isfinite(tbtR_ns) && tbtR_ns > minimumDeltaTime_ns)
        {    
        SlopeR_uA_per_ns = deltaThreshold_uA / tbtR_ns;
        invSlopeR_ns_per_uA = tbtR_ns / deltaThreshold_uA;
        validSlopeR = std::isfinite(SlopeR_uA_per_ns) && std::isfinite(invSlopeR_ns_per_uA);
        }

	
	// ==========================================================
        // Slope from lookup table: S_LUT(E) = p0 + p1 * E
        // ==========================================================
        bool validSlopeLookupL = false;
        bool validSlopeLookupR = false;
        double slopeLookupL_uA_per_ns = 0.;
	double slopeLookupR_uA_per_ns = 0.;
	double invSlopeLookupL_ns_per_uA = 0.;
	double invSlopeLookupR_ns_per_uA = 0.;
	SlopeLookupParameters slopeParametersL;
	SlopeLookupParameters slopeParametersR;

	if(useSlopeLookup && anEvent->vth > 10)
	{
  	// --------------------------------------------------------
  	// Left
  	// --------------------------------------------------------
 
  	const bool foundL =GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"L",anEvent->vth,anEvent->Vov,energyBinAverage,slopeParametersL);
        
  	if(foundL && anEvent->energyL >= slopeParametersL.fitEmin && anEvent->energyL <= slopeParametersL.fitEmax)
  	{
  	  slopeLookupL_uA_per_ns = slopeParametersL.p0 + slopeParametersL.p1 * anEvent->energyL;
    	  if(std::isfinite(slopeLookupL_uA_per_ns) && slopeLookupL_uA_per_ns > 0.)
          { 
          invSlopeLookupL_ns_per_uA = 1. / slopeLookupL_uA_per_ns;
          validSlopeLookupL =  std::isfinite(invSlopeLookupL_ns_per_uA);
          }    
       	}

 
 	  // Right
  	const bool foundR = GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"R",anEvent->vth,anEvent->Vov,energyBinAverage,slopeParametersR);
 
	  if(foundR && anEvent->energyR >= slopeParametersR.fitEmin && anEvent->energyR <= slopeParametersR.fitEmax)
	  {
	    slopeLookupR_uA_per_ns = slopeParametersR.p0 + slopeParametersR.p1 * anEvent->energyR;

	    if(std::isfinite(slopeLookupR_uA_per_ns) && slopeLookupR_uA_per_ns > 0.)
	    { 
	      invSlopeLookupR_ns_per_uA = 1. / slopeLookupR_uA_per_ns;
	      validSlopeLookupR = std::isfinite(invSlopeLookupR_ns_per_uA);
	    }
	  }
	}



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

         // ------------------------------------------------------------------------------------------







	  // ------------------------------------------------------------------------------------------
	  //
	  // SLOPE STUDIES
	  //
	  // ------------------------------------------------------------------------------------------

	  // -- fill plot tbt and slope studies
          h1_tbtRaw_L[index2] -> Fill (anEvent->totL);
          h1_tbtRaw_R[index2] -> Fill (anEvent->totR);

          h1_tbt_L[index2] -> Fill (tbtLRaw);
	  h1_tbt_R[index2] -> Fill (tbtRRaw);
	  h2_tbt_vs_energy_L[index2] -> Fill (anEvent->energyL,tbtLRaw);
	  h2_tbt_vs_energy_R[index2] -> Fill (anEvent->energyR,tbtRRaw);
          p1_tbt_vs_energy_L[index2] -> Fill (anEvent->energyL,tbtLRaw);
	  p1_tbt_vs_energy_R[index2] -> Fill (anEvent->energyR,tbtRRaw); 

	  h1_DeltaTime2_L[index2] -> Fill (DeltaTime2_L);
	  h1_DeltaTime2_R[index2] -> Fill (DeltaTime2_R);
	  h2_DeltaTime2_vs_energy_L[index2] -> Fill (anEvent->energyL, DeltaTime2_L);
	  h2_DeltaTime2_vs_energy_R[index2] -> Fill (anEvent->energyR, DeltaTime2_R);
	  p1_DeltaTime2_vs_energy_L[index2] -> Fill (anEvent->energyL, DeltaTime2_L);
	  p1_DeltaTime2_vs_energy_R[index2] -> Fill (anEvent->energyR, DeltaTime2_R);
 


         if(validSlopeL)
         {
         // ------------------------------------------------------
         // 1. Basic slope distributions
         // ------------------------------------------------------
         h1_Slope_L[index2] ->Fill(SlopeL_uA_per_ns);
         h1_invSlope_L[index2] ->Fill(invSlopeL_ns_per_uA);

         // ------------------------------------------------------
         // 2. Slope vs amplitude
         // ------------------------------------------------------
         h2_slopeL_energyL[index2] ->Fill(anEvent->energyL, SlopeL_uA_per_ns);
         p1_slopeL_energyL[index2] ->Fill(anEvent->energyL, SlopeL_uA_per_ns);

         // ------------------------------------------------------
         // 3. Inverse slope vs amplitude
         // ------------------------------------------------------
         h2_invSlopeL_energyL[index2] ->Fill(anEvent->energyL, invSlopeL_ns_per_uA);
         p1_invSlopeL_energyL[index2] ->Fill(anEvent->energyL, invSlopeL_ns_per_uA);
 
         // ------------------------------------------------------
         // 4. Slope vs t1fine
         // ------------------------------------------------------
         h2_slopeL_t1fineL[index2] ->Fill(anEvent->t1fineL, SlopeL_uA_per_ns);
         p1_slopeL_t1fineL[index2] ->Fill(anEvent->t1fineL, SlopeL_uA_per_ns);

         // ------------------------------------------------------
         // 5. Slope vs raw TBT
         // ------------------------------------------------------
         h2_slopeL_tbtL[index2] ->Fill(tbtL_ns, SlopeL_uA_per_ns);
         p1_slopeL_tbtL[index2] ->Fill(tbtL_ns, SlopeL_uA_per_ns);

         // SLOPE-BASED AWC CALIBRATION
         // ======================================================
         h2_deltaTL_tAveRefCor_vs_inv_Slope[index2]->Fill(invSlopeL_ns_per_uA, deltaTL_AveRefCor);
         p1_deltaTL_tAveRefCor_vs_inv_Slope[index2] ->Fill(invSlopeL_ns_per_uA, deltaTL_AveRefCor);


	 /*
	 // ========================================================
         // TEST 2 - LEFT:fill DeltaT raw vs invSlope in energy slices
         // ========================================================
 
         for(int iE = 0; iE < nSlopeEnergyBins; ++iE)
         { 
           const double eMin = slopeEnergyBinEdges[iE];
           const double eMax = slopeEnergyBinEdges[iE+1];
 
           if(anEvent->energyL >= eMin && anEvent->energyL <  eMax)
           {
             h2_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE]->Fill(invSlopeL_ns_per_uA,deltaTL_AveRefCor);
             p1_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE]->Fill(invSlopeL_ns_per_uA,deltaTL_AveRefCor);
	     break;
	   }
	
	 }//nSlopeEnergyBins
*/
	 
	 }//validSlopeL


         if(validSlopeR)
         {
         // ------------------------------------------------------
         // 1. Basic slope distributions
         // ------------------------------------------------------
         h1_Slope_R[index2] ->Fill(SlopeR_uA_per_ns);
         h1_invSlope_R[index2] ->Fill(invSlopeR_ns_per_uA);

         // ------------------------------------------------------
         // 2. Slope vs amplitude
         // ------------------------------------------------------
         h2_slopeR_energyR[index2] ->Fill(anEvent->energyR, SlopeR_uA_per_ns);
         p1_slopeR_energyR[index2] ->Fill(anEvent->energyR, SlopeR_uA_per_ns);

         // ------------------------------------------------------
         // 3. Inverse slope vs amplitude
         // ------------------------------------------------------
         h2_invSlopeR_energyR[index2]->Fill(anEvent->energyR, invSlopeR_ns_per_uA);
         p1_invSlopeR_energyR[index2] ->Fill(anEvent->energyR, invSlopeR_ns_per_uA);

         // ------------------------------------------------------
         // 4. Slope vs t1fine
         // ------------------------------------------------------
         h2_slopeR_t1fineR[index2] ->Fill(anEvent->t1fineR, SlopeR_uA_per_ns);
         p1_slopeR_t1fineR[index2] ->Fill(anEvent->t1fineR, SlopeR_uA_per_ns);

         // ------------------------------------------------------
         // 5. Slope vs raw TBT
         // ------------------------------------------------------
         h2_slopeR_tbtR[index2] ->Fill(tbtR_ns, SlopeR_uA_per_ns);
         p1_slopeR_tbtR[index2] ->Fill(tbtR_ns, SlopeR_uA_per_ns);

         // SLOPE-BASED AWC CALIBRATION
         // ======================================================
         h2_deltaTR_tAveRefCor_vs_inv_Slope[index2]->Fill(invSlopeR_ns_per_uA, deltaTR_AveRefCor);
         p1_deltaTR_tAveRefCor_vs_inv_Slope[index2] ->Fill(invSlopeR_ns_per_uA, deltaTR_AveRefCor);

/*
	 // ========================================================
         // TEST 2 - RIGHT
         // ========================================================

         for(int iE = 0; iE < nSlopeEnergyBins; ++iE)
         {
          const double eMin =slopeEnergyBinEdges[iE];
          const double eMax = slopeEnergyBinEdges[iE+1];
 
          if(anEvent->energyR >= eMin && anEvent->energyR <  eMax)
          {
          h2_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE] ->Fill(invSlopeR_ns_per_uA,deltaTR_AveRefCor);
          p1_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE] ->Fill(invSlopeR_ns_per_uA,deltaTR_AveRefCor);
          break;
          }
	 }//for nSlopeEnergyBins
*/
	 }//validSlopeR


// ==========================================================
// LUT SLOPE - DeltaT raw vs inverse slope from lookup table
// ==========================================================

// LEFT
if(validSlopeLookupL)
{
  h2_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]
    ->Fill(
      invSlopeLookupL_ns_per_uA,
      deltaTL_AveRefCor
    );

  p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]
    ->Fill(
      invSlopeLookupL_ns_per_uA,
      deltaTL_AveRefCor
    );
}


// RIGHT
if(validSlopeLookupR)
{
  h2_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]
    ->Fill(
      invSlopeLookupR_ns_per_uA,
      deltaTR_AveRefCor
    );

  p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]
    ->Fill(
      invSlopeLookupR_ns_per_uA,
      deltaTR_AveRefCor
    );
}







	} // end loop over entries
    }
  


/*


// ========================================================
// Diagnostic function for slope/inverse-slope ranges
// ========================================================

auto PrintSlopeRangeInfo = [](TH1F* h)
{
  if(h == nullptr || h->GetEntries() <= 0)
    return;

  // Quantiles used to estimate the useful core range
  const double probabilities[4] = {0.001, 0.005, 0.995, 0.999};
  double quantiles[4] = {0., 0., 0., 0.};
  h->GetQuantiles(4,quantiles,probabilities);

  const int firstBin = h->FindFirstBinAbove(0.);
  const int lastBin = h->FindLastBinAbove(0.);
  double observedMin = 0.;
  double observedMax = 0.;

  if(firstBin > 0)
    observedMin = h->GetXaxis()->GetBinLowEdge(firstBin);

  if(lastBin > 0)
    observedMax = h->GetXaxis()->GetBinUpEdge(lastBin);

  const double entries = h->GetEntries();
  const double underflow = h->GetBinContent(0);
  const double overflow = h->GetBinContent(h->GetNbinsX()+1);
 
  std::cout
    << "\n[SLOPE RANGE] " << h->GetName()
    << "\n  entries       = " << entries
    << "\n  mean          = " << h->GetMean()
    << "\n  RMS           = " << h->GetRMS()
    << "\n  observed min  = " << observedMin
    << "\n  observed max  = " << observedMax
    << "\n  q0.1%         = " << quantiles[0]
    << "\n  q0.5%         = " << quantiles[1]
    << "\n  q99.5%        = " << quantiles[2]
    << "\n  q99.9%        = " << quantiles[3]
    << "\n  underflow     = " << underflow
    << " (" << 100.*underflow/entries << "%)"
    << "\n  overflow      = " << overflow
    << " (" << 100.*overflow/entries << "%)"
    << "\n"
    << std::endl;
};


*/





  // - draw 1st loop plots
  for(auto& it : h1_eL)
    {      
      double index2 = it.first;
      int index1 = int(index2)%10000000;
      const int currentVth = (index1 / 100) % 100;

      double energyMinL =ranges["L"][index1]->at(0);
      double energyMinR = ranges["R"][index1]->at(0);
     
    const int currentBarID = index1 % 100;
  const int currentEnergyBin = static_cast<int>(index2/10000000.);
  const int currentVov100 = index1 / 10000;
  const double currentVov = currentVov100 / 100.; 
     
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
      //Simona
      //f_LAve_eL[index2] = FitAndSaveProfile(outFile, p1_deltaT_tL_tAveRefCor_vs_eL[index2], plotDir);
      //f_RAve_eR[index2]	= FitAndSaveProfile(outFile, p1_deltaT_tR_tAveRefCor_vs_eR[index2], plotDir);
      
      // Mia
      //f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,1,20,3.,1);
      //f_RAve_eR[index2] =FitAndSaveAmplitudeWalkProfile(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,1,20,3.,1);
      

      SlopeLookupParameters whiteSeedL;
      SlopeLookupParameters whiteSeedR;
 
      const bool foundWhiteSeedL = GetSlopeLookupParameters(slopeLookupMap,currentBarID,"L",currentVth,currentVov,currentEnergyBin,whiteSeedL);
      const bool foundWhiteSeedR = GetSlopeLookupParameters(slopeLookupMap,currentBarID,"R",currentVth,currentVov,currentEnergyBin,whiteSeedR);

      if(!foundWhiteSeedL || !foundWhiteSeedR)
      {
        std::cerr << "[SKIP] Missing slope-LUT seed parameters for bar "
            << currentBarID
            << ", Vov " << currentVov
            << ", ith2 " << currentVth
            << ", energyBin " << currentEnergyBin
            << std::endl;

       f_LAve_eL[index2] = nullptr;
       f_RAve_eR[index2] = nullptr;
     }
     else
     { 
      // f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergySeeded(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,whiteSeedL.p0,whiteSeedL.p1,20,3.,1);
       //f_RAve_eR[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergySeeded(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,whiteSeedR.p0,whiteSeedR.p1,20,3.,1);

	//     f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergySeededScaled(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,whiteSeedL.p0,whiteSeedL.p1,20,3.,1);

	//     f_RAve_eR[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergySeededScaled(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,whiteSeedR.p0,whiteSeedR.p1,20,3.,1);
     
	     f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile_White4ParSeeded(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,whiteSeedL.p0,whiteSeedL.p1,20,3.,1);
	     f_RAve_eR[index2] = FitAndSaveAmplitudeWalkProfile_White4ParSeeded(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,whiteSeedR.p0,whiteSeedR.p1,20,3.,1);
     }
  
     if(f_LAve_eL[index2])
     {
       SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_vs_eL[index2],p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,f_LAve_eL[index2]);
     }

if(f_RAve_eR[index2])
{
  SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_vs_eR[index2],p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,f_RAve_eR[index2]);
}


      // COMBINED FIT(complicata)
      //f_LAve_eL[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergy(outFile,p1_deltaT_tL_tAveRefCor_vs_eL[index2],plotDir,energyMinL,20,3.,1);
      //f_RAve_eR[index2] = FitAndSaveAmplitudeWalkProfile_WhiteEnergy(outFile,p1_deltaT_tR_tAveRefCor_vs_eR[index2],plotDir,energyMinR,20,3.,1);
      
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
   



      // ------------------------------------------------------------------------------------------
      //
      // SLOPE STUDIES
      //
      // ------------------------------------------------------------------------------------------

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
      SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_L[index2],p1_tbt_vs_energy_L[index2],plotDir);
      }
      if (f_tbt_vs_energy_R[index2]){
      SaveProfileOverlayToCanvas(outFile,h2_tbt_vs_energy_R[index2],p1_tbt_vs_energy_R[index2],plotDir);     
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



      // ========================================================
      // SLOPE STUDY - LOOP 1
      // Preliminary plots + AWC calibration
      // ========================================================

      // IMPORTANT:
      // perform this study only for ith2 > ith1 = 10
      //if(vth > 10)
      if(currentVth > 10)
      {
  

/*
	      // ========================================================
              // Save TEST 2 histograms
              // ========================================================
 
              for(int iE = 0; iE < nSlopeEnergyBins; ++iE)
              {
                if(h2_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE])
                {
                  outFile->cd();
                  h2_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE] ->Write();
                  p1_deltaTL_tAveRefCor_vs_invSlope_energySlice[index2][iE] ->Write();
		} 


  if(h2_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE])
  {
    outFile->cd();

    h2_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE]
      ->Write();

    p1_deltaTR_tAveRefCor_vs_invSlope_energySlice[index2][iE]
      ->Write();
  }
}
*/

/*	      
     // ========================================================
     // Diagnostic printout for adaptive binning
     // ========================================================

     PrintSlopeRangeInfo(h1_Slope_L[index2]);
     PrintSlopeRangeInfo(h1_Slope_R[index2]);
     PrintSlopeRangeInfo(h1_invSlope_L[index2]);
     PrintSlopeRangeInfo(h1_invSlope_R[index2]);
 
*/


      // --- 1. Basic slope distributions
      //SaveHistoToCanvas(outFile,h1_Slope_L[index2],plotDir);
      f = FitAndSaveHisto(outFile, h1_Slope_L[index2], plotDir);
      //SaveHistoToCanvas(outFile,h1_Slope_R[index2],plotDir);
      f = FitAndSaveHisto(outFile, h1_Slope_R[index2], plotDir);
      //SaveHistoToCanvas(outFile,h1_invSlope_L[index2],plotDir);
      f = FitAndSaveHisto(outFile, h1_invSlope_L[index2], plotDir);
      //SaveHistoToCanvas(outFile,h1_invSlope_R[index2],plotDir);
      f = FitAndSaveHisto(outFile, h1_invSlope_R[index2], plotDir);

      // --- 2. Slope vs amplitude
      SaveProfileOverlayToCanvas( outFile,h2_slopeL_energyL[index2],p1_slopeL_energyL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_slopeR_energyR[index2],p1_slopeR_energyR[index2],plotDir);
     
      // --- 3. Inverse slope vs amplitude
      SaveProfileOverlayToCanvas(outFile,h2_invSlopeL_energyL[index2],p1_invSlopeL_energyL[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_invSlopeR_energyR[index2],p1_invSlopeR_energyR[index2],plotDir);
     
     // --- 4. Slope vs t1fine
     SaveProfileOverlayToCanvas(outFile,h2_slopeL_t1fineL[index2],p1_slopeL_t1fineL[index2],plotDir);
     SaveProfileOverlayToCanvas(outFile,h2_slopeR_t1fineR[index2],p1_slopeR_t1fineR[index2],plotDir);
      
     // --- 5. Slope vs raw TBT
     SaveProfileOverlayToCanvas(outFile,h2_slopeL_tbtL[index2],p1_slopeL_tbtL[index2],plotDir);
     SaveProfileOverlayToCanvas(outFile,h2_slopeR_tbtR[index2],p1_slopeR_tbtR[index2],plotDir);
     
     // --- 6. SLOPE-BASED AMPLITUDE WALK CALIBRATION: DeltaT_raw = p0 + AWC * (1/Slope) ---> p1 = AWC [microA]
     f_deltaTL_tAveRefCor_vs_inv_Slope[index2] = FitAndSaveProfile(outFile,p1_deltaTL_tAveRefCor_vs_inv_Slope[index2],plotDir);
     f_deltaTR_tAveRefCor_vs_inv_Slope[index2] = FitAndSaveProfile(outFile,p1_deltaTR_tAveRefCor_vs_inv_Slope[index2],plotDir);
 
     // --- 7. DeltaT raw vs inverse slope + fitted AWC
     if(f_deltaTL_tAveRefCor_vs_inv_Slope[index2] != nullptr)
     {
     SaveProfileOverlayToCanvas(outFile,h2_deltaTL_tAveRefCor_vs_inv_Slope[index2],p1_deltaTL_tAveRefCor_vs_inv_Slope[index2],plotDir,f_deltaTL_tAveRefCor_vs_inv_Slope[index2],1,true,5.);
     }
     if(f_deltaTR_tAveRefCor_vs_inv_Slope[index2] != nullptr)
     {     
     SaveProfileOverlayToCanvas(outFile,h2_deltaTR_tAveRefCor_vs_inv_Slope[index2],p1_deltaTR_tAveRefCor_vs_inv_Slope[index2],plotDir,f_deltaTR_tAveRefCor_vs_inv_Slope[index2],1,true,5.);
     }
     

     f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] =FitAndSaveProfile(outFile,p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2],plotDir);
     f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] =FitAndSaveProfile(outFile,p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2],plotDir);

     if(f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] != nullptr)
     {
        SaveProfileOverlayToCanvas(outFile,h2_deltaTL_tAveRefCor_vs_invSlopeLookup[index2],p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2],plotDir,f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]);
     } 
 
     if(f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] != nullptr)
     {
	SaveProfileOverlayToCanvas(outFile,h2_deltaTR_tAveRefCor_vs_invSlopeLookup[index2],p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2],plotDir,f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]);
     }

}     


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

  //SaveT1FineMapToTxt(dutT1FineMap,"/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max");
  //SaveT1FineMapToTxt_REF(refT1FineMap,"/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_REF_min_max");







 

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



  // ========================================================
  // Slope-based amplitude walk correction
  // ========================================================

  // Corrected DeltaT distributions
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_slopeCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_slopeCor;

  // Primary closure: corrected DeltaT vs inverse slope
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope;

  // Closure vs energy
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_slopeCor_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_slopeCor_vs_eR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR;

  // Useful diagnostic: applied correction
  std::map<double,TH1F*> h1_slopeCorrection_L;
  std::map<double,TH1F*> h1_slopeCorrection_R;

  // Reference inverse-slope used to center the correction
  std::map<double,double> invSlopeReferenceL;
  std::map<double,double> invSlopeReferenceR;

  // Test DeltaT with energy correction vs inv slope:
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope;
   
  // ======================================================== 
  // Lookup-table slope amplitude walk correction
  // ========================================================
  
  // Corrected DeltaT distributions
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_lookupCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_lookupCor;
 
  // Primary closure: corrected DeltaT vs inverse slope from LUT
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup;

  // Closure vs energy
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_vs_eR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR;

  // Applied LUT corrections
  std::map<double,TH1F*> h1_lookupCorrection_L;
  std::map<double,TH1F*> h1_lookupCorrection_R;

  // ========================================================
  // LUT correction - phase characterization
  // ========================================================

  // DeltaT LUT-corrected vs DUT phase
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR;
 
  // Diagnostic vs average REF phase
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve;
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve;
 
 
  // ========================================================
  // Case B: universal all-channels refined AWC
  // ========================================================
  // DeltaT after AWC correction
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_lookupCor_universalAll;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_lookupCor_universalAll;

  // Closure vs 1/S_LUT
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup;
 
  // Closure vs energy
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR;
 

// ========================================================
// Case C: universal separated-sides refined AWC
// ========================================================
std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_lookupCor_universalSides;
std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_lookupCor_universalSides;

// Closure vs 1/S_LUT
std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup;
std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup;
std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup;
std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup;
 
// Closure vs energy
std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL;
std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR;
std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL;
std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR;
 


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



              // ========================================================
              // 5. Slope-based amplitude walk correction
              // ========================================================

              if(anEvent->vth > 10)
              {
              // Use the same inverse-slope range already adopted
              // in the Loop-1 histograms
              /*
	      const int nBinsInvSlopeL = h1_invSlope_L[index2]->GetNbinsX();
              const int nBinsInvSlopeR = h1_invSlope_R[index2]->GetNbinsX();
              const double invSlopeMinL = h1_invSlope_L[index2]->GetXaxis()->GetXmin();
	      const double invSlopeMaxL = h1_invSlope_L[index2]->GetXaxis()->GetXmax();
              const double invSlopeMinR = h1_invSlope_R[index2]->GetXaxis()->GetXmin();
              const double invSlopeMaxR = h1_invSlope_R[index2]->GetXaxis()->GetXmax();
              */
              const SlopeBinning slopeBinning = GetSlopeBinning(anEvent->vth);
              const int nBinsInvSlopeL = slopeBinning.nBinsProfile;
              const int nBinsInvSlopeR = slopeBinning.nBinsProfile;
              const double invSlopeMinL = slopeBinning.invSlopeMin;
              const double invSlopeMaxL = slopeBinning.invSlopeMax;
              const double invSlopeMinR = slopeBinning.invSlopeMin;
              const double invSlopeMaxR = slopeBinning.invSlopeMax;		      
 
              // ------------------------------------------------------
              // Corrected DeltaT distributions
              // ------------------------------------------------------

              h1_deltaT_tL_tAveRefCor_slopeCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_slopeCor_%s",labelLR_energyBin.c_str()), ";t_{L}^{slope cor} - t_{avg}^{REF,cor} [ps];Events", nbins,maxT,-minT);
  
              h1_deltaT_tR_tAveRefCor_slopeCor[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_slopeCor_%s",labelLR_energyBin.c_str()),";t_{R}^{slope cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);

              // ------------------------------------------------------
              // Primary closure: DeltaT slope-corrected vs inverse slope
              // ------------------------------------------------------
 
              h2_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#muA];""t_{L}^{slope cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeL,invSlopeMinL,invSlopeMaxL,2*nbins2d,maxT,-minT);
   
              h2_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#muA];""t_{R}^{slope cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeR,invSlopeMinR,invSlopeMaxR,2*nbins2d,maxT,-minT);
 
              p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#muA];""t_{L}^{slope cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeL,invSlopeMinL,invSlopeMaxL);
 
              p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#muA];""t_{R}^{slope cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeR,invSlopeMinR,invSlopeMaxR);


              // ------------------------------------------------------
              // Closure vs energy
              // ------------------------------------------------------

              h2_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_slopeCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];""t_{L}^{slope cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);

              h2_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_slopeCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];""t_{R}^{slope cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
 
              p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];""t_{L}^{slope cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

              p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];""t_{R}^{slope cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);



              // --- Delta T vs 1/slope:
              // -----------------------
              h2_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#mu A];t_{L}^{Ene cor} - t_{avg}^{REF, cor} [ps];Events",slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);
              h2_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#mu A];t_{R}^{Ene cor} - t_{avg}^{REF, cor} [ps];Events",slopeBinning.nBins2D,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax,500,-5000.,5000.);
              p1_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{L} [ns/#mu A];t_{L}^{Ene cor} - t_{avg}^{REF, cor} [ps] ",slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);
              p1_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2] =new TProfile(Form("p1_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope_%s",labelLR_energyBin.c_str()),";1/slope_{R} [ns/#mu A];t_{R}^{Ene cor} - t_{avg}^{REF, cor} [ps] ",slopeBinning.nBinsProfile,slopeBinning.invSlopeMin,slopeBinning.invSlopeMax);


	      
              // ------------------------------------------------------
              // Applied correction
              // ------------------------------------------------------
 
              h1_slopeCorrection_L[index2] =new TH1F(Form("h1_slopeCorrection_L_%s",labelLR_energyBin.c_str()),";Slope-based correction_{L} [ps];Events",400,-1000.,1000.);
 
              h1_slopeCorrection_R[index2] =new TH1F(Form("h1_slopeCorrection_R_%s",labelLR_energyBin.c_str()),";Slope-based correction_{R} [ps];Events",400,-1000.,1000.);
 
 
              // ------------------------------------------------------
              // Reference inverse slope for centering
              // ------------------------------------------------------
 
              if(h1_invSlope_L[index2] != nullptr && h1_invSlope_L[index2]->GetEntries() > 0)
              {
              invSlopeReferenceL[index2] = h1_invSlope_L[index2]->GetMean();
              }    
 
              if(h1_invSlope_R[index2] != nullptr && h1_invSlope_R[index2]->GetEntries() > 0)
              {
              invSlopeReferenceR[index2] = h1_invSlope_R[index2]->GetMean();
              }

	      }// close if vth>10.



	      // ========================================================
              // LUT-based amplitude walk correction
              // ========================================================

              if(useSlopeLookup &&
              anEvent->vth > 10 &&
              p1_deltaTL_tAveRefCor_vs_invSlopeLookup.count(index2) &&
              p1_deltaTR_tAveRefCor_vs_invSlopeLookup.count(index2) &&
              p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] != nullptr &&
              p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] != nullptr)
              {
              // Use exactly the LUT inverse-slope ranges defined in Loop 1
              const int nBinsInvSlopeLookupL = p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]->GetNbinsX();
              const int nBinsInvSlopeLookupR = p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]->GetNbinsX();
              const double invSlopeLookupMinL = p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]->GetXaxis()->GetXmin();
              const double invSlopeLookupMaxL = p1_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]->GetXaxis()->GetXmax();
              const double invSlopeLookupMinR = p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] ->GetXaxis()->GetXmin();
              const double invSlopeLookupMaxR = p1_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] ->GetXaxis()->GetXmax();
 
              // ------------------------------------------------------
              // Corrected DeltaT distributions
              // ------------------------------------------------------

              h1_deltaT_tL_tAveRefCor_lookupCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_lookupCor_%s",labelLR_energyBin.c_str()),";t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);
 
              h1_deltaT_tR_tAveRefCor_lookupCor[index2] =new TH1F(Form("h1_deltaT_tR_tAveRefCor_lookupCor_%s",labelLR_energyBin.c_str()), ";t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);

              // ------------------------------------------------------
              // Primary closure: corrected DeltaT vs 1/S_LUT
              // ------------------------------------------------------
 
              h2_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];""t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL,2*nbins2d,maxT,-minT);
     
              p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL);

              h2_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()), ";1/S_{R}^{LT} [ns/#muA];t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR,2*nbins2d,maxT,-minT);
 
              p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR);
   
              // ------------------------------------------------------
              // Closure vs energy
              // ------------------------------------------------------
 
              h2_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);

              p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
 
              h2_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);

              p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

              // ------------------------------------------------------
              // Applied correction
              // ------------------------------------------------------
              h1_lookupCorrection_L[index2] = new TH1F(Form( "h1_lookupCorrection_L_%s",labelLR_energyBin.c_str()),";LT correction_{L} [ps];Events",400,-1000.,1000.);
              h1_lookupCorrection_R[index2] = new TH1F(Form("h1_lookupCorrection_R_%s",labelLR_energyBin.c_str()),";LT correction_{R} [ps];Events",400,-1000.,1000.);



              // ========================================================
              // Case B: universal all-channels refined AWC
              // ========================================================
              // DeltaT after AWC correction
              h1_deltaT_tL_tAveRefCor_lookupCor_universalAll[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_lookupCor_universalAll_%s",labelLR_energyBin.c_str()),";t_{L}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);
              h1_deltaT_tR_tAveRefCor_lookupCor_universalAll[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_lookupCor_universalAll_%s",labelLR_energyBin.c_str()),";t_{R}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);

              // Closure vs 1/S_LUT
              h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];""t_{L}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL,2*nbins2d,maxT,-minT);
              h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];""t_{R}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR,2*nbins2d,maxT,-minT);

              p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L}^{LT-All cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL);
              p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R}^{LT-All cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR);


              // Closure vs energy
              h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
              h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT-All cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
              p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT-All cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
              p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT-All cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);


if(useUniversalAWCSides)
{
  h1_deltaT_tL_tAveRefCor_lookupCor_universalSides[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_lookupCor_universalSides_%s",labelLR_energyBin.c_str()),";t_{L}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);
   
  h1_deltaT_tR_tAveRefCor_lookupCor_universalSides[index2] = new TH1F(Form("h1_deltaT_tR_tAveRefCor_lookupCor_universalSides_%s",labelLR_energyBin.c_str()),";t_{R}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nbins,maxT,-minT);
     
  h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup_%s", labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL,2*nbins2d,maxT,-minT);
      
  h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR,2*nbins2d,maxT,-minT);
      
  p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2] =new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{L}^{LT} [ns/#muA];t_{L}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupL,invSlopeLookupMinL,invSlopeLookupMaxL);
       
  p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup_%s",labelLR_energyBin.c_str()),";1/S_{R}^{LT} [ns/#muA];t_{R}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps]",nBinsInvSlopeLookupR,invSlopeLookupMinR,invSlopeLookupMaxR);
        

  h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
      
  h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2] =new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
      
  p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL_%s",labelLR_energyBin.c_str()),";energy_{L} [ADC];t_{L}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
    
  p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2] = new TProfile(Form( "p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR_%s",labelLR_energyBin.c_str()),";energy_{R} [ADC];t_{R}^{LT-L/R cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
}//vase C	       



	      }



              // ========================================================
              // LUT correction - phase characterization
              // ========================================================
 
              // --------------------------------------------------------
              // LEFT
              // --------------------------------------------------------
              if(useSlopeLookup && anEvent->vth > 10 && f_deltaTL_tAveRefCor_vs_invSlopeLookup.count(index2) && f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] != nullptr)

              {  
                h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
  
                p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2] = new TProfile( Form("p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
  
 
                h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()),";t1fine_{avg}^{REF};t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
           
	       	p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2] = new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()),";t1fine_{avg}^{REF};t_{L}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

	      }  

             // --------------------------------------------------------
             // RIGHT
             // --------------------------------------------------------

             if(useSlopeLookup && anEvent->vth > 10 && f_deltaTR_tAveRefCor_vs_invSlopeLookup.count(index2) && f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] != nullptr)

              {  
                h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";t1fine_{R};t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
  
                p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";t1fine_{R};t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);
        
                h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2] = new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()),";t1fine_{avg}^{REF};t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,2*nbins2d,maxT,-minT);
   
                p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve_%s",labelLR_energyBin.c_str()),";t1fine_{avg}^{REF};t_{R}^{LT cor} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

	      }    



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
	  

	  // Slope-Base correction
		  
	  // ========================================================
          // Raw DUT - corrected REF: No DUT amplitude-walk correction applied here
          // ========================================================
          const double deltaTL_AveRefCor = anEvent->timeL - tAve_ref_cor;
          const double deltaTR_AveRefCor = anEvent->timeR - tAve_ref_cor;

 	  // ========================================================
          // Local rising-edge slope estimate
          // Nominal definition uses RAW TBT
          // ========================================================
          const double DACToMicroAmpere = 0.313;
          const double deltaThreshold_uA = DACToMicroAmpere *static_cast<double>(anEvent->vth - 10);
          const double tbtLRaw_ns =  static_cast<double>(anEvent->totL);
          const double tbtRRaw_ns =  static_cast<double>(anEvent->totR);
 
          bool validSlopeL = false;
          bool validSlopeR = false;
 
          double SlopeL_uA_per_ns = 0.;
          double SlopeR_uA_per_ns = 0.;
 
          double invSlopeL_ns_per_uA = 0.;
          double invSlopeR_ns_per_uA = 0.;
 
          const double minimumDeltaThreshold_uA = 1.e-12;
          const double minimumDeltaTime_ns = 1.e-6;

         // --- Left
         if(anEvent->vth > 10 && deltaThreshold_uA > minimumDeltaThreshold_uA && std::isfinite(tbtLRaw_ns) && tbtLRaw_ns > minimumDeltaTime_ns)
	 {  
         SlopeL_uA_per_ns = deltaThreshold_uA / tbtLRaw_ns;
         invSlopeL_ns_per_uA = tbtLRaw_ns / deltaThreshold_uA;
         validSlopeL = std::isfinite(SlopeL_uA_per_ns) && std::isfinite(invSlopeL_ns_per_uA);
	 }  

         // --- Right
         if(anEvent->vth > 10 && deltaThreshold_uA > minimumDeltaThreshold_uA && std::isfinite(tbtRRaw_ns) && tbtRRaw_ns > minimumDeltaTime_ns)
	 {   
         SlopeR_uA_per_ns = deltaThreshold_uA / tbtRRaw_ns;
         invSlopeR_ns_per_uA = tbtRRaw_ns / deltaThreshold_uA;
         validSlopeR = std::isfinite(SlopeR_uA_per_ns) && std::isfinite(invSlopeR_ns_per_uA);
	 }  


        // ========================================================
        // Apply slope-based amplitude walk correction
        // ========================================================
 
        bool validSlopeCorrectionL = false;
        bool validSlopeCorrectionR = false;
 
        double slopeCorrectionL = 0.;
        double slopeCorrectionR = 0.;
 
        double deltaTL_slopeCor = 0.;
        double deltaTR_slopeCor = 0.;


	if(validSlopeL && f_deltaTL_tAveRefCor_vs_inv_Slope[index2] != nullptr && invSlopeReferenceL.count(index2))
        {
	
        const double invSlopeRefL = invSlopeReferenceL[index2];
        slopeCorrectionL = f_deltaTL_tAveRefCor_vs_inv_Slope[index2] ->Eval(invSlopeL_ns_per_uA) - f_deltaTL_tAveRefCor_vs_inv_Slope[index2] ->Eval(invSlopeRefL);
        deltaTL_slopeCor = deltaTL_AveRefCor - slopeCorrectionL;
        validSlopeCorrectionL = std::isfinite(slopeCorrectionL) && std::isfinite(deltaTL_slopeCor);
	
	}

 
        if(validSlopeR && f_deltaTR_tAveRefCor_vs_inv_Slope[index2] != nullptr && invSlopeReferenceR.count(index2))
        {
        
        const double invSlopeRefR = invSlopeReferenceR[index2];
        slopeCorrectionR = f_deltaTR_tAveRefCor_vs_inv_Slope[index2] ->Eval(invSlopeR_ns_per_uA) - f_deltaTR_tAveRefCor_vs_inv_Slope[index2] ->Eval(invSlopeRefR);
        deltaTR_slopeCor = deltaTR_AveRefCor - slopeCorrectionR;
        validSlopeCorrectionR = std::isfinite(slopeCorrectionR) && std::isfinite(deltaTR_slopeCor);

	}



       // ========================================================
       // Lookup-table slope amplitude walk correction
       //
       // S_LUT(E) = p0 + p1 * E
       //
       // DeltaT_raw = q0 + q1 * (1/S_LUT)
       //
       // Correction is centered at the DUT energy MPV:
       //   C = f_q(1/S_event) - f_q(1/S_ref)
       // ========================================================

       bool validLookupCorrectionL = false;
       bool validLookupCorrectionR = false;
 
       double slopeLookupL_uA_per_ns = 0.;
       double slopeLookupR_uA_per_ns = 0.;

       double invSlopeLookupL_ns_per_uA = 0.;
       double invSlopeLookupR_ns_per_uA = 0.;
 
       double invSlopeLookupRefL_ns_per_uA = 0.;
       double invSlopeLookupRefR_ns_per_uA = 0.;
 
       double lookupCorrectionL = 0.;
       double lookupCorrectionR = 0.;
 
       double deltaTL_lookupCor = 0.;
       double deltaTR_lookupCor = 0.;
  
       SlopeLookupParameters slopeLookupParametersL;
       SlopeLookupParameters slopeLookupParametersR;

       if(useSlopeLookup && anEvent->vth > 10)
       {
       // ======================================================
       // LEFT
       // ======================================================

       const bool foundLookupL = GetSlopeLookupParameters( slopeLookupMap,anEvent->barID,"L",anEvent->vth,anEvent->Vov,energyBinAverage,slopeLookupParametersL);
      
 
       if(foundLookupL && f_deltaTL_tAveRefCor_vs_invSlopeLookup.count(index2) &&
          f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] != nullptr &&
          f_eL.count(index2) && f_eL[index2] != nullptr &&
          anEvent->energyL >= slopeLookupParametersL.fitEmin && anEvent->energyL <= slopeLookupParametersL.fitEmax)
          { 
        
          // Event-by-event energy
          slopeLookupL_uA_per_ns = slopeLookupParametersL.p0 + slopeLookupParametersL.p1 * anEvent->energyL;
 
          // Reference energy = Landau MPV already used by standard AWC
          const double energyReferenceL = f_eL[index2]->GetParameter(1);

          if(energyReferenceL >= slopeLookupParametersL.fitEmin && energyReferenceL <= slopeLookupParametersL.fitEmax)
          {
       
             const double slopeLookupReferenceL_uA_per_ns = slopeLookupParametersL.p0 + slopeLookupParametersL.p1 * energyReferenceL;

             if(std::isfinite(slopeLookupL_uA_per_ns) && std::isfinite(slopeLookupReferenceL_uA_per_ns) &&
             slopeLookupL_uA_per_ns > 0. && slopeLookupReferenceL_uA_per_ns > 0.)
             {  
                invSlopeLookupL_ns_per_uA = 1. / slopeLookupL_uA_per_ns;
                invSlopeLookupRefL_ns_per_uA = 1. / slopeLookupReferenceL_uA_per_ns;

                // --------------------------------------------------
                // Centered LUT correction
                // --------------------------------------------------

                lookupCorrectionL = f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]->Eval(invSlopeLookupL_ns_per_uA) - f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] ->Eval(invSlopeLookupRefL_ns_per_uA);
                deltaTL_lookupCor = deltaTL_AveRefCor - lookupCorrectionL;
                validLookupCorrectionL = std::isfinite(invSlopeLookupL_ns_per_uA) && std::isfinite(invSlopeLookupRefL_ns_per_uA) && std::isfinite(lookupCorrectionL) && std::isfinite(deltaTL_lookupCor);
    
	     }   
	  }
	  }

          // ======================================================
          // RIGHT
          // ======================================================
 
          const bool foundLookupR = GetSlopeLookupParameters( slopeLookupMap,anEvent->barID,"R",anEvent->vth,anEvent->Vov,energyBinAverage,slopeLookupParametersR);
    
          if(foundLookupR && f_deltaTR_tAveRefCor_vs_invSlopeLookup.count(index2) &&
             f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] != nullptr && f_eR.count(index2) &&
             f_eR[index2] != nullptr && anEvent->energyR >= slopeLookupParametersR.fitEmin && anEvent->energyR <= slopeLookupParametersR.fitEmax)
   
	  {   

	  // Event-by-event energy
          slopeLookupR_uA_per_ns = slopeLookupParametersR.p0 + slopeLookupParametersR.p1 * anEvent->energyR;
 
          // Reference energy = Landau MPV
          const double energyReferenceR =  f_eR[index2]->GetParameter(1);

         if(energyReferenceR >= slopeLookupParametersR.fitEmin && energyReferenceR <= slopeLookupParametersR.fitEmax)
         { 
         const double slopeLookupReferenceR_uA_per_ns = slopeLookupParametersR.p0 + slopeLookupParametersR.p1 * energyReferenceR;
 
          if(std::isfinite(slopeLookupR_uA_per_ns) && std::isfinite(slopeLookupReferenceR_uA_per_ns) &&
          slopeLookupR_uA_per_ns > 0. && slopeLookupReferenceR_uA_per_ns > 0.)
 	  {  
    
	    invSlopeLookupR_ns_per_uA = 1. / slopeLookupR_uA_per_ns;
            invSlopeLookupRefR_ns_per_uA = 1. / slopeLookupReferenceR_uA_per_ns;
 
            lookupCorrectionR = f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] ->Eval(invSlopeLookupR_ns_per_uA) - f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] ->Eval(invSlopeLookupRefR_ns_per_uA);
 
             deltaTR_lookupCor = deltaTR_AveRefCor - lookupCorrectionR;
 
             validLookupCorrectionR =std::isfinite(invSlopeLookupR_ns_per_uA) && std::isfinite(invSlopeLookupRefR_ns_per_uA) && std::isfinite(lookupCorrectionR) && std::isfinite(deltaTR_lookupCor);
      
	  }    
   
	 }

	  }

       }




// ========================================================
// Case B - universal all-channels refined AWC
// ========================================================
bool validLookupUniversalAllL = false;
bool validLookupUniversalAllR = false;
double lookupUniversalAllCorrectionL = 0.;
double lookupUniversalAllCorrectionR = 0.;
double deltaTL_lookupCor_universalAll = 0.;
double deltaTR_lookupCor_universalAll = 0.;

RefinedAWCMeanInfo refinedAWCMeanInfo;
const bool foundRefinedAWCMean =useUniversalAWCAll &&GetRefinedAWCMeanInfo(refinedAWCAllMeanMap,anEvent->vth,anEvent->Vov,energyBinAverage,refinedAWCMeanInfo);
      

if(foundRefinedAWCMean)
{
  const double universalAWC_uA = refinedAWCMeanInfo.meanAll;

  // LEFT
  if(validLookupCorrectionL)
  {
    lookupUniversalAllCorrectionL = 1000. * universalAWC_uA *(invSlopeLookupL_ns_per_uA - invSlopeLookupRefL_ns_per_uA);
    deltaTL_lookupCor_universalAll = deltaTL_AveRefCor - lookupUniversalAllCorrectionL;
    validLookupUniversalAllL = std::isfinite(deltaTL_lookupCor_universalAll);
  }    


  // RIGHT
  if(validLookupCorrectionR)
  {
    lookupUniversalAllCorrectionR =1000. * universalAWC_uA * (invSlopeLookupR_ns_per_uA - invSlopeLookupRefR_ns_per_uA);
    deltaTR_lookupCor_universalAll = deltaTR_AveRefCor - lookupUniversalAllCorrectionR;
    validLookupUniversalAllR = std::isfinite(deltaTR_lookupCor_universalAll);
  }     
}


// ========================================================
// Case C - universal separated-sides refined AWC
// ========================================================

bool validLookupUniversalSidesL = false;
bool validLookupUniversalSidesR = false;

double lookupUniversalSidesCorrectionL = 0.;
double lookupUniversalSidesCorrectionR = 0.;

double deltaTL_lookupCor_universalSides = 0.;
double deltaTR_lookupCor_universalSides = 0.;


RefinedAWCMeanInfo refinedAWCSidesMeanInfo;

const bool foundRefinedAWCSidesMean =
  useUniversalAWCSides &&
  GetRefinedAWCMeanInfo(
    refinedAWCSidesMeanMap,
    anEvent->vth,
    anEvent->Vov,
    energyBinAverage,
    refinedAWCSidesMeanInfo
  );


if(foundRefinedAWCSidesMean)
{
  // ======================================================
  // LEFT: use the universal L coefficient
  // ======================================================
  const double universalAWC_L_uA = refinedAWCSidesMeanInfo.meanL;
  if(validLookupCorrectionL)
  {
    lookupUniversalSidesCorrectionL = 1000. *universalAWC_L_uA *(invSlopeLookupL_ns_per_uA -invSlopeLookupRefL_ns_per_uA); 
    deltaTL_lookupCor_universalSides = deltaTL_AveRefCor - lookupUniversalSidesCorrectionL;
    validLookupUniversalSidesL = std::isfinite(deltaTL_lookupCor_universalSides);
  }  

  // ======================================================
  // RIGHT: use the universal R coefficient
  // ======================================================
  const double universalAWC_R_uA = refinedAWCSidesMeanInfo.meanR;
  if(validLookupCorrectionR)
  {
    lookupUniversalSidesCorrectionR = 1000. *universalAWC_R_uA *(invSlopeLookupR_ns_per_uA - invSlopeLookupRefR_ns_per_uA);
    deltaTR_lookupCor_universalSides = deltaTR_AveRefCor - lookupUniversalSidesCorrectionR;
    validLookupUniversalSidesR = std::isfinite(deltaTR_lookupCor_universalSides);
  }    
}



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
	


        // 5. Slope-based amplitude walk correction

       // --- Left side
       if(validSlopeCorrectionL)
       {
       
       // Corrected DeltaT distribution
       h1_deltaT_tL_tAveRefCor_slopeCor[index2]->Fill(deltaTL_slopeCor);
  
       // Applied correction
       h1_slopeCorrection_L[index2] ->Fill(slopeCorrectionL);

       // Primary closure: DeltaT corrected vs 1/slope
        h2_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2]->Fill(invSlopeL_ns_per_uA,deltaTL_slopeCor);
        p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2]->Fill(invSlopeL_ns_per_uA, deltaTL_slopeCor);
  
        // Amplitude-walk closure: DeltaT corrected vs energy
        h2_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_slopeCor); 
        p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2] ->Fill(anEvent->energyL,deltaTL_slopeCor);

       // Delta T Ene corrected vs inv Slope
       h2_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2]->Fill(invSlopeL_ns_per_uA,deltaTL_eLCor);
       p1_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2]->Fill(invSlopeL_ns_per_uA,deltaTL_eLCor);	
       } 


       // Right side
       if(validSlopeCorrectionR)
       {
      
       // Corrected DeltaT distribution
       h1_deltaT_tR_tAveRefCor_slopeCor[index2]->Fill(deltaTR_slopeCor);
  
       // Applied correction
       h1_slopeCorrection_R[index2]->Fill(slopeCorrectionR);
  
       // Primary closure: DeltaT corrected vs 1/slope
       h2_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2]->Fill(invSlopeR_ns_per_uA,deltaTR_slopeCor);
       p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2]->Fill(invSlopeR_ns_per_uA,deltaTR_slopeCor );
 
       // Amplitude-walk closure: DeltaT corrected vs energy
       h2_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_slopeCor);
       p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_slopeCor);

       // Delta T Ene corrected vs inv Slope
       h2_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2]->Fill(invSlopeR_ns_per_uA,deltaTR_eRCor);
       p1_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2]->Fill(invSlopeR_ns_per_uA,deltaTR_eRCor);
       }



       // ========================================================
       // LUT-based amplitude walk correction
       // ========================================================

       // LEFT
       if(validLookupCorrectionL && h1_deltaT_tL_tAveRefCor_lookupCor.count(index2))
       {
       // Corrected DeltaT distribution
       h1_deltaT_tL_tAveRefCor_lookupCor[index2] ->Fill(deltaTL_lookupCor);
 
       // Applied correction
       h1_lookupCorrection_L[index2]->Fill(lookupCorrectionL);
 
       // Primary closure: corrected DeltaT vs 1/S_LUT
       h2_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor);
       p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor);
      
       // Closure vs energy
       h2_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor);
       p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor);
    
       // --------------------------------------------------------
       // Phase dependence after LUT amplitude-walk correction
       // --------------------------------------------------------
       if(p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL.count(index2))
       {
       h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2]->Fill(anEvent->t1fineL,deltaTL_lookupCor);
       p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2]->Fill(anEvent->t1fineL,deltaTL_lookupCor);
       h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2]->Fill(phaseRefAve,deltaTL_lookupCor);
       p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2]->Fill(phaseRefAve,deltaTL_lookupCor);
       }    
       }

 
       // RIGHT
       if(validLookupCorrectionR && h1_deltaT_tR_tAveRefCor_lookupCor.count(index2))
       {
        // Corrected DeltaT distribution
        h1_deltaT_tR_tAveRefCor_lookupCor[index2] ->Fill(deltaTR_lookupCor);
 
        // Applied correction
        h1_lookupCorrection_R[index2]->Fill(lookupCorrectionR);
  
        // Primary closure: corrected DeltaT vs 1/S_LUT
        h2_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor);
        p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor);
     
        // Closure vs energy
        h2_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor);
        p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor);
      
        if(p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR.count(index2))
        {
        h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2]->Fill(anEvent->t1fineR,deltaTR_lookupCor);
        p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2]->Fill(anEvent->t1fineR,deltaTR_lookupCor); 
        h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2]->Fill(phaseRefAve,deltaTR_lookupCor);
        p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2]->Fill(phaseRefAve,deltaTR_lookupCor);

	}   

       }



      // ========================================================
      // CASE B plots
      // ========================================================

       // LEFT
       if(validLookupUniversalAllL && h1_deltaT_tL_tAveRefCor_lookupCor_universalAll.count(index2))
       { 
         h1_deltaT_tL_tAveRefCor_lookupCor_universalAll[index2]->Fill(deltaTL_lookupCor_universalAll);
         h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor_universalAll);
         p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor_universalAll);
   
         h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor_universalAll);
         p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor_universalAll);
       } 
 
       //RIGHT
       if(validLookupUniversalAllR && h1_deltaT_tR_tAveRefCor_lookupCor_universalAll.count(index2))
       {
         h1_deltaT_tR_tAveRefCor_lookupCor_universalAll[index2]->Fill(deltaTR_lookupCor_universalAll);
         h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor_universalAll);
         p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor_universalAll);
 
         h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor_universalAll);
         p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor_universalAll);
       }


      // ========================================================
      // CASE C plots
      // ========================================================

      // LEFT
      if(validLookupUniversalSidesL && h1_deltaT_tL_tAveRefCor_lookupCor_universalSides.count(index2))
      {
        h1_deltaT_tL_tAveRefCor_lookupCor_universalSides[index2]->Fill(deltaTL_lookupCor_universalSides);
        h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor_universalSides);
        p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2]->Fill(invSlopeLookupL_ns_per_uA,deltaTL_lookupCor_universalSides);
        h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor_universalSides);
        p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2]->Fill(anEvent->energyL,deltaTL_lookupCor_universalSides);
      }


      // RIGHT
      if(validLookupUniversalSidesR && h1_deltaT_tR_tAveRefCor_lookupCor_universalSides.count(index2))
      {
        h1_deltaT_tR_tAveRefCor_lookupCor_universalSides[index2]->Fill(deltaTR_lookupCor_universalSides);
        h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor_universalSides);
        p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2]->Fill(invSlopeLookupR_ns_per_uA,deltaTR_lookupCor_universalSides);
        h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor_universalSides);
        p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2]->Fill(anEvent->energyR,deltaTR_lookupCor_universalSides);
      }




}
    
}



 
  std::map<double,TF1*> f_deltaTL_tAveRefCor_slopeCor_vs_invSlope;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_slopeCor_vs_invSlope;
  std::map<double,TF1*> f_deltaTL_tAveRefCor_slopeCor_vs_eL;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_slopeCor_vs_eR;

  // LUT correction closure fits
  std::map<double,TF1*> f_deltaTL_tAveRefCor_lookupCor_vs_invSlopeLookup;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_lookupCor_vs_invSlopeLookup;
  std::map<double,TF1*> f_deltaTL_tAveRefCor_lookupCor_vs_eL;
  std::map<double,TF1*> f_deltaTR_tAveRefCor_lookupCor_vs_eR;
 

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
   
  
      // ========================================================
      // 5. Slope-based amplitude walk correction
      // ========================================================

      // The slope-based histograms are created only for ith2 > 10.
      // Use count() to avoid creating empty map entries with operator[].

      if( h1_deltaT_tL_tAveRefCor_slopeCor.count(index2) && h1_deltaT_tR_tAveRefCor_slopeCor.count(index2) )
      { 
      // ------------------------------------------------------
      // 5.1 Corrected DeltaT distributions
      // ------------------------------------------------------

      f = FitAndSaveHisto(outFile,h1_deltaT_tL_tAveRefCor_slopeCor[index2],plotDir);
      f = FitAndSaveHisto(outFile,h1_deltaT_tR_tAveRefCor_slopeCor[index2],plotDir);

      // ------------------------------------------------------
      // 5.2 Applied slope correction
      // ------------------------------------------------------
      SaveHistoToCanvas(outFile,h1_slopeCorrection_L[index2],plotDir);
      SaveHistoToCanvas(outFile,h1_slopeCorrection_R[index2],plotDir);

      // ------------------------------------------------------
      // 5.3 Primary closure: DeltaT slope-corrected vs inverse slope
      // After correction, the fitted p1 should be compatible with zero.
      // ------------------------------------------------------
 
      f_deltaTL_tAveRefCor_slopeCor_vs_invSlope[index2] = FitAndSaveProfile(outFile,p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2],plotDir);
 
      f_deltaTR_tAveRefCor_slopeCor_vs_invSlope[index2] =FitAndSaveProfile(outFile,p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2],plotDir);
   
      if(f_deltaTL_tAveRefCor_slopeCor_vs_invSlope[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile, h2_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2],p1_deltaT_tL_tAveRefCor_slopeCor_vs_invSlope[index2],plotDir,f_deltaTL_tAveRefCor_slopeCor_vs_invSlope[index2],1,true,5);
      } 

      if(f_deltaTR_tAveRefCor_slopeCor_vs_invSlope[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2],p1_deltaT_tR_tAveRefCor_slopeCor_vs_invSlope[index2],plotDir,f_deltaTR_tAveRefCor_slopeCor_vs_invSlope[index2],1,true,5);
      }  


      // ------------------------------------------------------
      // 5.4 Amplitude-walk closure: DeltaT slope-corrected vs energy
      // Although the correction uses 1/slope, the residual dependence on signal amplitude should disappear.
      // ------------------------------------------------------
  
      f_deltaTL_tAveRefCor_slopeCor_vs_eL[index2] = FitAndSaveProfile(outFile,p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2],plotDir);
      f_deltaTR_tAveRefCor_slopeCor_vs_eR[index2] = FitAndSaveProfile(outFile,p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2],plotDir);
 
      if(f_deltaTL_tAveRefCor_slopeCor_vs_eL[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2],p1_deltaT_tL_tAveRefCor_slopeCor_vs_eL[index2],plotDir,f_deltaTL_tAveRefCor_slopeCor_vs_eL[index2]);
      }  
 
      if(f_deltaTR_tAveRefCor_slopeCor_vs_eR[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2],p1_deltaT_tR_tAveRefCor_slopeCor_vs_eR[index2],plotDir,f_deltaTR_tAveRefCor_slopeCor_vs_eR[index2]);
      }     
 
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2],p1_deltaT_tL_tAveRefCor_eCor_vs_inv_Slope[index2],plotDir);
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2],p1_deltaT_tR_tAveRefCor_eCor_vs_inv_Slope[index2],plotDir);

      }//5.  h1_deltaT_tL_tAveRefCor_slopeCor.count(index2)


      // ========================================================
      // 6. LUT-based amplitude walk correction
      // ========================================================

      if(h1_deltaT_tL_tAveRefCor_lookupCor.count(index2) && h1_deltaT_tR_tAveRefCor_lookupCor.count(index2))
      {
      // ------------------------------------------------------
      // 6.1 Corrected DeltaT distributions
      // ------------------------------------------------------
      f = FitAndSaveHisto(outFile,h1_deltaT_tL_tAveRefCor_lookupCor[index2],plotDir);
      f = FitAndSaveHisto(outFile,h1_deltaT_tR_tAveRefCor_lookupCor[index2],plotDir);
    
      // ------------------------------------------------------
      // 6.2 Applied correction
      // ------------------------------------------------------
      SaveHistoToCanvas(outFile,h1_lookupCorrection_L[index2],plotDir);
      SaveHistoToCanvas(outFile,h1_lookupCorrection_R[index2],plotDir);
    
      // ------------------------------------------------------
      // 6.3 Primary closure:
      // DeltaT LUT-corrected vs 1/S_LUT
      //
      // fitted p1 should be compatible with zero
      // ------------------------------------------------------
 
      f_deltaTL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] =FitAndSaveProfile(outFile,p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],plotDir);
      f_deltaTR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] =FitAndSaveProfile(outFile,p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],plotDir);
     
      if(f_deltaTL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],p1_deltaT_tL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],plotDir,f_deltaTL_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]);
      }      

 
      if(f_deltaTR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],p1_deltaT_tR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2],plotDir,f_deltaTR_tAveRefCor_lookupCor_vs_invSlopeLookup[index2]);
      }     

 
      // ------------------------------------------------------
      // 6.4 Closure vs energy
      //
      // fitted p1 should also be compatible with zero
      // ------------------------------------------------------ 
      f_deltaTL_tAveRefCor_lookupCor_vs_eL[index2] =FitAndSaveProfile(outFile,p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2],plotDir); 
      f_deltaTR_tAveRefCor_lookupCor_vs_eR[index2] = FitAndSaveProfile(outFile,p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2],plotDir);
    
      if(f_deltaTL_tAveRefCor_lookupCor_vs_eL[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2],p1_deltaT_tL_tAveRefCor_lookupCor_vs_eL[index2],plotDir,f_deltaTL_tAveRefCor_lookupCor_vs_eL[index2]);
      }    

      if(f_deltaTR_tAveRefCor_lookupCor_vs_eR[index2] != nullptr)
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2],p1_deltaT_tR_tAveRefCor_lookupCor_vs_eR[index2],plotDir,f_deltaTR_tAveRefCor_lookupCor_vs_eR[index2]);
      }     
      }//6. close if


      // ========================================================
      // LT correction - phase dependence before phase correction
      // ========================================================
 
      if(p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL.count(index2))
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2],p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2],plotDir);
   
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2],p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseRefAve[index2],plotDir);
      }  

      if(p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR.count(index2))
      {
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2],p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2],plotDir);
   
      SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2],p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseRefAve[index2],plotDir);
      }   


      // ========================================================
      // 7. Case B: universal all-channels refined AWC
      // ========================================================
      if(h1_deltaT_tL_tAveRefCor_lookupCor_universalAll.count(index2) && h1_deltaT_tR_tAveRefCor_lookupCor_universalAll.count(index2))
      {
        // DeltaT after AWC correction 
	f = FitAndSaveHisto(outFile,h1_deltaT_tL_tAveRefCor_lookupCor_universalAll[index2],plotDir);
        f = FitAndSaveHisto(outFile,h1_deltaT_tR_tAveRefCor_lookupCor_universalAll[index2],plotDir);

	// Closure vs 1/S_LUT
	if(p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup.count(index2)){
          SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2],p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2],plotDir);
	}
        
	if(p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup.count(index2)){
          SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2],p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_invSlopeLookup[index2],plotDir);
        }	
	
	// Closure vs energy
	if(p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL.count(index2)){
          SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2],p1_deltaT_tL_tAveRefCor_lookupCor_universalAll_vs_eL[index2],plotDir);
	}

        if(p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR.count(index2)){
          SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2],p1_deltaT_tR_tAveRefCor_lookupCor_universalAll_vs_eR[index2],plotDir);
        }

      }// close 7.

 
      // ========================================================
      // Case C: universal separated-sides refined AWC
      // ========================================================
 
     if(h1_deltaT_tL_tAveRefCor_lookupCor_universalSides.count(index2) && h1_deltaT_tR_tAveRefCor_lookupCor_universalSides.count(index2))
     {
       f = FitAndSaveHisto(outFile, h1_deltaT_tL_tAveRefCor_lookupCor_universalSides[index2],plotDir);
       f = FitAndSaveHisto(outFile,h1_deltaT_tR_tAveRefCor_lookupCor_universalSides[index2],plotDir);

       if(p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup.count(index2))
       {
         SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2],p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2],plotDir);
       }    

       if(p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup.count(index2))
       {
         SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2],p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_invSlopeLookup[index2],plotDir);
       }   

       if(p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL.count(index2))
       {
         SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2],p1_deltaT_tL_tAveRefCor_lookupCor_universalSides_vs_eL[index2],plotDir);
        }   

        if(p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR.count(index2))
        {
          SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2],p1_deltaT_tR_tAveRefCor_lookupCor_universalSides_vs_eR[index2],plotDir);
        }    

     }      

  
    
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


  // ========================================================
  // LUT amplitude-walk correction + phase correction
  // ========================================================

  // Final time distributions
  std::map<double,TH1F*> h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor;
  std::map<double,TH1F*> h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor;
  std::map<double,TH1F*> h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor;
 
  // Final phase closure
  std::map<double,TH2F*> h2_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL;
  std::map<double,TH2F*> h2_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR;
  std::map<double,TProfile*> p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL;
  std::map<double,TProfile*> p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR;
 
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
	    
	    
	    // ========================================================
            // Slope-LT + phase final objects
            // ========================================================
 
            if(p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL.count(index2) && p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2] != nullptr)
            {
            h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor[index2] = new TH1F(Form("h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_%s",labelLR_energyBin.c_str()),";t_{L}^{LT cor, ph} - t_{avg}^{REF,cor} [ps];Events",nbins,minT,maxT);
   
            h2_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2] = new TH2F(Form("h2_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L}^{LT cor,ph} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,nbins2d,minT,maxT);
   
            p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2] =new TProfile(Form("p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL_%s",labelLR_energyBin.c_str()),";t1fine_{L};t_{L}^{LT cor,ph} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

	    }   

            if(p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR.count(index2) && p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2] != nullptr)
	    {
            h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor[index2] =new TH1F(Form("h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_%s",labelLR_energyBin.c_str()),";t_{R}^{LT cor, ph} - t_{avg}^{REF,cor} [ps];Events",nbins,minT,maxT);
    
            h2_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2]=new TH2F(Form("h2_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";t1fine_{R};t_{R}^{LT cor,ph} - t_{avg}^{REF,cor} [ps];Events",nbins2d,0.,1024.,nbins2d,minT,maxT);
 
            p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2] = new TProfile(Form("p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR_%s",labelLR_energyBin.c_str()),";t1fine_{R};t_{R}^{LT cor,ph} - t_{avg}^{REF,cor} [ps]",nbinsProf,0.,1024.);

	    }    

            // Average time: book only when both sides exist
            if(p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL.count(index2) && p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR.count(index2))
            {
            h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor[index2] = new TH1F(Form("h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor_%s",labelLR_energyBin.c_str()),";t_{avg}^{LT cor,ph} - t_{avg}^{REF,cor} [ps];Events",nbins,minT,maxT);
	    }   
	      
	    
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





	  // ========================================================
          // Recompute LUT amplitude-walk correction in Loop 3
          // ========================================================
 
          bool validLookupAmpCorrectionL = false;
          bool validLookupAmpCorrectionR = false;
          double deltaTL_lookupCor_L3 = 0.;
          double deltaTR_lookupCor_L3 = 0.;
          SlopeLookupParameters lookupParametersL_L3;
          SlopeLookupParameters lookupParametersR_L3;
 
          if(useSlopeLookup && anEvent->vth > 10)
	  {

           // LEFT
           const bool foundLookupL = GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"L",anEvent->vth,anEvent->Vov,energyBinAverage,lookupParametersL_L3);
        
           if(foundLookupL && f_deltaTL_tAveRefCor_vs_invSlopeLookup.count(index2) &&
           f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] != nullptr && f_eL.count(index2) &&
           f_eL[index2] != nullptr && anEvent->energyL >= lookupParametersL_L3.fitEmin && anEvent->energyL <= lookupParametersL_L3.fitEmax)
	   {    
           const double slopeEvent = lookupParametersL_L3.p0 + lookupParametersL_L3.p1 * anEvent->energyL;
           const double energyReference = f_eL[index2]->GetParameter(1);
           const double slopeReference = lookupParametersL_L3.p0 + lookupParametersL_L3.p1 * energyReference;
  
           if(slopeEvent > 0. && slopeReference > 0. && std::isfinite(slopeEvent) && std::isfinite(slopeReference))
           {   
           const double invSlopeEvent = 1. / slopeEvent;
           const double invSlopeReference = 1. / slopeReference; 
           const double lookupCorrection =
           f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2]->Eval(invSlopeEvent) - f_deltaTL_tAveRefCor_vs_invSlopeLookup[index2] ->Eval(invSlopeReference);
           deltaTL_lookupCor_L3 = anEvent->timeL - tAve_ref_cor -lookupCorrection;
           validLookupAmpCorrectionL = std::isfinite(deltaTL_lookupCor_L3);
    
	   }
	   }

           // RIGHT
           const bool foundLookupR = GetSlopeLookupParameters(slopeLookupMap,anEvent->barID,"R",anEvent->vth,anEvent->Vov,energyBinAverage,lookupParametersR_L3);
      
           if(foundLookupR && f_deltaTR_tAveRefCor_vs_invSlopeLookup.count(index2) &&
           f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2] != nullptr &&
           f_eR.count(index2) && f_eR[index2] != nullptr &&
           anEvent->energyR >= lookupParametersR_L3.fitEmin && anEvent->energyR <= lookupParametersR_L3.fitEmax)
           { 
           const double slopeEvent =lookupParametersR_L3.p0 + lookupParametersR_L3.p1 * anEvent->energyR;
           const double energyReference = f_eR[index2]->GetParameter(1);
           const double slopeReference = lookupParametersR_L3.p0 + lookupParametersR_L3.p1 * energyReference;
 
           if(slopeEvent > 0. && slopeReference > 0. && std::isfinite(slopeEvent) && std::isfinite(slopeReference))
           {  
           const double invSlopeEvent = 1. / slopeEvent;
           const double invSlopeReference = 1. / slopeReference;
           const double lookupCorrection =
           f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]->Eval(invSlopeEvent) - f_deltaTR_tAveRefCor_vs_invSlopeLookup[index2]->Eval(invSlopeReference);
           deltaTR_lookupCor_L3 =anEvent->timeR - tAve_ref_cor -lookupCorrection;
           validLookupAmpCorrectionR = std::isfinite(deltaTR_lookupCor_L3);
    
	   }
	   }
	  }
 
         // ========================================================
         // LUT phase correction: C_phase(phi) = Profile(phi) - Profile(phi_ref)
         // ========================================================
 
         bool validLookupPhaseCorrectionL = false;
         bool validLookupPhaseCorrectionR = false;
         double lookupPhaseCorrectionL = 0.;
         double lookupPhaseCorrectionR = 0.;
         double deltaTL_lookupCor_phaseCor = 0.;
         double deltaTR_lookupCor_phaseCor = 0.;
 
         // LEFT
         if(validLookupAmpCorrectionL && p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL.count(index2) && p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2] != nullptr)
         { 
         TProfile* phaseProfileL = p1_deltaT_tL_tAveRefCor_lookupCor_vs_phaseL[index2];
         const int phaseBinL = phaseProfileL->FindBin(anEvent->t1fineL);
         const int phaseBinReferenceL =phaseProfileL->FindBin(h1_phaseL[index2]->GetMean());
   
         // Avoid using empty profile bins
         if(phaseProfileL->GetBinEntries(phaseBinL) > 0. && phaseProfileL->GetBinEntries(phaseBinReferenceL) > 0.)
         {
         lookupPhaseCorrectionL = phaseProfileL->GetBinContent(phaseBinL) - phaseProfileL->GetBinContent(phaseBinReferenceL);
         deltaTL_lookupCor_phaseCor = deltaTL_lookupCor_L3 - lookupPhaseCorrectionL;
         validLookupPhaseCorrectionL = std::isfinite(deltaTL_lookupCor_phaseCor);
  
	 } 
	 }

         // RIGHT
         if(validLookupAmpCorrectionR && p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR.count(index2) && p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2] != nullptr)
         { 
         TProfile* phaseProfileR = p1_deltaT_tR_tAveRefCor_lookupCor_vs_phaseR[index2];
         const int phaseBinR = phaseProfileR->FindBin(anEvent->t1fineR);
         const int phaseBinReferenceR = phaseProfileR->FindBin(h1_phaseR[index2]->GetMean());
  
         if(phaseProfileR->GetBinEntries(phaseBinR) > 0. && phaseProfileR->GetBinEntries(phaseBinReferenceR) > 0.)
         {
         lookupPhaseCorrectionR = phaseProfileR->GetBinContent(phaseBinR) - phaseProfileR->GetBinContent(phaseBinReferenceR);
         deltaTR_lookupCor_phaseCor = deltaTR_lookupCor_L3 - lookupPhaseCorrectionR;
         validLookupPhaseCorrectionR = std::isfinite(deltaTR_lookupCor_phaseCor);
	 }
	 }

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

  

	  // ========================================================
          // Final LUT + phase corrected quantities
          // ========================================================
         
	  // LEFT
          if(validLookupPhaseCorrectionL && h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor.count(index2))
          {
          h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor[index2] ->Fill(deltaTL_lookupCor_phaseCor);
          h2_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2]->Fill(anEvent->t1fineL,deltaTL_lookupCor_phaseCor ); 
          p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2]->Fill(anEvent->t1fineL,deltaTL_lookupCor_phaseCor);
	  }   

          // RIGHT
          if(validLookupPhaseCorrectionR && h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor.count(index2))
          {
          h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor[index2]->Fill(deltaTR_lookupCor_phaseCor);
          h2_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2] ->Fill(anEvent->t1fineR,deltaTR_lookupCor_phaseCor);
          p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2]->Fill(anEvent->t1fineR,deltaTR_lookupCor_phaseCor);
	  }    

          // --------------------------------------------------------
          // Average time
          // --------------------------------------------------------
          if(validLookupPhaseCorrectionL && validLookupPhaseCorrectionR && h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor.count(index2))
          { 
          const double deltaTAve_lookupCor_phaseCor =0.5*(deltaTL_lookupCor_phaseCor + deltaTR_lookupCor_phaseCor);
          h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor[index2] ->Fill(deltaTAve_lookupCor_phaseCor);
	  } 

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
   
   
   
   
   // ========================================================
   // Draw/save final LUT + phase results
   // ========================================================

   for(auto& it : h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor)
   {
   const double index2 = it.first;
   outFile->cd();

   // ------------------------------------------------------
   // Final time resolutions
   // ------------------------------------------------------
   f = FitAndSaveHisto(outFile,h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor[index2],plotDir);
  
   if(h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor.count(index2))
   {
    f = FitAndSaveHisto(outFile, h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor[index2], plotDir);
   }

   if(h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor.count(index2))
   {
    f = FitAndSaveHisto(outFile,h1_deltaT_tAve_tAveRefCor_lookupCor_phaseCor[index2],plotDir);
   } 

  // ------------------------------------------------------
  // Phase closure
  // ------------------------------------------------------

  if(p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL.count(index2))
  {
    SaveProfileOverlayToCanvas(outFile,h2_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2],p1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_vs_phaseL[index2],plotDir);
  }   
 

  if(p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR.count(index2))
  {
    SaveProfileOverlayToCanvas(outFile,h2_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2],p1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_vs_phaseR[index2],plotDir);
  }   

   }
   
   

  int bytes = outFile -> Write();
  SortPlotsByQuantity(plotDir);
  std::cout << "============================================"  << std::endl;
  std::cout << "nr of  B written:  " << int(bytes)             << std::endl;
  std::cout << "nr of KB written:  " << int(bytes/1024.)       << std::endl;
  std::cout << "nr of MB written:  " << int(bytes/1024./1024.) << std::endl;
  std::cout << "============================================"  << std::endl;
}
