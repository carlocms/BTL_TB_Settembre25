#include <TFile.h>
#include <TKey.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TString.h>

#include <set>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <regex>
#include <string>
#include <vector>


// ============================================================================
// Metadata encoded in the TProfile name
// ============================================================================
struct ProfileInfo
{
  std::string name;
  std::string side;
  int barID = -1;
  double Vov = 0.;
  int vth = -1;
  int energyBin = -1;
};


// ============================================================================
// Linear-fit result for
//
//   S(E) = p0 + p1 * E
// ============================================================================
struct LinearFitResult
{
  bool valid = false;
  int nPoints = 0;

  double fitMin = 0.;
  double fitMax = 0.;

  double p0 = 0.;
  double p0Error = 0.;

  double p1 = 0.;
  double p1Error = 0.;

  double chi2 = 0.;
  double ndf = 0.;
};


// ============================================================================
// Parse names of the form
//
// p1_slopeL_energyL_bar08_Vov3.00_th25_energyBin01
// p1_slopeR_energyR_bar08_Vov3.00_th25_energyBin01
// ============================================================================
bool ParseSlopeProfileName(const std::string& name, ProfileInfo& info)
{ 
  static const std::regex reL(R"(^p1_slopeL_energyL_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)");
  static const std::regex reR(R"(^p1_slopeR_energyR_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)");
  std::smatch match;

  if(std::regex_match(name,match,reL))
  {
    info.name = name;
    info.side = "L";
    info.barID = std::stoi(match[1].str());
    info.Vov = std::stod(match[2].str());
    info.vth = std::stoi(match[3].str());
    info.energyBin = std::stoi(match[4].str());
    return true;
  }

  if(std::regex_match(name,match,reR))
  {
    info.name = name;
    info.side = "R";
    info.barID = std::stoi(match[1].str());
    info.Vov = std::stod(match[2].str());
    info.vth = std::stoi(match[3].str());
    info.energyBin = std::stoi(match[4].str());
    return true;
  }

  return false;
}


// ============================================================================
// Build a TGraphErrors from the TProfile.
//
// IMPORTANT:
//   SetErrorOption("") forces the standard TProfile error, i.e. the error on
//   the mean, even if the profile was previously saved with option "s".
//
// Only bins with at least minEntriesPerBin entries are used.
// ============================================================================
TGraphErrors* BuildProfileGraph(
    TProfile* profile,
    const int minEntriesPerBin,
    const double requestedFitMin,
    const double requestedFitMax,
    double& actualFitMin,
    double& actualFitMax)
{
  if(!profile)
    return nullptr;

  // Standard error on the mean, not RMS/standard deviation.
  profile->SetErrorOption("");

  TGraphErrors* graph = new TGraphErrors();

  int point = 0;
  actualFitMin = std::numeric_limits<double>::max();
  actualFitMax = -std::numeric_limits<double>::max();

  for(int bin = 1; bin <= profile->GetNbinsX(); ++bin)
  {
    const double entries = profile->GetBinEntries(bin);
    if(entries < minEntriesPerBin)
      continue;

    const double x = profile->GetXaxis()->GetBinCenter(bin);

    if(requestedFitMin >= 0. && x < requestedFitMin)
      continue;

    if(requestedFitMax > requestedFitMin && x > requestedFitMax)
      continue;

    const double y = profile->GetBinContent(bin);
    const double ey = profile->GetBinError(bin);

    if(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(ey) || ey <= 0.)
    {  
      continue;
    }

    graph->SetPoint(point,x,y);
    graph->SetPointError(point,0.,ey);

    actualFitMin = std::min(actualFitMin,x);
    actualFitMax = std::max(actualFitMax,x);

    ++point;
  }

  if(point == 0)
  {
    delete graph;
    return nullptr;
  }

  return graph;
}


// ============================================================================
// Fit S(E) = p0 + p1 E
// ============================================================================
LinearFitResult FitSlopeProfile(
    TProfile* profile,
    const ProfileInfo& info,
    const int minEntriesPerBin,
    const int minFitPoints,
    const double requestedFitMin,
    const double requestedFitMax,
    TGraphErrors*& graph,
    TF1*& fit,
    TGraphErrors*& residualGraph)
{
  LinearFitResult result;

  graph = nullptr;
  fit = nullptr;
  residualGraph = nullptr;

  double actualFitMin = 0.;
  double actualFitMax = 0.;
  graph = BuildProfileGraph(profile,minEntriesPerBin,requestedFitMin,requestedFitMax,actualFitMin,actualFitMax);
    
  if(!graph)
    return result;

  result.nPoints = graph->GetN();
  result.fitMin = actualFitMin;
  result.fitMax = actualFitMax;

  if(result.nPoints < minFitPoints || actualFitMax <= actualFitMin)
    return result;

  graph->SetName(Form("g_slopeLookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.barID,info.side.c_str(),info.Vov,info.vth,info.energyBin));
       
  graph->SetTitle(Form(";Energy_{%s} [ADC];#LTslope_{%s}#GT [#muA/ns]",info.side.c_str(),info.side.c_str()));
    
  fit = new TF1(Form("f_slopeLookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.barID,info.side.c_str(),info.Vov,info.vth,info.energyBin),"pol1",actualFitMin,actualFitMax);
         
  const int fitStatus = graph->Fit(fit,"QRS");

  if(fitStatus != 0)
  {
    std::cerr
      << "[WARNING] Linear fit failed for "
      << info.name
      << " with status "
      << fitStatus
      << std::endl;

    return result;
  }

  result.p0 = fit->GetParameter(0);
  result.p0Error = fit->GetParError(0);

  result.p1 = fit->GetParameter(1);
  result.p1Error = fit->GetParError(1);

  result.chi2 = fit->GetChisquare();
  result.ndf = fit->GetNDF();

  result.valid =
    std::isfinite(result.p0) &&
    std::isfinite(result.p0Error) &&
    std::isfinite(result.p1) &&
    std::isfinite(result.p1Error);

  if(!result.valid)
    return result;

  // --------------------------------------------------------------------------
  // Residual graph
  // --------------------------------------------------------------------------
  residualGraph = new TGraphErrors();

  residualGraph->SetName(Form("g_slopeLookupResidual_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.barID,info.side.c_str(),info.Vov,info.vth,info.energyBin));
      
  residualGraph->SetTitle(Form(";Energy_{%s} [ADC];Data - linear fit [#muA/ns]",info.side.c_str()));
   
  for(int i = 0; i < graph->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    graph->GetPoint(i,x,y);

    const double ey = graph->GetErrorY(i);
    const double residual = y - fit->Eval(x);

    residualGraph->SetPoint(i,x,residual);
    residualGraph->SetPointError(i,0.,ey);
  }

  return result;
}


// ============================================================================
// Save calibration canvas: fit on top, residuals on bottom.
// ============================================================================
void SaveFitCanvas(
    TGraphErrors* graph,
    TF1* fit,
    TGraphErrors* residualGraph,
    const ProfileInfo& info,
    const LinearFitResult& result,
    const std::string& plotDir)
{
  if(!graph || !fit || !residualGraph || !result.valid)
    return;

  const std::string canvasName = Form("c_slopeLookupFit_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.barID,info.side.c_str(),info.Vov,info.vth,info.energyBin);
       
  TCanvas* canvas = new TCanvas(canvasName.c_str(),"",1000,850);

  TPad* padTop = new TPad("padTop","",0.,0.30,1.,1.);
  TPad* padBottom = new TPad("padBottom","",0.,0.,1.,0.30);

  padTop->SetBottomMargin(0.03);
  padTop->SetLeftMargin(0.14);
  padTop->SetRightMargin(0.05);
  padTop->SetGridx();
  padTop->SetGridy();

  padBottom->SetTopMargin(0.03);
  padBottom->SetBottomMargin(0.34);
  padBottom->SetLeftMargin(0.14);
  padBottom->SetRightMargin(0.05);
  padBottom->SetGridx();
  padBottom->SetGridy();

  padTop->Draw();
  padBottom->Draw();

  // --------------------------------------------------------------------------
  // Top pad
  // --------------------------------------------------------------------------
  padTop->cd();

  graph->SetMarkerStyle(20);
  graph->SetMarkerSize(0.85);
  graph->SetMarkerColor(kBlack);
  graph->SetLineColor(kBlack);

  graph->Draw("AP");

  graph->GetXaxis()->SetLabelSize(0.);
  graph->GetXaxis()->SetTitleSize(0.);

  graph->GetYaxis()->SetTitleSize(0.055);
  graph->GetYaxis()->SetLabelSize(0.045);
  graph->GetYaxis()->SetTitleOffset(1.15);

  fit->SetLineColor(kRed+1);
  fit->SetLineWidth(3);
  fit->Draw("same");

  TLegend* legend = new TLegend(0.60,0.73,0.85,0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.040);
  legend->AddEntry(graph,"TProfile points (error on mean)","pe");
  legend->AddEntry(fit,"S(E) = p_{0} + p_{1}E","l");
  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.037);

  latex.DrawLatex(0.17,0.85,Form("bar %02d, side %s, i_{th2} = %d DAC, V_{ov} = %.2f V",info.barID,info.side.c_str(),info.vth,info.Vov));
 
  latex.DrawLatex(0.17,0.79,Form("p_{0} = %.6g #pm %.2g #muA/ns",result.p0,result.p0Error));
  latex.DrawLatex(0.17,0.73,Form("p_{1} = %.6g #pm %.2g #muA/(ns#upointADC)",result.p1,result.p1Error));
  
  if(result.ndf > 0.)
  {
    latex.DrawLatex(0.17,0.67,Form("#chi^{2}/ndf = %.2f",result.chi2/result.ndf));
  }   

  // --------------------------------------------------------------------------
  // Bottom pad: residuals
  // --------------------------------------------------------------------------
  padBottom->cd();

  residualGraph->SetMarkerStyle(20);
  residualGraph->SetMarkerSize(0.75);
  residualGraph->SetMarkerColor(kBlack);
  residualGraph->SetLineColor(kBlack);

  residualGraph->Draw("AP");

  residualGraph->GetXaxis()->SetTitleSize(0.12);
  residualGraph->GetXaxis()->SetLabelSize(0.10);
  residualGraph->GetXaxis()->SetTitleOffset(1.05);

  residualGraph->GetYaxis()->SetTitleSize(0.10);
  residualGraph->GetYaxis()->SetLabelSize(0.085);
  residualGraph->GetYaxis()->SetTitleOffset(0.58);
  residualGraph->GetYaxis()->SetNdivisions(505);

  TLine* zeroLine = new TLine(result.fitMin,0.,result.fitMax,0.);
 
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("same");

  canvas->SaveAs(Form("%s/%s.png",plotDir.c_str(),canvasName.c_str()));
  canvas->SaveAs(Form("%s/%s.pdf",plotDir.c_str(),canvasName.c_str()));
    
  delete zeroLine;
  delete legend;
  delete padTop;
  delete padBottom;
  delete canvas;
}


// ============================================================================
// MAIN MACRO
//
// barID = 8  -> analyze bar 08 only (default)
// barID = 5  -> analyze bar 05 only
// barID = -1 -> analyze all bars found in the ROOT file
//
// fitEnergyMin < 0 -> automatically use first populated/valid energy bin
// ============================================================================
void fitSlopeLookupProfiles(
    const int barID = -1,
    const double fitEnergyMin = -1.,
    const double fitEnergyMax = 940.,
    const int minEntriesPerBin = 20,
    const int minFitPoints = 4,
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root")
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // --------------------------------------------------------------------------
  // Output paths
  // --------------------------------------------------------------------------
  const std::string payloadBaseDir =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/test";

  const std::string plotBaseDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_parametrization";

  const std::string tag = (barID >= 0) ? Form("bar%02d",barID) : std::string("allBars");
  const std::string plotDir = plotBaseDir + "/" + tag;
 
  gSystem->mkdir(payloadBaseDir.c_str(),true);
  gSystem->mkdir(plotDir.c_str(),true);

  const std::string txtFileName = payloadBaseDir + "/slopeLookup_fitParameters_" + tag + ".tsv";
  const std::string rootFileName = payloadBaseDir + "/slopeLookup_fitObjects_" + tag + ".root";
 
  std::cout
    << "[INFO] Input ROOT file: " << inputFileName << "\n"
    << "[INFO] Calibration payload: " << txtFileName << "\n"
    << "[INFO] ROOT fit objects: " << rootFileName << "\n"
    << "[INFO] Plot directory: " << plotDir
    << std::endl;

  // --------------------------------------------------------------------------
  // Input ROOT file
  // --------------------------------------------------------------------------
  TFile* inFile = TFile::Open(inputFileName,"READ");

  if(!inFile || inFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;
    return;
  }

// --------------------------------------------------------------------------
// Find all slope-vs-energy TProfiles
//
// The input ROOT file can contain several ROOT cycles of the same object
// (e.g. ;1, ;2, ;3, ...) because it was written in UPDATE mode.
// GetName() returns the same nominal name for all cycles.
//
// Keep each nominal TProfile only once.
// Later, inFile->Get(name) automatically retrieves the latest cycle.
// --------------------------------------------------------------------------

std::vector<ProfileInfo> profiles;
std::set<std::string> seenProfileNames;

TIter next(inFile->GetListOfKeys());
TObject* object = nullptr;

while((object = next()))
{
  const std::string name = object->GetName();

  ProfileInfo info;

  if(!ParseSlopeProfileName(name,info))
    continue;

  // Slope is defined only for ith2 > ith1 = 10
  if(info.vth <= 10)
    continue;

  // Optional single-bar selection.
  // barID = -1 keeps all bars.
  if(barID >= 0 && info.barID != barID)
    continue;

  // --------------------------------------------------------
  // Remove duplicated ROOT cycles
  // --------------------------------------------------------
  if(!seenProfileNames.insert(name).second)
    continue;

  profiles.push_back(info);
}



  std::sort(
    profiles.begin(),
    profiles.end(),
    [](const ProfileInfo& a,const ProfileInfo& b)
    {
      if(a.barID != b.barID)
        return a.barID < b.barID;

      if(a.side != b.side)
        return a.side < b.side;

      if(a.Vov != b.Vov)
        return a.Vov < b.Vov;

      if(a.vth != b.vth)
        return a.vth < b.vth;

      return a.energyBin < b.energyBin;
    }
  );

  if(profiles.empty())
  {
    std::cerr
      << "[ERROR] No p1_slopeL/R_energyL/R profiles found for requested selection."
      << std::endl;

    inFile->Close();
    delete inFile;
    return;
  }

  std::cout
    << "[INFO] Found "
    << profiles.size()
    << " slope-vs-energy profiles."
    << std::endl;

  // --------------------------------------------------------------------------
  // Output TSV
  // --------------------------------------------------------------------------
  std::ofstream txt(txtFileName.c_str());

  if(!txt.is_open())
  {
    std::cerr
      << "[ERROR] Cannot create output text file:\n"
      << txtFileName
      << std::endl;

    inFile->Close();
    delete inFile;
    return;
  }

  txt << std::setprecision(12);
  txt << "# Slope lookup linear parametrization\n";
  txt << "# Model: S(E) = p0 + p1 * E\n";
  txt << "# S in microA/ns, E in ADC\n";
  txt << "# TProfile errors are forced to the standard error on the mean.\n";
  txt << "#\n";
  txt << "bar\tside\tith2\tVov\tenergyBin\tnPoints\tfitEmin\tfitEmax\tp0\tp0Error\tp1\tp1Error\tchi2\tndf\tchi2ndf\n";

  // --------------------------------------------------------------------------
  // ROOT output containing fitted graphs/functions
  // --------------------------------------------------------------------------
  TFile* outRoot = TFile::Open(rootFileName.c_str(),"RECREATE");

  if(!outRoot || outRoot->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot create ROOT output file:\n"
      << rootFileName
      << std::endl;

    txt.close();
    inFile->Close();
    delete inFile;
    return;
  }

  // --------------------------------------------------------------------------
  // Process profiles
  // --------------------------------------------------------------------------
  int nSuccessfulFits = 0;

  for(const auto& info : profiles)
  {
    TProfile* profile = dynamic_cast<TProfile*>(inFile->Get(info.name.c_str()));
  
    if(!profile)
    {
      std::cerr
        << "[WARNING] Cannot retrieve profile "
        << info.name
        << std::endl;
      continue;
    }

    TGraphErrors* graph = nullptr;
    TF1* fit = nullptr;
    TGraphErrors* residualGraph = nullptr;
    LinearFitResult result = FitSlopeProfile(profile,info,minEntriesPerBin,minFitPoints,fitEnergyMin,fitEnergyMax,graph,fit,residualGraph);
     
    if(!result.valid)
    {
      std::cerr
        << "[SKIP] Invalid/insufficient fit for "
        << info.name
        << " (N points = "
        << result.nPoints
        << ")"
        << std::endl;

      if(graph) delete graph;
      if(fit) delete fit;
      if(residualGraph) delete residualGraph;
      continue;
    }

    const double chi2ndf =
      (result.ndf > 0.) ?
      result.chi2/result.ndf :
      0.;

    // ------------------------------------------------------------------------
    // Text payload
    // ------------------------------------------------------------------------
    txt
      << info.barID << "\t"
      << info.side << "\t"
      << info.vth << "\t"
      << info.Vov << "\t"
      << info.energyBin << "\t"
      << result.nPoints << "\t"
      << result.fitMin << "\t"
      << result.fitMax << "\t"
      << result.p0 << "\t"
      << result.p0Error << "\t"
      << result.p1 << "\t"
      << result.p1Error << "\t"
      << result.chi2 << "\t"
      << result.ndf << "\t"
      << chi2ndf
      << "\n";

    // ------------------------------------------------------------------------
    // Terminal summary
    // ------------------------------------------------------------------------
    std::cout
      << "[FIT] bar " << info.barID
      << " side " << info.side
      << " ith2 " << info.vth
      << " Vov " << info.Vov
      << " energyBin " << info.energyBin
      << " : S(E) = ("
      << result.p0
      << " +/- "
      << result.p0Error
      << ") + ("
      << result.p1
      << " +/- "
      << result.p1Error
      << ") E"
      << "   chi2/ndf = "
      << chi2ndf
      << std::endl;

    // ------------------------------------------------------------------------
    // Save QA canvas
    // ------------------------------------------------------------------------
    SaveFitCanvas(graph,fit,residualGraph,info,result,plotDir);

    // ------------------------------------------------------------------------
    // Save graph, fit and residuals in a separate ROOT calibration file
    // ------------------------------------------------------------------------
    outRoot->cd();
    graph->Write();
    fit->Write();
    residualGraph->Write();

    ++nSuccessfulFits;

    delete graph;
    delete fit;
    delete residualGraph;
  }

  // --------------------------------------------------------------------------
  // Cleanup
  // --------------------------------------------------------------------------
  txt.close();

  outRoot->Write();
  outRoot->Close();
  delete outRoot;

  inFile->Close();
  delete inFile;

  std::cout
    << "\n============================================================\n"
    << "Slope lookup parametrization completed\n"
    << "  successful fits = " << nSuccessfulFits << "\n"
    << "  payload          = " << txtFileName << "\n"
    << "  ROOT objects     = " << rootFileName << "\n"
    << "  plots            = " << plotDir << "\n"
    << "============================================================"
    << std::endl;
}

