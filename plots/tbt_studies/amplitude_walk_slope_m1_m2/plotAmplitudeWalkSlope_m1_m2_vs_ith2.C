#include <TFile.h>
#include <TKey.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TLatex.h>
#include <TROOT.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <string>
#include <vector>


struct SlopeFitResult
{
  double m  = 0.;
  double em = 0.;
  bool valid = false;
};


struct ThresholdSlopeData
{
  int ith2 = -1;

  SlopeFitResult time1L;
  SlopeFitResult time2L;

  SlopeFitResult time1R;
  SlopeFitResult time2R;
};


// ------------------------------------------------------------
// Retrieve the slope and its error from a linear TF1.
//
// For pol1:
//   parameter 0 -> intercept
//   parameter 1 -> slope
// ------------------------------------------------------------
SlopeFitResult GetSlopeResult(TF1* fit,const int slopeParameter = 1)
{
  SlopeFitResult result;

  if(fit == nullptr)
    return result;

  if(slopeParameter < 0 || slopeParameter >= fit->GetNpar())
  {
    std::cerr
      << "[GetSlopeResult] Invalid parameter index "
      << slopeParameter
      << " for function "
      << fit->GetName()
      << std::endl;

    return result;
  }

  result.m  = fit->GetParameter(slopeParameter);
  result.em = fit->GetParError(slopeParameter);
  result.valid = std::isfinite(result.m) && std::isfinite(result.em) && result.em >= 0.;
  return result;
}

// ------------------------------------------------------------
// Extract metadata from a TF1 name.
//
// Expected ending:
//
//   _bar07_Vov3.00_th32_energyBin01
//
// The function returns:
//   barID
//   Vov
//   ith2
//   energyBin
// ------------------------------------------------------------
bool ParseFitName(const std::string& functionName,int& barID,double& Vov,int& ith2,int& energyBin)
{
  static const std::regex nameRegex(R"(.*_bar([0-9]+)_Vov([0-9]+\.[0-9]+)_th([0-9]+)_energyBin([0-9]+)$)");
  std::smatch match;

  if(!std::regex_match(functionName,match,nameRegex))
    return false;

  if(match.size() != 5)
    return false;

  try
  {
    barID     = std::stoi(match[1].str());
    Vov       = std::stod(match[2].str());
    ith2      = std::stoi(match[3].str());
    energyBin = std::stoi(match[4].str());
  }
  catch(const std::exception& exception)
  {
    std::cerr
      << "[ParseFitName] Cannot parse function name: "
      << functionName
      << "\nReason: "
      << exception.what()
      << std::endl;

    return false;
  }

  return true;
}

// ------------------------------------------------------------
// Basic graph style
// ------------------------------------------------------------
void StyleSlopeGraph(TGraphErrors* graph,const int color,const int markerStyle)
{
  if(graph == nullptr)
    return;

  graph->SetMarkerColor(color);
  graph->SetLineColor(color);

  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);

  graph->SetLineWidth(2);
}


// ------------------------------------------------------------
// Compute an automatic y range from one or more TGraphErrors.
// The range includes the vertical error bars and allows
// asymmetric lower/upper margins.
// ------------------------------------------------------------
bool GetAutomaticYRange(
    const std::vector<const TGraphErrors*>& graphs,
    double& yMinimum,
    double& yMaximum,
    const double lowerMarginFraction = 0.10,
    const double upperMarginFraction = 0.30,
    const double minimumHalfWidth = 0.02,
    const bool includeZero = false)
{
  double globalMinimum = std::numeric_limits<double>::max();
  double globalMaximum = -std::numeric_limits<double>::max();
  int validPoints = 0;

  for(const TGraphErrors* graph : graphs)
  {
    if(graph == nullptr)
      continue;

    for(int point = 0; point < graph->GetN(); ++point)
    {
      double x = 0.;
      double y = 0.;
      graph->GetPoint(point,x,y);
      const double errorY = std::abs(graph->GetErrorY(point));

      if(!std::isfinite(y) || !std::isfinite(errorY))
        continue;

      globalMinimum = std::min(globalMinimum,y-errorY);
      globalMaximum = std::max(globalMaximum,y+errorY);
      ++validPoints;
    }
  }

  if(validPoints == 0)
    return false;

  if(includeZero)
  {
    globalMinimum = std::min(globalMinimum,0.);
    globalMaximum = std::max(globalMaximum,0.);
  }

  double span = globalMaximum-globalMinimum;
  span = std::max(span,2.*minimumHalfWidth);

  yMinimum = globalMinimum-lowerMarginFraction*span;
  yMaximum = globalMaximum+upperMarginFraction*span;
  return true;
}

// ------------------------------------------------------------
// Save m1 and m2 in the same plot and m2-m1 in a second plot.
//
// The input vector contains data for one side only.
// ------------------------------------------------------------
void DrawSlopeGraphsForSide(
    const std::vector<int>& thresholds,
    const std::vector<double>& m1Values,
    const std::vector<double>& m1Errors,
    const std::vector<double>& m2Values,
    const std::vector<double>& m2Errors,
    const std::string& side,
    const int barID,
    const double Vov,
    const int energyBin)
{
  const int nPoints =
    static_cast<int>(thresholds.size());

  if(nPoints == 0)
  {
    std::cerr
      << "[DrawSlopeGraphsForSide] No valid points for side "
      << side
      << std::endl;

    return;
  }

  if(m1Values.size() != thresholds.size() ||
     m1Errors.size() != thresholds.size() ||
     m2Values.size() != thresholds.size() ||
     m2Errors.size() != thresholds.size())
  {
    std::cerr
      << "[DrawSlopeGraphsForSide] Inconsistent vector sizes"
      << std::endl;

    return;
  }

  TGraphErrors* graphM1 = new TGraphErrors(nPoints);
  TGraphErrors* graphM2 = new TGraphErrors(nPoints);
  TGraphErrors* graphDeltaM = new TGraphErrors(nPoints);
 
  const std::string label = Form("bar%02d_Vov%.02f_energyBin%02d_side%s",barID,Vov,energyBin,side.c_str());
     
  graphM1->SetName(Form("g_m1_vs_ith2_%s",label.c_str()));
  graphM2->SetName(Form("g_m2_vs_ith2_%s",label.c_str()));
  graphDeltaM->SetName(Form("g_m2_minus_m1_vs_ith2_%s",label.c_str()));
   
  for(int point = 0; point < nPoints; ++point)
  {
    const double ith2 = static_cast<double>(thresholds.at(point));
    const double m1 = m1Values.at(point);
    const double em1 = m1Errors.at(point);
    const double m2 = m2Values.at(point);
    const double em2 = m2Errors.at(point);
    const double deltaM = m2-m1;
 
    /*
     * Approximation without covariance between the two fits:
     *
     * sigma(m2-m1) =
     * sqrt[sigma(m2)^2 + sigma(m1)^2]
     */
    const double errorDeltaM = std::sqrt(em1*em1 +em2*em2);

    graphM1->SetPoint(point,ith2,m1);
    graphM1->SetPointError(point,0.,em1);
    graphM2->SetPoint(point,ith2,m2);
    graphM2->SetPointError(point,0.,em2);
    graphDeltaM->SetPoint(point,ith2,deltaM);
    graphDeltaM->SetPointError(point,0.,errorDeltaM);
  }

  StyleSlopeGraph(graphM1,kBlue+1,20);
  StyleSlopeGraph(graphM2,kRed+1,21);
  StyleSlopeGraph(graphDeltaM,kBlack,20);

  const double xMinimum = static_cast<double>(*std::min_element(thresholds.begin(),thresholds.end() ))-1.;
  const double xMaximum = static_cast<double>(*std::max_element(thresholds.begin(),thresholds.end()))+1.;
     
  // ==========================================================
  // m1 and m2 vs ith2
  // ==========================================================

  TCanvas* canvasSlopes = new TCanvas(Form("c_m1_m2_vs_ith2_%s",label.c_str()),"", 900, 700);
    
  canvasSlopes->SetGridx();
  canvasSlopes->SetGridy();
  canvasSlopes->SetLeftMargin(0.13);
  canvasSlopes->SetRightMargin(0.05);
  canvasSlopes->SetBottomMargin(0.12);
  //canvasSlopes->SetTopMargin(0.08);

  TMultiGraph* multiGraph = new TMultiGraph();
  multiGraph->SetName( Form("mg_m1_m2_vs_ith2_%s",label.c_str() ) );
  multiGraph->SetTitle(Form(";ith2 [DAC];Amplitude-walk slope [ps/ADC]" ));
      
  multiGraph->Add(graphM1,"PL");
  multiGraph->Add(graphM2,"PL");

  multiGraph->Draw("A");
  multiGraph->GetXaxis()->SetLimits(xMinimum,xMaximum);

  double slopesYMinimum = 0.;
  double slopesYMaximum = 0.;
  if(GetAutomaticYRange(
       {graphM1,graphM2},
       slopesYMinimum,
       slopesYMaximum,
       0.10,  // lower margin
       0.35,  // upper margin: extra room for the legend
       0.02,  // minimum half-width [ps/ADC]
       false))
  {
    multiGraph->SetMinimum(slopesYMinimum);
    multiGraph->SetMaximum(slopesYMaximum);
  }

  multiGraph->GetXaxis()->SetTitleOffset(1.1);
  multiGraph->GetYaxis()->SetTitleOffset(1.6);

  TLegend* legend = new TLegend(0.64,0.72,0.88,0.88);

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.04);

  legend->AddEntry(graphM1,"Time 1: fixed ith1 value","pl");
  legend->AddEntry(graphM2,"Time 2: scan in ith2","pl");

  legend->Draw();

  canvasSlopes->Modified();
  canvasSlopes->Update();


  //--------------------------------------------------------------
  // Header labels
  //--------------------------------------------------------------

  TLatex latexSlopes;
  latexSlopes.SetNDC();

  latexSlopes.SetTextFont(61);
  latexSlopes.SetTextSize(0.05);
  latexSlopes.DrawLatex(0.13,0.91,"CMS");

  latexSlopes.SetTextFont(52);
  latexSlopes.SetTextSize(0.038);
  latexSlopes.DrawLatex(0.22,0.91,"Private work");

  latexSlopes.SetTextFont(42);
  latexSlopes.SetTextSize(0.038);
  latexSlopes.DrawLatex(0.75,0.91,"BTL Test Beam");

  //--------------------------------------------------------------
  // TAC ID information
  //--------------------------------------------------------------
  latexSlopes.SetTextFont(42);
  latexSlopes.SetTextSize(0.035);
  latexSlopes.DrawLatex(0.18,0.84,Form("DUT module - Bar %02d side %s",barID, side.c_str()));


  canvasSlopes->Modified();
  canvasSlopes->Update();


  canvasSlopes->SaveAs(Form("m1_m2_vs_ith2_bar%02d_Vov%.02f_energyBin%02d_side%s.pdf",barID,Vov,energyBin,side.c_str()));
   
  // ==========================================================
  // m2-m1 vs ith2
  // ==========================================================

  TCanvas* canvasDeltaM = new TCanvas(Form("c_m2_minus_m1_vs_ith2_%s",label.c_str()),"",900,700);
   
  canvasDeltaM->SetGridx();
  canvasDeltaM->SetGridy();
  canvasDeltaM->SetLeftMargin(0.13);
  canvasDeltaM->SetRightMargin(0.05);
  canvasDeltaM->SetBottomMargin(0.12);
  //canvasDeltaM->SetTopMargin(0.08);

  graphDeltaM->SetTitle(Form(";ith2 [DAC];m_{2}-m_{1} [ps/ADC]"));
  graphDeltaM->Draw("APL");
  graphDeltaM->GetXaxis()->SetLimits(xMinimum,xMaximum);

  double deltaYMinimum = 0.;
  double deltaYMaximum = 0.;
  if(GetAutomaticYRange(
       {graphDeltaM},
       deltaYMinimum,
       deltaYMaximum,
       0.12,
       0.22,
       0.02,
       true))
  {
    graphDeltaM->GetYaxis()->SetRangeUser(deltaYMinimum,deltaYMaximum);
  }

  graphDeltaM->GetXaxis()->SetTitleOffset(1.1);
  graphDeltaM->GetYaxis()->SetTitleOffset(1.6);
  canvasDeltaM->Modified();
  canvasDeltaM->Update();

  TLine* zeroLine = new TLine(xMinimum,0., xMaximum,0.);
  zeroLine->SetLineColor(kGray+2);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("SAME");
  canvasDeltaM->Modified();
  canvasDeltaM->Update();

  TLatex latexDelta;
  latexDelta.SetNDC();

  latexDelta.SetTextFont(61);
  latexDelta.SetTextSize(0.05);
  latexDelta.DrawLatex(0.13,0.91,"CMS");

  latexDelta.SetTextFont(52);
  latexDelta.SetTextSize(0.038);
  latexDelta.DrawLatex(0.22,0.91,"Private work");
  
  latexDelta.SetTextFont(42);
  latexDelta.SetTextSize(0.038);
  latexDelta.DrawLatex(0.75,0.91,"BTL Test Beam");
  
  latexDelta.SetTextSize(0.035);
  latexDelta.DrawLatex(0.18,0.84,Form("DUT module - Bar %02d side %s",barID,side.c_str()));

  canvasDeltaM->Modified();
  canvasDeltaM->Update();
  canvasDeltaM->SaveAs(Form("m2_minus_m1_vs_ith2_bar%02d_Vov%.02f_energyBin%02d_side%s.pdf",barID,Vov,energyBin,side.c_str()));

  delete zeroLine;
  delete canvasDeltaM;
  delete legend;
  delete multiGraph;
  delete canvasSlopes;
  delete graphDeltaM;
  // graphM1 and graphM2 are owned by multiGraph after Add().
}


// ------------------------------------------------------------
// Main macro
// ------------------------------------------------------------
void plotAmplitudeWalkSlopesVsIth2(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
      "Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/"
      "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const int selectedBar = 7,
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1)
    //const char* requestedOutputDirectory = "")
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gROOT->SetBatch(kTRUE);

  // ==========================================================
  // Input file
  // ==========================================================

  TFile* inputFile = TFile::Open(inputFileName,"READ");

  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input file:\n"
      << inputFileName
      << std::endl;

    return;
  }
  
  // ==========================================================
  // Names of the four fit families
  // ==========================================================

  const std::string time1PrefixL = "f_p1_deltaT_tL_tAveRefCor_vs_eL_";
  const std::string time1PrefixR = "f_p1_deltaT_tR_tAveRefCor_vs_eR_";
  const std::string time2PrefixL = "f_p1_DeltaTime2_vs_energy_L_";
  const std::string time2PrefixR = "f_p1_DeltaTime2_vs_energy_R_";

  // ==========================================================
  // First collect unique TF1 names.
  //
  // GetListOfKeys contains every cycle:
  //   name;1
  //   name;2
  //   ...
  //
  // By storing only the key name and subsequently calling
  // inputFile->Get(name), ROOT automatically returns the most
  // recent cycle.
  // ==========================================================

  std::set<std::string> uniqueFunctionNames;
  TIter nextKey(inputFile->GetListOfKeys());
  TKey* key = nullptr;

  while((key = dynamic_cast<TKey*>(nextKey())))
  {
    const std::string className = key->GetClassName();
 
    if(className != "TF1")
      continue;

    uniqueFunctionNames.insert(key->GetName());
  } 

  // ==========================================================
  // Organize fits by ith2
  // ==========================================================

  std::map<int,ThresholdSlopeData> dataByThreshold;
  for(const std::string& functionName : uniqueFunctionNames)
  {
    const bool isTime1L = functionName.find(time1PrefixL) == 0;
    const bool isTime1R = functionName.find(time1PrefixR) == 0;
    const bool isTime2L = functionName.find(time2PrefixL) == 0;
    const bool isTime2R = functionName.find(time2PrefixR) == 0;
 
    if(!isTime1L && !isTime1R && !isTime2L && !isTime2R)
    {
      continue;
    }

    int barID = -1;
    int ith2 = -1;
    int energyBin = -1;
    double Vov = -1.;

    if(!ParseFitName(functionName,barID,Vov,ith2,energyBin))
    {
      continue;
    }

    if(barID != selectedBar)
      continue;

    if(energyBin != selectedEnergyBin)
      continue;

    if(std::abs(Vov-selectedVov) > 1.e-4)
      continue;

    /*
     * Calling Get without specifying ";cycle" retrieves the
     * highest/current cycle.
     */
    TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));
    if(fit == nullptr)
    {
      std::cerr
        << "[WARNING] Cannot retrieve "
        << functionName
        << std::endl;

      continue;
    }

    ThresholdSlopeData& thresholdData = dataByThreshold[ith2];
    thresholdData.ith2 = ith2;

    if(isTime1L)
    {
      thresholdData.time1L = GetSlopeResult(fit);
    } 
    else if(isTime1R)
    {
      thresholdData.time1R = GetSlopeResult(fit);
    } 
    else if(isTime2L)
    {
      thresholdData.time2L = GetSlopeResult(fit);
    } 
    else if(isTime2R)
    {
      thresholdData.time2R = GetSlopeResult(fit);
    } 
  }

  if(dataByThreshold.empty())
  {
    std::cerr
      << "[ERROR] No matching fit functions found for bar "
      << selectedBar
      << ", Vov " << selectedVov
      << ", energy bin " << selectedEnergyBin
      << std::endl;

    inputFile->Close();
    delete inputFile;
    return;
  }

  // ==========================================================
  // Build vectors for left and right sides
  // ==========================================================

  std::vector<int> thresholdsL;
  std::vector<double> m1L;
  std::vector<double> em1L;
  std::vector<double> m2L;
  std::vector<double> em2L;

  std::vector<int> thresholdsR;
  std::vector<double> m1R;
  std::vector<double> em1R;
  std::vector<double> m2R;
  std::vector<double> em2R;


  std::cout
    << "\n==============================================\n"
    << "Amplitude-walk slope scan\n"
    << "bar       = " << selectedBar << "\n"
    << "Vov       = " << selectedVov << " V\n"
    << "energyBin = " << selectedEnergyBin << "\n"
    << "==============================================\n";


  for(const auto& mapEntry : dataByThreshold)
  {
    const int ith2 = mapEntry.first;
    const ThresholdSlopeData& data = mapEntry.second;
 
    std::cout
      << "\nith2 = "
      << ith2
      << " DAC"
      << std::endl;

    if(data.time1L.valid && data.time2L.valid)
    {
      thresholdsL.push_back(ith2);

      m1L.push_back(data.time1L.m);
      em1L.push_back(data.time1L.em);

      m2L.push_back(data.time2L.m);
      em2L.push_back(data.time2L.em);

      std::cout
        << "  L:"
        << " m1 = " << data.time1L.m
        << " +/- " << data.time1L.em
        << ", m2 = " << data.time2L.m
        << " +/- " << data.time2L.em
        << ", m2-m1 = "
        << data.time2L.m-data.time1L.m
        << std::endl;
    }
    else
    {
      std::cout << "  L: incomplete Time1/Time2 fit pair" << std::endl;
    }

    if(data.time1R.valid && data.time2R.valid)
    {
      thresholdsR.push_back(ith2);

      m1R.push_back(data.time1R.m);
      em1R.push_back(data.time1R.em);

      m2R.push_back(data.time2R.m);
      em2R.push_back(data.time2R.em);

      std::cout
        << "  R:"
        << " m1 = " << data.time1R.m
        << " +/- " << data.time1R.em
        << ", m2 = " << data.time2R.m
        << " +/- " << data.time2R.em
        << ", m2-m1 = "
        << data.time2R.m-data.time1R.m
        << std::endl;
    }
    else
    {
      std::cout
        << "  R: incomplete Time1/Time2 fit pair"
        << std::endl;
    }
  }


  // ==========================================================
  // Draw and save
  // ==========================================================

  DrawSlopeGraphsForSide(
    thresholdsL,
    m1L,
    em1L,
    m2L,
    em2L,
    "L",
    selectedBar,
    selectedVov,
    selectedEnergyBin);
    //outputDirectory,
    //outputRootFile
  //);

  DrawSlopeGraphsForSide(
    thresholdsR,
    m1R,
    em1R,
    m2R,
    em2R,
    "R",
    selectedBar,
    selectedVov,
    selectedEnergyBin);
    //outputDirectory,
   // outputRootFile
 // );


  inputFile->Close();
  delete inputFile;
}
