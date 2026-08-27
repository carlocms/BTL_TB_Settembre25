#include <TFile.h>
#include <TKey.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>

#include <limits>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <regex>
#include <set>
#include <string>
#include <vector>
#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"


struct GaussianResult
{
  double mean  = 0.;
  double sigma = 0.;
  double meanError = 0.;
  double sigmaError = 0.;
  bool valid   = false;
};


struct TBTThresholdData
{
  int ith2 = -1;

  GaussianResult left;
  GaussianResult right;
};


// ------------------------------------------------------------
// Extract mean and sigma from a Gaussian TF1.
//
// For gaus:
//   parameter 0 -> normalization
//   parameter 1 -> mean
//   parameter 2 -> sigma
// ------------------------------------------------------------
GaussianResult GetGaussianResult(TF1* fit)
{
  GaussianResult result;

  if(fit == nullptr)
    return result;

  if(fit->GetNpar() < 3)
  {
    std::cerr
      << "[GetGaussianResult] Function "
      << fit->GetName()
      << " has fewer than 3 parameters"
      << std::endl;

    return result;
  }

  result.mean = fit->GetParameter(1);
  result.sigma = std::abs(fit->GetParameter(2));
  result.meanError = fit->GetParError(1);
  result.sigmaError = fit->GetParError(2);
  result.valid = std::isfinite(result.mean) && std::isfinite(result.meanError) && std::isfinite(result.sigma) && std::isfinite(result.sigmaError);
  return result;
}


// ------------------------------------------------------------
// Parse names such as:
//
// f_h1_tbt_R_bar07_Vov3.00_th32_energyBin01_gaus
//
// Extract:
//   barID
//   Vov
//   ith2
//   energyBin
// ------------------------------------------------------------
bool ParseTBTGaussianFitName(const std::string& functionName,int& barID,double& Vov,int& ith2,int& energyBin)
{
  static const std::regex nameRegex(R"(.*_bar([0-9]+)_Vov([0-9]+\.[0-9]+)_th([0-9]+)_energyBin([0-9]+)_gaus$)");
  std::smatch match;

  if(!std::regex_match(functionName,match,nameRegex))
  {
    return false;
  }

  if(match.size() != 5)
    return false;

  try
  {
    barID = std::stoi(match[1].str());
    Vov = std::stod(match[2].str());
    ith2 =std::stoi(match[3].str());
    energyBin = std::stoi(match[4].str());
  }
  catch(const std::exception& exception)
  {
    std::cerr
      << "[ParseTBTGaussianFitName] Cannot parse "
      << functionName
      << "\nReason: "
      << exception.what()
      << std::endl;

    return false;
  }

  return true;
}


// ------------------------------------------------------------
// Style helper
// ------------------------------------------------------------
void StyleTBTGraph(TGraphErrors* graph,const int color,const int markerStyle)
{
  if(graph == nullptr)
    return;

  graph->SetMarkerColor(color);
  graph->SetLineColor(color);
  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);
  graph->SetLineWidth(2);
}


// ----------------------------------------
// Automatic range fit overlay single side
// ----------------------------------------

bool SetAutomaticYRangeForOverlay(
    TGraphErrors* firstGraph,
    const TGraphErrors* secondGraph,
    const double marginFraction = 0.15,
    const double minimumHalfWidth = 0.05)
{
  if(firstGraph == nullptr)
    return false;

  double globalMinimum =
    std::numeric_limits<double>::max();

  double globalMaximum =
    -std::numeric_limits<double>::max();

  int validPoints = 0;


  auto updateRange =
    [&](const TGraphErrors* graph)
    {
      if(graph == nullptr)
        return;

      for(int point = 0;
          point < graph->GetN();
          ++point)
      {
        double x = 0.;
        double y = 0.;

        graph->GetPoint(point,x,y);

        const double errorY =
          graph->GetErrorY(point);

        if(!std::isfinite(y) ||
           !std::isfinite(errorY))
        {
          continue;
        }

        globalMinimum =
          std::min(
            globalMinimum,
            y-errorY
          );

        globalMaximum =
          std::max(
            globalMaximum,
            y+errorY
          );

        ++validPoints;
      }
    };


  updateRange(firstGraph);
  updateRange(secondGraph);


  if(validPoints == 0)
    return false;


  const double center =
    0.5*(globalMaximum+globalMinimum);

  double halfWidth =
    0.5*(globalMaximum-globalMinimum);


  /*
   * Avoid an excessively narrow range when the points
   * are almost constant.
   */
  halfWidth =
    std::max(
      halfWidth,
      minimumHalfWidth
    );


  /*
   * Add an external margin.
   */
  halfWidth *=
    1.+marginFraction;


  const double yMinimum =
    center-halfWidth;

  const double yMaximum =
    center+halfWidth;


  firstGraph->GetYaxis()->SetRangeUser(
    yMinimum,
    yMaximum
  );

  return true;
}





struct GraphSummary
{
  double mean = 0.;
  double rms = 0.;
  double yMin = 0.;
  double yMax = 0.;
  bool valid = false;
};


// ------------------------------------------------------------
// Compute unweighted mean and RMS of the y values of a graph
// ------------------------------------------------------------
GraphSummary GetGraphSummary(
    const TGraphErrors* graph)
{
  GraphSummary result;

  if(graph == nullptr || graph->GetN() <= 0)
    return result;

  const int nPoints = graph->GetN();

  double sum = 0.;
  double sumSquares = 0.;

  for(int point = 0; point < nPoints; ++point)
  {
    double x = 0.;
    double y = 0.;

    graph->GetPoint(point,x,y);

    if(!std::isfinite(y))
      continue;

    sum += y;
    sumSquares += y*y;
  }

  result.mean = sum/static_cast<double>(nPoints);

  const double variance =
    sumSquares/static_cast<double>(nPoints)
    - result.mean*result.mean;

  result.rms =
    std::sqrt(
      std::max(0.,variance)
    );

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.rms);

  return result;
}


// ------------------------------------------------------------
// Automatically set the y-axis range.
//
// The range includes:
//   - all central values;
//   - their vertical error bars;
//   - an additional fractional margin.
//
// A minimum half-width can be imposed to avoid an excessively
// narrow axis when the points are almost constant.
// ------------------------------------------------------------
GraphSummary SetAutomaticYRange(
    TGraphErrors* graph,
    const double marginFraction = 0.20,
    const double minimumHalfWidth = 0.02)
{
  GraphSummary result =
    GetGraphSummary(graph);

  if(graph == nullptr ||
     graph->GetN() <= 0 ||
     !result.valid)
  {
    return result;
  }

  double minimumValue =
    std::numeric_limits<double>::max();

  double maximumValue =
    -std::numeric_limits<double>::max();

  for(int point = 0;
      point < graph->GetN();
      ++point)
  {
    double x = 0.;
    double y = 0.;

    graph->GetPoint(point,x,y);

    const double errorY =
      graph->GetErrorY(point);

    minimumValue =
      std::min(
        minimumValue,
        y-errorY
      );

    maximumValue =
      std::max(
        maximumValue,
        y+errorY
      );
  }

  /*
   * Also guarantee a range of at least:
   *
   * mean +/- 2 RMS
   *
   * This is useful when error bars are very small.
   */
  minimumValue =
    std::min(
      minimumValue,
      result.mean-2.*result.rms
    );

  maximumValue =
    std::max(
      maximumValue,
      result.mean+2.*result.rms
    );

  double halfWidth =
    0.5*(maximumValue-minimumValue);

  halfWidth =
    std::max(
      halfWidth,
      minimumHalfWidth
    );

  const double center =
    0.5*(maximumValue+minimumValue);

  halfWidth *=
    1.+marginFraction;

  result.yMin =
    center-halfWidth;

  result.yMax =
    center+halfWidth;

  graph->GetYaxis()->SetRangeUser(
    result.yMin,
    result.yMax
  );

  return result;
}



// ------------------------------------------------------------
// Main macro
// ------------------------------------------------------------
void plotTBTMeanVsIth2(const char* inputFileName ="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const int selectedBar = 7,
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1)
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  setTDRStyle();
  gROOT->ForceStyle();
  gROOT->SetBatch(kTRUE);

  // ==========================================================
  // Open input file
  // ==========================================================

  TFile* inputFile =TFile::Open(inputFileName,"READ");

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
  // Function prefixes
  // ==========================================================

  const std::string prefixLeft = "f_h1_tbt_L_";
  const std::string prefixRight = "f_h1_tbt_R_";

  // ==========================================================
  // Collect unique TF1 names.
  //
  // The file contains several ROOT cycles for the same object.
  // By storing only unique names and calling Get(name), ROOT
  // retrieves the latest cycle automatically.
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
  // Organize Gaussian results by ith2
  // ==========================================================

  std::map<int,TBTThresholdData> dataByThreshold;

  for(const std::string& functionName :
      uniqueFunctionNames)
  {
    const bool isLeft =functionName.find(prefixLeft) == 0;
    const bool isRight =functionName.find(prefixRight) == 0;

    if(!isLeft && !isRight)
      continue;

    int barID = -1;
    int ith2 = -1;
    int energyBin = -1;
    double Vov = -1.;

    if(!ParseTBTGaussianFitName(functionName,barID,Vov,ith2,energyBin))
    {
      continue;
    }

    if(barID != selectedBar)
      continue;

    if(energyBin != selectedEnergyBin)
      continue;

    if(std::abs(Vov-selectedVov) > 1.e-4)
      continue;

    TF1* fit =dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));

    if(fit == nullptr)
    {
      std::cerr
        << "[WARNING] Cannot retrieve "
        << functionName
        << std::endl;

      continue;
    }

    TBTThresholdData& thresholdData =dataByThreshold[ith2];
    thresholdData.ith2 = ith2;

    if(isLeft)
    {
      thresholdData.left =GetGaussianResult(fit);
    }
    else if(isRight)
    {
      thresholdData.right =GetGaussianResult(fit);
    }
  }


  // ==========================================================
  // Build vectors
  // ==========================================================

  std::vector<int> thresholdsLeft;
  std::vector<double> meansLeft;
  std::vector<double> sigmasLeft;

  std::vector<int> thresholdsRight;
  std::vector<double> meansRight;
  std::vector<double> sigmasRight;
 
  std::vector<double> meanErrorsLeft;
  std::vector<double> meanErrorsRight;  

  std::cout
    << "\n==============================================\n"
    << "TBT Gaussian mean scan\n"
    << "bar       = " << selectedBar << "\n"
    << "Vov       = " << selectedVov << " V\n"
    << "energyBin = " << selectedEnergyBin << "\n"
    << "==============================================\n";


  for(const auto& mapEntry : dataByThreshold)
  {
    const int ith2 =mapEntry.first;
    const TBTThresholdData& data = mapEntry.second;

    std::cout << "\nith2 = " << ith2 << " DAC" << std::endl;

    if(data.left.valid)
    {
      thresholdsLeft.push_back(ith2);
      meansLeft.push_back(data.left.mean);
      sigmasLeft.push_back(data.left.sigma);
      meanErrorsLeft.push_back(data.left.meanError);
      std::cout << "  L: mean = " << data.left.mean << ", sigma = " << data.left.sigma << std::endl;
    }
    else
    {
      std::cout << "  L: missing or invalid Gaussian fit" << std::endl;
    }

    if(data.right.valid)
    {
      thresholdsRight.push_back(ith2);
      meansRight.push_back(data.right.mean);
      sigmasRight.push_back(data.right.sigma);
      meanErrorsRight.push_back(data.right.meanError);
      std::cout << "  R: mean = " << data.right.mean << ", sigma = " << data.right.sigma << std::endl;
    }
    else
    {
      std::cout << "  R: missing or invalid Gaussian fit" << std::endl;
    }
  }


  if(thresholdsLeft.empty() && thresholdsRight.empty())
  { 
    std::cerr << "[ERROR] No valid Gaussian fits found" << std::endl;
    inputFile->Close();
    return;
  }


  // ==========================================================
  // Create graphs
  // ==========================================================

  TGraphErrors* graphLeft = new TGraphErrors( static_cast<int>(thresholdsLeft.size() ));
  TGraphErrors* graphRight = new TGraphErrors( static_cast<int>( thresholdsRight.size() ) );
  graphLeft->SetName(Form( "g_tbtMean_vs_ith2_bar%02d_Vov%.02f_energyBin%02d_L", selectedBar, selectedVov, selectedEnergyBin ));
  graphRight->SetName( Form("g_tbtMean_vs_ith2_bar%02d_Vov%.02f_energyBin%02d_R",selectedBar,selectedVov,selectedEnergyBin ));

  //TGraphErrors* graphDifferenceLR = new TGraphErrors( static_cast<int>(thresholdsLeft.size() ));
  TGraphErrors* graphDifferenceLR = new TGraphErrors();
  graphDifferenceLR->SetName(Form( "g_tbtDifferenceLR_vs_ith2_bar%02d_Vov%.02f_energyBin%02d", selectedBar, selectedVov, selectedEnergyBin ));

  for(std::size_t point = 0;point < thresholdsLeft.size(); ++point)
  {
    graphLeft->SetPoint( static_cast<int>(point), thresholdsLeft.at(point), meansLeft.at(point));
    graphLeft->SetPointError( static_cast<int>(point), 0., sigmasLeft.at(point) );
  }


  for(std::size_t point = 0; point < thresholdsRight.size(); ++point)
  {
    graphRight->SetPoint( static_cast<int>(point),thresholdsRight.at(point),meansRight.at(point) );
    graphRight->SetPointError(static_cast<int>(point),0.,sigmasRight.at(point));
  }

int differencePoint = 0;
for(std::size_t point = 0;point < thresholdsLeft.size();++point)
{
  if(point >= thresholdsRight.size())
    break;

  if(thresholdsLeft.at(point) !=thresholdsRight.at(point))
  {
    std::cerr
      << "[WARNING] Different ith2 values at index "
      << point
      << ": L = "
      << thresholdsLeft.at(point)
      << ", R = "
      << thresholdsRight.at(point)
      << std::endl;

    continue;
  }

  const double difference = meansLeft.at(point) - meansRight.at(point);
  const double differenceError =std::sqrt(meanErrorsLeft.at(point) *meanErrorsLeft.at(point)+meanErrorsRight.at(point) *meanErrorsRight.at(point));
  graphDifferenceLR->SetPoint(differencePoint,thresholdsLeft.at(point),difference);
  graphDifferenceLR->SetPointError(differencePoint,0.,differenceError);
  ++differencePoint;
}

  // Requested styling:
  //   L -> red
  //   R -> blue
  StyleTBTGraph(graphLeft, kRed+1,20);
  StyleTBTGraph(graphRight,kBlue+1,21);
  StyleTBTGraph(graphDifferenceLR,kGreen+3,21);

  // ==========================================================
  // Determine x range
  // ==========================================================
  //std::vector<int> allThresholds = thresholdsLeft;
  //allThresholds.insert(allThresholds.end(),thresholdsRight.begin(),thresholdsRight.end());
  //const double xMinimum = static_cast<double>(*std::min_element(allThresholds.begin(),allThresholds.end() ))-1.;
  //const double xMaximum = static_cast<double>(*std::max_element( allThresholds.begin(),allThresholds.end() ))+1.;

  std::vector<int> allThresholds =thresholdsLeft;
  allThresholds.insert(allThresholds.end(),thresholdsRight.begin(),thresholdsRight.end());
  const double xMinimum = static_cast<double>(*std::min_element(allThresholds.begin(),allThresholds.end())) - 1.;
  const double xMaximum = static_cast<double>(*std::max_element(allThresholds.begin(),allThresholds.end())) + 1.;
  // ==========================================================
  // Draw
  // ==========================================================
  TCanvas* canvas =new TCanvas(Form("c_tbtMean_vs_ith2_bar%02d_Vov%.02f_energyBin%02d", selectedBar, selectedVov, selectedEnergyBin), "", 900, 700);
  canvas->SetGridx();
  canvas->SetGridy();

  bool firstGraphDrawn = false;

  if(graphLeft->GetN() > 0)
  {
    graphLeft->SetTitle(Form("Bar %d, V_{ov} = %.2f V, energy bin %d;ith2 [DAC];TBT Gaussian mean [ns]",selectedBar,selectedVov,selectedEnergyBin));
    graphLeft->Draw("APL");
    graphLeft->GetYaxis()->SetRangeUser(0.2, 0.7);
    graphLeft->GetXaxis()->SetLimits( xMinimum, xMaximum);
    graphLeft->GetXaxis()->SetTitleOffset(1.);
    graphLeft->GetYaxis()->SetTitleOffset(1.2);
    SetAutomaticYRangeForOverlay(graphLeft,graphRight,0.15,0.05);
    firstGraphDrawn = true;
  }


  if(graphRight->GetN() > 0)
  {
    if(firstGraphDrawn)
    {
      graphRight->Draw("PL SAME");
    }
    else
    {
      graphRight->SetTitle(Form("Bar %d, V_{ov} = %.2f V, energy bin %d;""ith2 [DAC];""TBT Gaussian mean [ns]",selectedBar,selectedVov, selectedEnergyBin));
      graphRight->Draw("APL");
      graphRight->GetXaxis()->SetLimits(xMinimum, xMaximum);
      graphRight->GetXaxis()->SetTitleOffset(1.);
      graphRight->GetYaxis()->SetTitleOffset(1.2);
      SetAutomaticYRangeForOverlay(graphRight,graphLeft,0.15,0.05);
    }
  }


  // ==========================================================
  // Legend
  // ==========================================================

  TLegend* legend =new TLegend(0.18,0.76,0.35,0.86);

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.04);

  if(graphLeft->GetN() > 0)
  {
    legend->AddEntry(graphLeft,"Channels Side L","pl");
  }

  if(graphRight->GetN() > 0)
  {
    legend->AddEntry(graphRight,"Channels Side R","pl");
  }

  legend->Draw();


  //--------------------------------------------------------------
  // Header labels
  //--------------------------------------------------------------
  
  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.05);
  latex.DrawLatex(0.16,0.95,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.25,0.95,"Private work");

  latex.SetTextFont(42);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.60,0.95,"BTL Test Beam");

  //--------------------------------------------------------------
  // TAC ID information
  //--------------------------------------------------------------
  latex.SetTextFont(42);
  latex.SetTextSize(0.035);
  latex.DrawLatex(0.18,0.88,Form("DUT module - Bar %02d",selectedBar));


  canvas->Modified();
  canvas->Update();



  // ==========================================================
  // Plot Mean difference L -R  
  // ==========================================================

  TCanvas* canvasDiff =new TCanvas(Form("c_tbtDifferenceLR_vs_ith2_bar%02d_Vov%.02f_energyBin%02d", selectedBar, selectedVov, selectedEnergyBin), "", 900, 700);
  canvasDiff->SetGridx();
  canvasDiff->SetGridy();

  GraphSummary differenceSummary;

  if(graphDifferenceLR->GetN() > 0)
  {
    graphDifferenceLR->SetTitle(Form("Bar %d, V_{ov} = %.2f V, energy bin %d;ith2 [DAC];<TBT_{L}> - <TBT_{R}> [ns]",selectedBar,selectedVov,selectedEnergyBin));
    graphDifferenceLR->Draw("APL");
    graphDifferenceLR->GetYaxis()->SetRangeUser(0., 0.4);
    graphDifferenceLR->GetXaxis()->SetLimits( xMinimum, xMaximum);
    graphDifferenceLR->GetXaxis()->SetTitleOffset(1.1);
    graphDifferenceLR->GetYaxis()->SetTitleOffset(1.35);
    differenceSummary = SetAutomaticYRange(graphDifferenceLR,0.20,0.02);
  }


  TLegend* legend_diff =new TLegend(0.3,0.70,0.4,0.86);

  legend_diff->SetBorderSize(0);
  legend_diff->SetFillStyle(0);
  legend_diff->SetTextFont(42);
  legend_diff->SetTextSize(0.04);

  if(graphDifferenceLR->GetN() > 0)
  {
    legend_diff->AddEntry(graphDifferenceLR,"tbt Mean difference: Side L - Side R","pl");
    if(differenceSummary.valid)
  {
    legend_diff->AddEntry(static_cast<TObject*>(nullptr),Form("Mean = %.4f ns",differenceSummary.mean),"");
    legend_diff->AddEntry(static_cast<TObject*>(nullptr),Form("RMS = %.4f ns",differenceSummary.rms),"");
  }
  }

  legend_diff->Draw();

  //--------------------------------------------------------------
  // Header labels
  //--------------------------------------------------------------

  TLatex latex_diff;
  latex_diff.SetNDC();

  latex_diff.SetTextFont(61);
  latex_diff.SetTextSize(0.05);
  latex_diff.DrawLatex(0.16,0.95,"CMS");

  latex_diff.SetTextFont(52);
  latex_diff.SetTextSize(0.038);
  latex_diff.DrawLatex(0.25,0.95,"Private work");

  latex_diff.SetTextFont(42);
  latex_diff.SetTextSize(0.038);
  latex_diff.DrawLatex(0.60,0.95,"BTL Test Beam");

  //--------------------------------------------------------------
  // TAC ID information
  //--------------------------------------------------------------
  latex_diff.SetTextFont(42);
  latex_diff.SetTextSize(0.035);
  latex_diff.DrawLatex(0.18,0.88,Form("DUT module - Bar %02d",selectedBar));


  canvasDiff->Modified();
  canvasDiff->Update();


  // ==========================================================
  // Save only PDF in the current working directory
  // ==========================================================

  const std::string outputFileName = Form("tbt_gaussianMean_vs_ith2_bar%02d_Vov%.02f_energyBin%02d.pdf",selectedBar,selectedVov,selectedEnergyBin);
  canvas->SaveAs(outputFileName.c_str());

  const std::string outputFileNameDiff = Form("tbt_meanDifference_LR_vs_ith2_bar%02d_Vov%.02f_energyBin%02d.pdf",selectedBar,selectedVov,selectedEnergyBin);
  canvasDiff->SaveAs(outputFileNameDiff.c_str());

  delete canvas;
  delete canvasDiff;

  inputFile->Close();

  std::cout
    << "\n==============================================\n"
    << "PDF saved in:\n"
    << gSystem->WorkingDirectory()
    << "/"
    << outputFileName
    << "\n==============================================\n"
    << std::endl;
}
