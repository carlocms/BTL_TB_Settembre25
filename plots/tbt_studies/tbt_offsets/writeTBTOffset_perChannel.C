#include <TFile.h>
#include <TF1.h>
#include <TKey.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <string>
#include <utility>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TStyle.h>

// ==========================================================
// Gaussian result
// ==========================================================

struct GaussianResult
{
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  bool valid = false;
};


// ==========================================================
// Linear slope result
// ==========================================================

struct SlopeResult
{
  double slope = 0.;
  double slopeError = 0.;
  bool valid = false;
};


// ==========================================================
// Complete selected result for one channel
// ==========================================================

struct ChannelOffsetResult
{
  int selectedIth2 = -1;

  SlopeResult slope;
  GaussianResult gaussian;

  bool valid = false;
};

using ChannelKey = std::pair<int,std::string>;
using ThresholdMap = std::map<ChannelKey,std::set<int>>;
 
// ==========================================================
// Extract Gaussian parameters
// ==========================================================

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
  result.meanError = std::abs(fit->GetParError(1) );
  result.sigma = std::abs(fit->GetParameter(2));
  result.sigmaError = std::abs(fit->GetParError(2) );
   
  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError);

  return result;
}


// ==========================================================
// Retrieve Gaussian fit for one channel and ith2
// ==========================================================

GaussianResult GetTBTGaussianResult(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  GaussianResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
  { 
    return result;
  }

  const std::string functionName = Form("f_h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",side.c_str(),barID,Vov,ith2,energyBin);
      
  /*
   * No ROOT cycle is specified:
   * the latest/current cycle is retrieved.
   */
  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str() ));
   
  if(fit == nullptr)
  {
    std::cerr
      << "[WARNING] Gaussian fit not found: "
      << functionName
      << std::endl;

    return result;
  }

  result = GetGaussianResult(fit);
 
  if(!result.valid)
  {
    std::cerr
      << "[WARNING] Invalid Gaussian result: "
      << functionName
      << std::endl;
  }

  return result;
}


// ==========================================================
// Retrieve p1 from TBT-vs-energy linear fit
// ==========================================================

SlopeResult GetTBTSlopeResult(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  SlopeResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    return result;
  }

  const std::string functionName = Form("f_p1_tbt_vs_energy_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d",side.c_str(),barID,Vov,ith2, energyBin);

  TF1* fit =dynamic_cast<TF1*>( inputFile->Get(functionName.c_str() ));
   
  if(fit == nullptr)
    return result;

  if(fit->GetNpar() < 2)
  {
    std::cerr
      << "[WARNING] Fit has fewer than two parameters: "
      << functionName
      << std::endl;

    return result;
  }

  result.slope = fit->GetParameter(1);
  result.slopeError = std::abs(fit->GetParError(1));
  result.valid = std::isfinite(result.slope) && std::isfinite(result.slopeError);
  
  return result;
}


// ==========================================================
// Discover available ith2 values from ROOT keys
//
// Expected names:
//
// f_p1_tbt_vs_energy_L_bar07_Vov3.00_th12_energyBin01
//
// Backup ROOT cycles do not cause duplicates because
// std::set<int> is used.
// ==========================================================

ThresholdMap DiscoverAvailableThresholds(
    TFile* inputFile,
    const double selectedVov,
    const int selectedEnergyBin,
    const int firstBar,
    const int lastBar)
{
  ThresholdMap thresholdsByChannel;

  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    return thresholdsByChannel;
  }

  /*
   * Capture groups:
   *
   * 1 -> side
   * 2 -> bar ID
   * 3 -> Vov
   * 4 -> ith2
   * 5 -> energy bin
   */
  const std::regex fitNamePattern(R"(^f_p1_tbt_vs_energy_([LR])_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)");
 
  TIter nextKey(inputFile->GetListOfKeys());
 
  while(TKey* key = dynamic_cast<TKey*>(nextKey()))
  {
    const std::string objectName =
      key->GetName();

    std::smatch match;

    if(!std::regex_match(objectName,match,fitNamePattern))
    {
      continue;
    }

    const std::string side = match.str(1);
    const int barID =std::stoi( match.str(2));
    const double Vov = std::stod(match.str(3));
    const int ith2 =std::stoi(match.str(4));
    const int energyBin =std::stoi(match.str(5));

    if(barID < firstBar || barID > lastBar)
    {
      continue;
    }

    if(std::abs(
         Vov-selectedVov) > 1.e-6)
    {
      continue;
    }

    if(energyBin != selectedEnergyBin)
      continue;

    thresholdsByChannel[std::make_pair(barID,side)].insert(ith2);
  }

  return thresholdsByChannel;
}


// ==========================================================
// Select the ith2 value with minimum |slope|
//
// Only ith2 values having both:
//
//   - valid TBT-vs-energy slope fit;
//   - valid Gaussian TBT fit;
//
// are considered.
//
// In the unlikely case of identical |slope|, the fit with
// the smaller slope uncertainty is selected.
// ==========================================================

ChannelOffsetResult SelectBestChannelOffset(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int energyBin,
    const std::set<int>& availableThresholds)
{
  ChannelOffsetResult bestResult;

  double bestAbsoluteSlope = std::numeric_limits<double>::max();
  double bestSlopeError =std::numeric_limits<double>::max();
  constexpr double comparisonTolerance = 1.e-12;

  for(const int ith2 : availableThresholds)
  {
    const SlopeResult slopeResult = GetTBTSlopeResult(inputFile,barID,side,Vov,ith2,energyBin);
    if(!slopeResult.valid)
      continue;

    /*
     * Check that the corresponding Gaussian exists before
     * selecting this threshold.
     */
    const GaussianResult gaussianResult =GetTBTGaussianResult(inputFile,barID,side,Vov,ith2,energyBin);

    if(!gaussianResult.valid)
      continue;

    const double absoluteSlope = std::abs(slopeResult.slope);
    const bool clearlyBetter = absoluteSlope < bestAbsoluteSlope-comparisonTolerance;
    const bool equalWithinTolerance = std::abs(absoluteSlope-bestAbsoluteSlope) <= comparisonTolerance;
    const bool betterTieBreaker = equalWithinTolerance && slopeResult.slopeError < bestSlopeError;

    if(clearlyBetter || betterTieBreaker)
    { 
      bestAbsoluteSlope = absoluteSlope;
      bestSlopeError = slopeResult.slopeError;
      bestResult.selectedIth2 = ith2;
      bestResult.slope = slopeResult;
      bestResult.gaussian = gaussianResult;
      bestResult.valid = true;
    }
  }

  return bestResult;
}




// ==========================================================
// Style a graph for one detector side
// ==========================================================

void StyleChannelGraph(
    TGraph* graph,
    const int color,
    const int markerStyle)
{
  if(graph == nullptr)
    return;

  graph->SetMarkerColor(color);
  graph->SetLineColor(color);

  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);

  graph->SetLineWidth(2);
}

// ==========================================================
// Automatic common Y range for two TGraphErrors
// ==========================================================

bool SetAutomaticOffsetYRange(
    TGraphErrors* axisGraph,
    const TGraphErrors* secondGraph,
    const double lowerMarginFraction = 0.12,
    const double upperMarginFraction = 0.25,
    const double minimumHalfWidth = 0.02)
{
  if(axisGraph == nullptr)
    return false;

  double globalMinimum = std::numeric_limits<double>::max();
 
  double globalMaximum =-std::numeric_limits<double>::max();
 
  int validPoints = 0;

  const auto updateRange = [&](const TGraphErrors* graph)
    {
      if(graph == nullptr)
        return;

      for(int point = 0;point < graph->GetN(); ++point)
      {
        double x = 0.;
        double y = 0.;

        graph->GetPoint(point,x,y);
        const double errorY =std::abs(graph->GetErrorY(point));
        if(!std::isfinite(y) || !std::isfinite(errorY))
        { 
          continue;
        }

        globalMinimum = std::min(globalMinimum,y-errorY);
        globalMaximum =std::max(globalMaximum,y+errorY);
        ++validPoints;
      }
    };

  updateRange(axisGraph);
  updateRange(secondGraph);

  if(validPoints == 0)
    return false;

  double span =globalMaximum-globalMinimum;
  span = std::max(span,2.*minimumHalfWidth); 
  axisGraph->GetYaxis()->SetRangeUser(globalMinimum-lowerMarginFraction*span,globalMaximum+upperMarginFraction*span);

  return true;
}

// ==========================================================
// Main macro
// ==========================================================

void writeTBTOffsets_channelByChannel()
{
  gROOT->SetBatch(kTRUE);

  // ========================================================
  // Hardcoded configuration
  // ========================================================

  const std::string inputFileName = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";
     
  const std::string outputDirectory ="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/tbt_studies/tbt_offsets";
  
  const double selectedVov = 3.00;
  const int selectedEnergyBin =1;
  const int firstBar =0;
  const int lastBar =15;

  // ========================================================
  // Open input ROOT file
  // ========================================================

  TFile* inputFile = TFile::Open(inputFileName.c_str(),"READ");

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;

    if(inputFile != nullptr)
      delete inputFile;

    return;
  }

  // ========================================================
  // Create output directory
  // ========================================================

  if(gSystem->AccessPathName(outputDirectory.c_str()))
  {
    const int returnCode =gSystem->mkdir(outputDirectory.c_str(),true);

    if(returnCode != 0)
    {
      std::cerr
        << "[ERROR] Cannot create output directory:\n"
        << outputDirectory
        << std::endl;

      inputFile->Close();
      delete inputFile;

      return;
    }
  }

  // ========================================================
  // Discover available thresholds
  // ========================================================

  const ThresholdMap thresholdsByChannel = DiscoverAvailableThresholds(inputFile,selectedVov,selectedEnergyBin,firstBar,lastBar);

  if(thresholdsByChannel.empty())
  {
    std::cerr
      << "[ERROR] No TBT-vs-energy linear-fit functions found "
      << "for Vov = "
      << selectedVov
      << " V and energy bin "
      << selectedEnergyBin
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }

  std::cout
    << "\n[INFO] ith2 values discovered from ROOT keys:"
    << std::endl;

  for(int barID = firstBar;barID <= lastBar;++barID)
  {
    for(const std::string side :{"L","R"})
    {
      const ChannelKey channelKey =std::make_pair(barID,side);
      const auto iterator =thresholdsByChannel.find(channelKey);

      std::cout
        << "  Bar "
        << std::setw(2)
        << barID
        << ", side "
        << side
        << ": ";

      if(iterator == thresholdsByChannel.end())
      { 
        std::cout<< "none"<< std::endl;
        continue;
      }

      bool firstValue = true;

      for(const int ith2 : iterator->second)
      {
        if(!firstValue) std::cout << ", ";

        std::cout << ith2;

        firstValue = false;
      }

      std::cout << std::endl;
    }
  }

  // ========================================================
  // Output file
  //
  // The first nine columns retain the previous format:
  //
  // barID side ith2 Vov energyBin
  // mean meanError sigma sigmaError
  //
  // Therefore the existing ReadTBTOffsets helper can still
  // read this file and ignore the additional columns.
  // ========================================================

  const std::string outputFileName = Form("%s/tbt_offsets_channelByChannel_Vov%.2f_energyBin%02d.txt",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
  std::ofstream outputFile(outputFileName);

  if(!outputFile.is_open())
  {
    std::cerr
      << "[ERROR] Cannot create output file:\n"
      << outputFileName
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }

  outputFile
    << "# TBT channel-centering offsets from Gaussian fits\n"
    << "# ith2 is selected independently for every DUT channel\n"
    << "# selection criterion: minimum absolute TBT-vs-energy slope\n"
    << "# selected Vov = "
    << selectedVov
    << " V\n"
    << "# selected energy bin = "
    << selectedEnergyBin
    << "\n"
    << "# Units:\n"
    << "#   mean, meanError, sigma, sigmaError: ns\n"
    << "#   slope, slopeError: ns/ADC\n"
    << "# The first nine columns are compatible with the "
       "existing step2 offset reader\n"
    << "# barID side selectedIth2 Vov energyBin "
       "mean meanError sigma sigmaError "
       "slope slopeError absSlope significance\n";

  outputFile << std::fixed << std::setprecision(9);
  int writtenChannels = 0;
  int missingChannels = 0;

// ========================================================
// Control graphs
// ========================================================

// Selected ith2 vs bar index
TGraph* graphSelectedIth2Left = new TGraph();
TGraph* graphSelectedIth2Right =new TGraph();
 
// TBT offset vs bar index
TGraphErrors* graphOffsetLeft = new TGraphErrors(); 
TGraphErrors* graphOffsetRight = new TGraphErrors();

graphSelectedIth2Left->SetName("g_selectedIth2_L_vs_barIndex");
graphSelectedIth2Right->SetName("g_selectedIth2_R_vs_barIndex");
graphOffsetLeft->SetName("g_tbtOffset_L_vs_barIndex");
graphOffsetRight->SetName("g_tbtOffset_R_vs_barIndex");
   
StyleChannelGraph(graphSelectedIth2Left,kRed+1,20);
StyleChannelGraph(graphSelectedIth2Right,kBlue+1,21);
StyleChannelGraph(graphOffsetLeft,kRed+1,20);
StyleChannelGraph(graphOffsetRight,kBlue+1,21);
 

  // ========================================================
  // Loop over all 32 DUT channels
  // ========================================================

  for(int barID = firstBar;barID <= lastBar;++barID)
  {
    for(const std::string side : {"L","R"})
    {
      const ChannelKey channelKey =std::make_pair(barID,side);
      const auto thresholdIterator =thresholdsByChannel.find(channelKey);

      if(thresholdIterator == thresholdsByChannel.end() || thresholdIterator->second.empty())
      {
        ++missingChannels;

        std::cerr
          << "[WARNING] No threshold values found for bar "
          << barID
          << ", side "
          << side
          << std::endl;

        continue;
      }

      const ChannelOffsetResult result = SelectBestChannelOffset(inputFile, barID,side,selectedVov,selectedEnergyBin, thresholdIterator->second);
 
      if(!result.valid)
      {
        ++missingChannels;

        std::cerr
          << "[WARNING] No valid slope/Gaussian pair for bar "
          << barID
          << ", side "
          << side
          << std::endl;

        continue;
      }

 

      // ----------------------------------------------------
      // Fill control graphs
      // ----------------------------------------------------

      if(side == "L")
      {
        // Selected ith2
        const int ith2Point = graphSelectedIth2Left->GetN();
        graphSelectedIth2Left->SetPoint(ith2Point,barID,result.selectedIth2);
 
        // TBT offset
        const int offsetPoint =graphOffsetLeft->GetN();
        graphOffsetLeft->SetPoint(offsetPoint, barID,result.gaussian.mean);
        graphOffsetLeft->SetPointError(offsetPoint,0.,result.gaussian.meanError);
      }
      else
      {
        // Selected ith2
        const int ith2Point = graphSelectedIth2Right->GetN();
        graphSelectedIth2Right->SetPoint(ith2Point,barID,result.selectedIth2);
 
        // TBT offset
        const int offsetPoint =graphOffsetRight->GetN();
        graphOffsetRight->SetPoint(offsetPoint,barID,result.gaussian.mean);
        graphOffsetRight->SetPointError(offsetPoint,0.,result.gaussian.meanError);
      } 



      double significance = 0.;

      if(result.slope.slopeError > 0.)
      {
        significance = std::abs(result.slope.slope) / result.slope.slopeError;
      }
      else
      {
        significance = std::numeric_limits<double>::infinity();
      } 

      outputFile
        << std::setw(2)
        << barID
        << " "
        << side
        << " "
        << result.selectedIth2
        << " "
        << selectedVov
        << " "
        << selectedEnergyBin
        << " "
        << result.gaussian.mean
        << " "
        << result.gaussian.meanError
        << " "
        << result.gaussian.sigma
        << " "
        << result.gaussian.sigmaError
        << " "
        << result.slope.slope
        << " "
        << result.slope.slopeError
        << " "
        << std::abs(
             result.slope.slope
           )
        << " "
        << significance
        << "\n";

      ++writtenChannels;

      std::cout
        << "Bar "
        << std::setw(2)
        << barID
        << " side "
        << side
        << " | selected ith2 = "
        << std::setw(2)
        << result.selectedIth2
        << " DAC"
        << " | slope = "
        << result.slope.slope
        << " +/- "
        << result.slope.slopeError
        << " ns/ADC"
        << " | |slope|/error = "
        << significance
        << " | offset = "
        << result.gaussian.mean
        << " +/- "
        << result.gaussian.meanError
        << " ns"
        << std::endl;
    }
  }

// ========================================================
// Output plot names
// ========================================================

const std::string selectedIth2PlotName = Form("%s/selectedIth2_vs_barIndex_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
const std::string offsetPlotName = Form("%s/tbtOffset_channelByChannel_vs_barIndex_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
  
// ========================================================
// Selected ith2 vs bar index
// ========================================================

if(graphSelectedIth2Left->GetN() > 0 || graphSelectedIth2Right->GetN() > 0)
{
  TCanvas* canvasIth2 = new TCanvas("c_selectedIth2_vs_barIndex","",1000,750);
 
  canvasIth2->SetGridx();
  canvasIth2->SetGridy();

  canvasIth2->SetLeftMargin(0.13);
  canvasIth2->SetRightMargin(0.05);
  canvasIth2->SetBottomMargin(0.12);
  //canvasIth2->SetTopMargin(0.08);

  bool firstGraphDrawn = false;
  TGraph* axisGraph = nullptr;

  if(graphSelectedIth2Left->GetN() > 0)
  {
    graphSelectedIth2Left->SetTitle(";DUT bar index;Selected ith2^{*} [DAC]");
    graphSelectedIth2Left->Draw("APL");
    axisGraph = graphSelectedIth2Left;
    firstGraphDrawn = true;
  }

  if(graphSelectedIth2Right->GetN() > 0)
  {
    if(firstGraphDrawn)
    {
      graphSelectedIth2Right->Draw("PL SAME");
    }
    else
    {
      graphSelectedIth2Right->SetTitle(";DUT bar index;Selected ith2^{*} [DAC]");
      graphSelectedIth2Right->Draw("APL");
      axisGraph = graphSelectedIth2Right;
      firstGraphDrawn = true;
    }
  }

  if(axisGraph != nullptr)
  {
    axisGraph->GetXaxis()->SetLimits( firstBar-0.5,lastBar+0.5);
    axisGraph->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
    axisGraph->GetYaxis()->SetRangeUser(5.5,33.5);
    axisGraph->GetXaxis()->CenterTitle();
    axisGraph->GetYaxis()->CenterTitle();
    axisGraph->GetXaxis()->SetTitleOffset(1.10);
    axisGraph->GetYaxis()->SetTitleOffset(1.35);
  }

  TLegend* legendIth2 = new TLegend(0.17,0.73,0.39,0.86);
  legendIth2->SetBorderSize(0);
  legendIth2->SetFillStyle(0);
  legendIth2->SetTextFont(42);
  legendIth2->SetTextSize(0.038);

  if(graphSelectedIth2Left->GetN() > 0)
  {
    legendIth2->AddEntry(graphSelectedIth2Left,"Channels side L","pl");
  } 

  if(graphSelectedIth2Right->GetN() > 0)
  {
    legendIth2->AddEntry(graphSelectedIth2Right,"Channels side R","pl");
  }  

  legendIth2->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.05);
  latex.DrawLatex(0.13,0.91,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.22,0.91,"Private work");
 
  latex.SetTextFont(42);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.77,0.91,"BTL Test Beam");
 
  latex.SetTextSize(0.034);
  latex.DrawLatex(0.62,0.84,Form("V_{ov} = %.2f V",selectedVov));
  
  canvasIth2->Modified();
  canvasIth2->Update();

  canvasIth2->SaveAs(selectedIth2PlotName.c_str());
 
  delete legendIth2;
  delete canvasIth2;
}


// ========================================================
// TBT offset vs bar index
// ========================================================

if(graphOffsetLeft->GetN() > 0 || graphOffsetRight->GetN() > 0)
{ 
  TCanvas* canvasOffset = new TCanvas("c_tbtOffset_channelByChannel_vs_barIndex","",1000,750);
  
  canvasOffset->SetGridx();
  canvasOffset->SetGridy();

  canvasOffset->SetLeftMargin(0.13);
  canvasOffset->SetRightMargin(0.05);
  canvasOffset->SetBottomMargin(0.12);
  //canvasOffset->SetTopMargin(0.08);
 
  bool firstGraphDrawn = false;
  TGraphErrors* axisGraph = nullptr;

  if(graphOffsetLeft->GetN() > 0)
  {
    graphOffsetLeft->SetTitle(";DUT bar index;TBT channel-centering offset [ns]");
    graphOffsetLeft->Draw("APL");
    axisGraph = graphOffsetLeft;
    firstGraphDrawn = true; 
  }

  if(graphOffsetRight->GetN() > 0)
  {
    if(firstGraphDrawn)
    {
      graphOffsetRight->Draw("PL SAME");
    }
    else
    {
      graphOffsetRight->SetTitle(";DUT bar index;TBT channel-centering offset [ns]");
      graphOffsetRight->Draw("APL");
      axisGraph =graphOffsetRight;
      firstGraphDrawn = true;
    }
  }

  if(axisGraph != nullptr)
  {
    axisGraph->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
    axisGraph->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
    axisGraph->GetXaxis()->CenterTitle();
    axisGraph->GetYaxis()->CenterTitle();
    axisGraph->GetXaxis()->SetTitleOffset(1.10);
    axisGraph->GetYaxis()->SetTitleOffset(1.40);

    SetAutomaticOffsetYRange(axisGraph,axisGraph == graphOffsetLeft ? graphOffsetRight : graphOffsetLeft,0.12,0.28,0.02);
  } 

  TLegend* legendOffset = new TLegend(0.17,0.73,0.39,0.86);
  legendOffset->SetBorderSize(0);
  legendOffset->SetFillStyle(0);
  legendOffset->SetTextFont(42);
  legendOffset->SetTextSize(0.038);

  if(graphOffsetLeft->GetN() > 0)
  {
    legendOffset->AddEntry(graphOffsetLeft,"Channels side L","pl");
  }  

  if(graphOffsetRight->GetN() > 0)
  {
    legendOffset->AddEntry(graphOffsetRight,"Channels side R","pl");
  }  

  legendOffset->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.05);
  latex.DrawLatex(0.13,0.91,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.22,0.91,"Private work");
 
  latex.SetTextFont(42);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.77,0.91,"BTL Test Beam");
 
  latex.SetTextSize(0.034);
  latex.DrawLatex(0.62,0.84,Form("V_{ov} = %.2f V",selectedVov));
  
  canvasOffset->Modified();
  canvasOffset->Update();

  canvasOffset->SaveAs(offsetPlotName.c_str());
 
  delete legendOffset;
  delete canvasOffset;
  
}



  outputFile.close();

  inputFile->Close();
  delete inputFile;
delete graphSelectedIth2Left;
delete graphSelectedIth2Right;

delete graphOffsetLeft;
delete graphOffsetRight;
std::cout
  << "\n==============================================\n"
  << "Channel-by-channel TBT offset file written:\n"
  << outputFileName
  << "\n\nSelected ith2 control plot:\n"
  << selectedIth2PlotName
  << "\n\nTBT offset control plot:\n"
  << offsetPlotName
  << "\n\nValid channels  : "
  << writtenChannels
  << " / 32"
  << "\nMissing channels: "
  << missingChannels
  << "\n==============================================\n"
  << std::endl;
}
