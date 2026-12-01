#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TKey.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TAxis.h>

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

// ==========================================================
// Selection metric
// ==========================================================

enum class DispersionMetric
{
  kHistogramRMS,
  kGaussianSigma
};

struct GaussianResult
{
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  bool valid = false;
};

struct RMSResult
{
  double mean = 0.;
  double meanError = 0.;
  double rms = 0.;
  double rmsError = 0.;
  double entries = 0.;
  bool valid = false;
};

struct SlopeResult
{
  double slope = 0.;
  double slopeError = 0.;
  bool valid = false;
};

struct ChannelOffsetResult
{
  int selectedIth2 = -1;
  GaussianResult gaussian;
  RMSResult histogram;
  SlopeResult slopeDiagnostic;
  double selectedDispersion = 0.;
  double selectedDispersionError = 0.;
  bool valid = false;
};

using ChannelKey = std::pair<int,std::string>;
using ThresholdMap = std::map<ChannelKey,std::set<int>>;

std::string MetricLabel(const DispersionMetric metric)
{
  return (metric == DispersionMetric::kGaussianSigma) ?
    "GaussianSigma" : "HistogramRMS";
}

// ==========================================================
// Gaussian result
// ==========================================================

GaussianResult GetGaussianResult(TF1* fit)
{
  GaussianResult result;
  if(fit == nullptr || fit->GetNpar() < 3) return result;

  result.mean = fit->GetParameter(1);
  result.meanError = std::abs(fit->GetParError(1));
  result.sigma = std::abs(fit->GetParameter(2));
  result.sigmaError = std::abs(fit->GetParError(2));

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.sigma > 0.;

  return result;
}

GaussianResult GetTBTGaussianResult(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  GaussianResult result;
  if(inputFile == nullptr || inputFile->IsZombie()) return result;

  const std::string functionName = Form(
    "f_h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
    side.c_str(),barID,Vov,ith2,energyBin);

  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));
  if(fit == nullptr)
  {
    std::cerr << "[WARNING] Gaussian fit not found: " << functionName << std::endl;
    return result;
  }

  result = GetGaussianResult(fit);
  return result;
}

// ==========================================================
// Histogram RMS result
// ==========================================================

RMSResult GetTBTRMSResult(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  RMSResult result;
  if(inputFile == nullptr || inputFile->IsZombie()) return result;

  const std::string histogramName = Form(
    "h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d",
    side.c_str(),barID,Vov,ith2,energyBin);

  TH1* hist = dynamic_cast<TH1*>(inputFile->Get(histogramName.c_str()));
  if(hist == nullptr)
  {
    std::cerr << "[WARNING] TBT histogram not found: " << histogramName << std::endl;
    return result;
  }

  result.entries = hist->GetEntries();
  result.mean = hist->GetMean();
  result.meanError = hist->GetMeanError();
  result.rms = hist->GetRMS();
  result.rmsError = hist->GetRMSError();

  result.valid =
    result.entries > 0. &&
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.rms) &&
    std::isfinite(result.rmsError) &&
    result.rms > 0.;

  return result;
}

// ==========================================================
// Optional diagnostic: old TBT-vs-energy slope
// Not used in the new selection.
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
  if(inputFile == nullptr || inputFile->IsZombie()) return result;

  const std::string functionName = Form(
    "f_p1_tbt_vs_energy_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d",
    side.c_str(),barID,Vov,ith2,energyBin);

  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));
  if(fit == nullptr || fit->GetNpar() < 2) return result;

  result.slope = fit->GetParameter(1);
  result.slopeError = std::abs(fit->GetParError(1));
  result.valid = std::isfinite(result.slope) && std::isfinite(result.slopeError);

  return result;
}

// ==========================================================
// Discover available ith2 values from h1_tbt_* keys
// ==========================================================

ThresholdMap DiscoverAvailableThresholds(
    TFile* inputFile,
    const double selectedVov,
    const int selectedEnergyBin,
    const int firstBar,
    const int lastBar)
{
  ThresholdMap thresholdsByChannel;
  if(inputFile == nullptr || inputFile->IsZombie()) return thresholdsByChannel;

  const std::regex pattern(
    R"(^h1_tbt_([LR])_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)");

  TIter nextKey(inputFile->GetListOfKeys());
  while(TKey* key = dynamic_cast<TKey*>(nextKey()))
  {
    const std::string objectName = key->GetName();
    std::smatch match;
    if(!std::regex_match(objectName,match,pattern)) continue;

    const std::string side = match.str(1);
    const int barID = std::stoi(match.str(2));
    const double Vov = std::stod(match.str(3));
    const int ith2 = std::stoi(match.str(4));
    const int energyBin = std::stoi(match.str(5));

    if(barID < firstBar || barID > lastBar) continue;
    if(std::abs(Vov-selectedVov) > 1.e-6) continue;
    if(energyBin != selectedEnergyBin) continue;

    thresholdsByChannel[std::make_pair(barID,side)].insert(ith2);
  }

  return thresholdsByChannel;
}

// ==========================================================
// Select ith2 with minimum TBT dispersion
// ==========================================================

ChannelOffsetResult SelectBestChannelOffset(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int energyBin,
    const std::set<int>& availableThresholds,
    const DispersionMetric metric)
{
  ChannelOffsetResult bestResult;
  double bestDispersion = std::numeric_limits<double>::max();
  double bestError = std::numeric_limits<double>::max();
  constexpr double tolerance = 1.e-12;

  for(const int ith2 : availableThresholds)
  {
    const RMSResult rmsResult = GetTBTRMSResult(
      inputFile,barID,side,Vov,ith2,energyBin);

    const GaussianResult gaussianResult = GetTBTGaussianResult(
      inputFile,barID,side,Vov,ith2,energyBin);

    // Gaussian is always required because its mean is used as offset.
    if(!rmsResult.valid || !gaussianResult.valid) continue;

    double dispersion = 0.;
    double error = 0.;

    if(metric == DispersionMetric::kGaussianSigma)
    {
      dispersion = gaussianResult.sigma;
      error = gaussianResult.sigmaError;
    }
    else
    {
      dispersion = rmsResult.rms;
      error = rmsResult.rmsError;
    }

    const bool better = dispersion < bestDispersion-tolerance;
    const bool equal = std::abs(dispersion-bestDispersion) <= tolerance;
    const bool betterTie = equal && error < bestError;

    if(better || betterTie)
    {
      bestDispersion = dispersion;
      bestError = error;

      bestResult.selectedIth2 = ith2;
      bestResult.gaussian = gaussianResult;
      bestResult.histogram = rmsResult;
      bestResult.slopeDiagnostic = GetTBTSlopeResult(
        inputFile,barID,side,Vov,ith2,energyBin);
      bestResult.selectedDispersion = dispersion;
      bestResult.selectedDispersionError = error;
      bestResult.valid = true;
    }
  }

  return bestResult;
}

void StyleChannelGraph(TGraph* graph,const int color,const int markerStyle)
{
  if(graph == nullptr) return;
  graph->SetMarkerColor(color);
  graph->SetLineColor(color);
  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);
  graph->SetLineWidth(2);
}

bool SetAutomaticYRange(
    TGraphErrors* axisGraph,
    const TGraphErrors* secondGraph,
    const double lowerMarginFraction = 0.12,
    const double upperMarginFraction = 0.25,
    const double minimumHalfWidth = 0.02)
{
  if(axisGraph == nullptr) return false;

  double ymin = std::numeric_limits<double>::max();
  double ymax = -std::numeric_limits<double>::max();
  int n = 0;

  const auto update = [&](const TGraphErrors* graph)
  {
    if(graph == nullptr) return;
    for(int i = 0; i < graph->GetN(); ++i)
    {
      double x = 0., y = 0.;
      graph->GetPoint(i,x,y);
      const double ey = std::abs(graph->GetErrorY(i));
      if(!std::isfinite(y) || !std::isfinite(ey)) continue;
      ymin = std::min(ymin,y-ey);
      ymax = std::max(ymax,y+ey);
      ++n;
    }
  };

  update(axisGraph);
  update(secondGraph);
  if(n == 0) return false;

  double span = std::max(ymax-ymin,2.*minimumHalfWidth);
  axisGraph->GetYaxis()->SetRangeUser(
    ymin-lowerMarginFraction*span,
    ymax+upperMarginFraction*span);

  return true;
}

// ==========================================================
// Main macro
// ==========================================================

void writeTBTOffsets_minDispersion_channelByChannel()
{
  gROOT->SetBatch(kTRUE);

  // ========================================================
  // Configuration
  // ========================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

  const std::string outputDirectory =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/tbt_studies/tbt_offsets_minDispersion";

  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;
  const int firstBar = 0;
  const int lastBar = 15;

  // Recommended default for the equivalence test with min |dTBT/dE|.
  //const DispersionMetric selectedMetric = DispersionMetric::kHistogramRMS;

  // Alternative:
   const DispersionMetric selectedMetric = DispersionMetric::kGaussianSigma;

  const std::string metricLabel = MetricLabel(selectedMetric);

  TFile* inputFile = TFile::Open(inputFileName.c_str(),"READ");
  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input ROOT file:\n" << inputFileName << std::endl;
    if(inputFile != nullptr) delete inputFile;
    return;
  }

  if(gSystem->AccessPathName(outputDirectory.c_str()))
  {
    if(gSystem->mkdir(outputDirectory.c_str(),true) != 0)
    {
      std::cerr << "[ERROR] Cannot create output directory:\n" << outputDirectory << std::endl;
      inputFile->Close();
      delete inputFile;
      return;
    }
  }

  const ThresholdMap thresholdsByChannel = DiscoverAvailableThresholds(
    inputFile,selectedVov,selectedEnergyBin,firstBar,lastBar);

  if(thresholdsByChannel.empty())
  {
    std::cerr << "[ERROR] No h1_tbt_* histograms found" << std::endl;
    inputFile->Close();
    delete inputFile;
    return;
  }

  std::cout << "\n[INFO] Selection metric: " << metricLabel << std::endl;

  const std::string outputFileName = Form(
    "%s/tbt_offsets_channelByChannel_min%s_Vov%.2f_energyBin%02d.txt",
    outputDirectory.c_str(),metricLabel.c_str(),selectedVov,selectedEnergyBin);

  std::ofstream outputFile(outputFileName);
  if(!outputFile.is_open())
  {
    std::cerr << "[ERROR] Cannot create output file:\n" << outputFileName << std::endl;
    inputFile->Close();
    delete inputFile;
    return;
  }

  outputFile
    << "# TBT channel-centering offsets from minimum-dispersion criterion\n"
    << "# selection metric = " << metricLabel << "\n"
    << "# Offset is still the Gaussian mean of the selected TBT distribution\n"
    << "# First nine columns remain compatible with the current ReadTBTOffsets helper\n"
    << "# barID side selectedIth2 Vov energyBin "
       "gaussianMean gaussianMeanError gaussianSigma gaussianSigmaError "
       "histRMS histRMSError histMean histMeanError "
       "selectedDispersion selectedDispersionError "
       "slopeDiagnostic slopeDiagnosticError\n";

  outputFile << std::fixed << std::setprecision(9);

  TGraph* gIth2L = new TGraph();
  TGraph* gIth2R = new TGraph();
  TGraphErrors* gOffsetL = new TGraphErrors();
  TGraphErrors* gOffsetR = new TGraphErrors();
  TGraphErrors* gDispL = new TGraphErrors();
  TGraphErrors* gDispR = new TGraphErrors();

  StyleChannelGraph(gIth2L,kRed+1,20);
  StyleChannelGraph(gIth2R,kBlue+1,21);
  StyleChannelGraph(gOffsetL,kRed+1,20);
  StyleChannelGraph(gOffsetR,kBlue+1,21);
  StyleChannelGraph(gDispL,kRed+1,20);
  StyleChannelGraph(gDispR,kBlue+1,21);

  int writtenChannels = 0;
  int missingChannels = 0;

  for(int barID = firstBar; barID <= lastBar; ++barID)
  {
    for(const std::string side : {"L","R"})
    {
      const ChannelKey key = std::make_pair(barID,side);
      const auto it = thresholdsByChannel.find(key);

      if(it == thresholdsByChannel.end() || it->second.empty())
      {
        ++missingChannels;
        continue;
      }

      const ChannelOffsetResult result = SelectBestChannelOffset(
        inputFile,barID,side,selectedVov,selectedEnergyBin,it->second,selectedMetric);

      if(!result.valid)
      {
        ++missingChannels;
        continue;
      }

      if(side == "L")
      {
        int i = gIth2L->GetN();
        gIth2L->SetPoint(i,barID,result.selectedIth2);

        i = gOffsetL->GetN();
        gOffsetL->SetPoint(i,barID,result.gaussian.mean);
        gOffsetL->SetPointError(i,0.,result.gaussian.meanError);

        i = gDispL->GetN();
        gDispL->SetPoint(i,barID,result.selectedDispersion);
        gDispL->SetPointError(i,0.,result.selectedDispersionError);
      }
      else
      {
        int i = gIth2R->GetN();
        gIth2R->SetPoint(i,barID,result.selectedIth2);

        i = gOffsetR->GetN();
        gOffsetR->SetPoint(i,barID,result.gaussian.mean);
        gOffsetR->SetPointError(i,0.,result.gaussian.meanError);

        i = gDispR->GetN();
        gDispR->SetPoint(i,barID,result.selectedDispersion);
        gDispR->SetPointError(i,0.,result.selectedDispersionError);
      }

      const double slope = result.slopeDiagnostic.valid ?
        result.slopeDiagnostic.slope : std::numeric_limits<double>::quiet_NaN();
      const double slopeErr = result.slopeDiagnostic.valid ?
        result.slopeDiagnostic.slopeError : std::numeric_limits<double>::quiet_NaN();

      outputFile
        << std::setw(2) << barID << " "
        << side << " "
        << result.selectedIth2 << " "
        << selectedVov << " "
        << selectedEnergyBin << " "
        << result.gaussian.mean << " "
        << result.gaussian.meanError << " "
        << result.gaussian.sigma << " "
        << result.gaussian.sigmaError << " "
        << result.histogram.rms << " "
        << result.histogram.rmsError << " "
        << result.histogram.mean << " "
        << result.histogram.meanError << " "
        << result.selectedDispersion << " "
        << result.selectedDispersionError << " "
        << slope << " "
        << slopeErr << "\n";

      std::cout
        << "Bar " << std::setw(2) << barID
        << " side " << side
        << " | selected ith2 = " << result.selectedIth2
        << " | " << metricLabel << " = "
        << result.selectedDispersion << " +/- "
        << result.selectedDispersionError << " ns"
        << " | Gaussian sigma = " << result.gaussian.sigma
        << " +/- " << result.gaussian.sigmaError << " ns"
        << " | RMS = " << result.histogram.rms
        << " +/- " << result.histogram.rmsError << " ns"
        << " | offset = " << result.gaussian.mean
        << " +/- " << result.gaussian.meanError << " ns";

      if(result.slopeDiagnostic.valid)
      {
        std::cout
          << " | diagnostic slope = " << result.slopeDiagnostic.slope
          << " +/- " << result.slopeDiagnostic.slopeError << " ns/ADC";
      }

      std::cout << std::endl;
      ++writtenChannels;
    }
  }

  const std::string ith2Plot = Form(
    "%s/selectedIth2_min%s_vs_barIndex_Vov%.2f_energyBin%02d.pdf",
    outputDirectory.c_str(),metricLabel.c_str(),selectedVov,selectedEnergyBin);

  const std::string offsetPlot = Form(
    "%s/tbtOffset_min%s_vs_barIndex_Vov%.2f_energyBin%02d.pdf",
    outputDirectory.c_str(),metricLabel.c_str(),selectedVov,selectedEnergyBin);

  const std::string dispersionPlot = Form(
    "%s/selectedDispersion_min%s_vs_barIndex_Vov%.2f_energyBin%02d.pdf",
    outputDirectory.c_str(),metricLabel.c_str(),selectedVov,selectedEnergyBin);

  // --------------------------------------------------------
  // Selected ith2 plot
  // --------------------------------------------------------
  {
    TCanvas* c = new TCanvas("c_selectedIth2_minDispersion","",1000,750);
    c->SetGridx(); c->SetGridy();
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05); c->SetBottomMargin(0.12);

    TGraph* axisGraph = nullptr;
    if(gIth2L->GetN() > 0)
    {
      gIth2L->SetTitle(";DUT bar index;Selected ith2^{*} [DAC]");
      gIth2L->Draw("APL");
      axisGraph = gIth2L;
    }
    if(gIth2R->GetN() > 0)
    {
      if(axisGraph) gIth2R->Draw("PL SAME");
      else
      {
        gIth2R->SetTitle(";DUT bar index;Selected ith2^{*} [DAC]");
        gIth2R->Draw("APL");
        axisGraph = gIth2R;
      }
    }

    if(axisGraph)
    {
      axisGraph->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
      axisGraph->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
      axisGraph->GetYaxis()->SetRangeUser(5.5,33.5);
    }

    TLegend* leg = new TLegend(0.17,0.73,0.39,0.86);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    if(gIth2L->GetN() > 0) leg->AddEntry(gIth2L,"Channels side L","pl");
    if(gIth2R->GetN() > 0) leg->AddEntry(gIth2R,"Channels side R","pl");
    leg->Draw();

    TLatex latex; latex.SetNDC();
    latex.SetTextFont(61); latex.SetTextSize(0.05); latex.DrawLatex(0.13,0.91,"CMS");
    latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.22,0.91,"Private work");
    latex.SetTextFont(42); latex.DrawLatex(0.73,0.91,"BTL Test Beam");
    latex.SetTextSize(0.032); latex.DrawLatex(0.55,0.84,Form("selection: min %s",metricLabel.c_str()));

    c->SaveAs(ith2Plot.c_str());
    delete leg; delete c;
  }

  // --------------------------------------------------------
  // Offset plot
  // --------------------------------------------------------
  {
    TCanvas* c = new TCanvas("c_tbtOffset_minDispersion","",1000,750);
    c->SetGridx(); c->SetGridy();
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05); c->SetBottomMargin(0.12);

    TGraphErrors* axisGraph = nullptr;
    if(gOffsetL->GetN() > 0)
    {
      gOffsetL->SetTitle(";DUT bar index;TBT channel-centering offset [ns]");
      gOffsetL->Draw("APL");
      axisGraph = gOffsetL;
    }
    if(gOffsetR->GetN() > 0)
    {
      if(axisGraph) gOffsetR->Draw("PL SAME");
      else
      {
        gOffsetR->SetTitle(";DUT bar index;TBT channel-centering offset [ns]");
        gOffsetR->Draw("APL");
        axisGraph = gOffsetR;
      }
    }

    if(axisGraph)
    {
      axisGraph->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
      axisGraph->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
      SetAutomaticYRange(axisGraph,axisGraph==gOffsetL ? gOffsetR : gOffsetL,0.12,0.28,0.02);
    }

    TLegend* leg = new TLegend(0.17,0.73,0.39,0.86);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    if(gOffsetL->GetN() > 0) leg->AddEntry(gOffsetL,"Channels side L","pl");
    if(gOffsetR->GetN() > 0) leg->AddEntry(gOffsetR,"Channels side R","pl");
    leg->Draw();

    TLatex latex; latex.SetNDC();
    latex.SetTextFont(61); latex.SetTextSize(0.05); latex.DrawLatex(0.13,0.91,"CMS");
    latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.22,0.91,"Private work");
    latex.SetTextFont(42); latex.DrawLatex(0.73,0.91,"BTL Test Beam");
    latex.SetTextSize(0.032); latex.DrawLatex(0.55,0.84,Form("selection: min %s",metricLabel.c_str()));

    c->SaveAs(offsetPlot.c_str());
    delete leg; delete c;
  }

  // --------------------------------------------------------
  // Selected dispersion plot
  // --------------------------------------------------------
  {
    TCanvas* c = new TCanvas("c_selectedDispersion_minDispersion","",1000,750);
    c->SetGridx(); c->SetGridy();
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05); c->SetBottomMargin(0.12);

    const std::string yTitle =
      (selectedMetric == DispersionMetric::kGaussianSigma) ?
      "Selected TBT Gaussian #sigma [ns]" : "Selected TBT RMS [ns]";

    TGraphErrors* axisGraph = nullptr;
    if(gDispL->GetN() > 0)
    {
      gDispL->SetTitle(Form(";DUT bar index;%s",yTitle.c_str()));
      gDispL->Draw("APL");
      axisGraph = gDispL;
    }
    if(gDispR->GetN() > 0)
    {
      if(axisGraph) gDispR->Draw("PL SAME");
      else
      {
        gDispR->SetTitle(Form(";DUT bar index;%s",yTitle.c_str()));
        gDispR->Draw("APL");
        axisGraph = gDispR;
      }
    }

    if(axisGraph)
    {
      axisGraph->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
      axisGraph->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
      SetAutomaticYRange(axisGraph,axisGraph==gDispL ? gDispR : gDispL,0.12,0.28,0.01);
    }

    TLegend* leg = new TLegend(0.17,0.73,0.39,0.86);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    if(gDispL->GetN() > 0) leg->AddEntry(gDispL,"Channels side L","pl");
    if(gDispR->GetN() > 0) leg->AddEntry(gDispR,"Channels side R","pl");
    leg->Draw();

    TLatex latex; latex.SetNDC();
    latex.SetTextFont(61); latex.SetTextSize(0.05); latex.DrawLatex(0.13,0.91,"CMS");
    latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.22,0.91,"Private work");
    latex.SetTextFont(42); latex.DrawLatex(0.73,0.91,"BTL Test Beam");
    latex.SetTextSize(0.032); latex.DrawLatex(0.55,0.84,Form("selection: min %s",metricLabel.c_str()));

    c->SaveAs(dispersionPlot.c_str());
    delete leg; delete c;
  }

  outputFile.close();
  inputFile->Close();
  delete inputFile;

  delete gIth2L; delete gIth2R;
  delete gOffsetL; delete gOffsetR;
  delete gDispL; delete gDispR;

  std::cout
    << "\n==============================================\n"
    << "Minimum-dispersion offset file:\n" << outputFileName
    << "\nSelection metric: " << metricLabel
    << "\nValid channels  : " << writtenChannels << " / 32"
    << "\nMissing channels: " << missingChannels
    << "\n==============================================\n"
    << std::endl;
}

