// ============================================================================
// compareEnergyAndLUTTimingResolution.C
//
// Compare the timing resolution obtained with:
//   1) standard energy-based amplitude-walk correction;
//   2) LUT-based slope amplitude-walk correction.
//
// Two stages are compared:
//   A) after amplitude-walk correction, before phase correction;
//   B) after the complete chain: amplitude-walk + phase correction.
//
// For every ith2, Vov and energyBin, one canvas with two pads is produced:
//   - left pad  : DUT L channels, sigma(DeltaT) vs bar index;
//   - right pad : DUT R channels, sigma(DeltaT) vs bar index.
//
// In each pad two TGraphErrors are overlaid:
//   - Energy-based AWC;
//   - LUT-based AWC.
//
// The Y error of each point is the Gaussian-fit uncertainty on sigma.
// The legend reports, for each method and side:
//   <sigma> = mean sigma across available bars
//   RMS     = channel-to-channel RMS of sigma
//
// The macro first tries to read the Gaussian TF1 already written by the main
// analysis:
//
//   f_<histogramName>_gaus
//
// If the TF1 is missing, the histogram is refitted with the same basic
// strategy used by FitAndSaveHisto: Gaussian fit around the peak +/- 1 RMS.
//
// Expected histogram names:
//
// Before phase correction:
//   h1_deltaT_tL_tAveRefCor_eCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tR_tAveRefCor_eCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tL_tAveRefCor_lookupCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tR_tAveRefCor_lookupCor_barXX_VovY.YY_thZZ_energyBinNN
//
// After phase correction:
//   h1_deltaT_tL_tAveRefCor_eCor_phaseCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tR_tAveRefCor_eCor_phaseCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tL_tAveRefCor_lookupCor_phaseCor_barXX_VovY.YY_thZZ_energyBinNN
//   h1_deltaT_tR_tAveRefCor_lookupCor_phaseCor_barXX_VovY.YY_thZZ_energyBinNN
//
// Usage:
//   root -l
//   .L compareEnergyAndLUTTimingResolution.C+
//   compareEnergyAndLUTTimingResolution();
// ============================================================================

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH1F.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <regex>
#include <set>
#include <string>
#include <utility>
#include <vector>


struct ResolutionInfo
{
  std::string histName;
  std::string side;      // L or R
  std::string method;    // Energy or LUT
  bool phaseCorrected = false;

  int bar = -1;
  double Vov = 0.;
  int ith2 = -1;
  int energyBin = -1;
};


struct SigmaResult
{
  bool valid = false;

  double sigma = 0.;
  double sigmaError = 0.;

  double mean = 0.;
  double meanError = 0.;

  double chi2 = 0.;
  double ndf = 0.;

  std::string source;
};


struct ResolutionRecord
{
  ResolutionInfo info;
  SigmaResult fit;
};


struct ChannelStats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
};


struct PlotKey
{
  double Vov = 0.;
  int ith2 = -1;
  int energyBin = -1;
  bool phaseCorrected = false;

  bool operator<(const PlotKey& other) const
  {
    if(Vov != other.Vov)
      return Vov < other.Vov;

    if(ith2 != other.ith2)
      return ith2 < other.ith2;

    if(energyBin != other.energyBin)
      return energyBin < other.energyBin;

    return phaseCorrected < other.phaseCorrected;
  }
};


// ============================================================================
// Parse the four histogram families used in this comparison
// ============================================================================
bool ParseResolutionHistogramName(
    const std::string& name,
    ResolutionInfo& info)
{
  static const std::regex re(
    R"(^h1_deltaT_t([LR])_tAveRefCor_(eCor|lookupCor)(_phaseCor)?_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)"
  );

  std::smatch match;

  if(!std::regex_match(name,match,re))
    return false;

  info.histName = name;
  info.side = match[1].str();

  const std::string methodToken = match[2].str();
  info.method = (methodToken == "eCor") ? "Energy" : "LUT";

  info.phaseCorrected = match[3].matched;
  info.bar = std::stoi(match[4].str());
  info.Vov = std::stod(match[5].str());
  info.ith2 = std::stoi(match[6].str());
  info.energyBin = std::stoi(match[7].str());

  return true;
}


// ============================================================================
// Mean and population RMS of sigma across channels
// ============================================================================
ChannelStats ComputeChannelStats(
    const std::vector<const ResolutionRecord*>& records)
{
  ChannelStats stats;
  std::vector<double> values;

  for(const auto* record : records)
  {
    if(!record || !record->fit.valid)
      continue;

    if(!std::isfinite(record->fit.sigma))
      continue;

    values.push_back(record->fit.sigma);
  }

  stats.n = static_cast<int>(values.size());

  if(stats.n == 0)
    return stats;

  stats.mean =
    std::accumulate(values.begin(),values.end(),0.) /
    static_cast<double>(stats.n);

  double variance = 0.;

  for(const double value : values)
  {
    variance +=
      (value-stats.mean) *
      (value-stats.mean);
  }

  variance /= static_cast<double>(stats.n);
  stats.rms = std::sqrt(std::max(0.,variance));

  return stats;
}


// ============================================================================
// Read the Gaussian fit already stored by FitAndSaveHisto
// ============================================================================
SigmaResult ReadStoredGaussianFit(
    TFile* inputFile,
    const ResolutionInfo& info)
{
  SigmaResult result;

  if(!inputFile)
    return result;

  const std::string fitName =
    "f_" + info.histName + "_gaus";

  TF1* fit =
    dynamic_cast<TF1*>(
      inputFile->Get(fitName.c_str())
    );

  if(!fit || fit->GetNpar() < 3)
    return result;

  result.mean = fit->GetParameter(1);
  result.meanError = fit->GetParError(1);

  result.sigma = std::abs(fit->GetParameter(2));
  result.sigmaError = fit->GetParError(2);

  result.chi2 = fit->GetChisquare();
  result.ndf = fit->GetNDF();

  result.valid =
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.sigma > 0. &&
    result.sigmaError >= 0.;

  if(result.valid)
    result.source = "storedFit";

  return result;
}


// ============================================================================
// Fallback Gaussian fit if the stored TF1 is missing
// ============================================================================
SigmaResult RefitHistogram(
    TH1* inputHistogram,
    const ResolutionInfo& info)
{
  SigmaResult result;

  if(!inputHistogram || inputHistogram->GetEntries() < 10.)
    return result;

  TH1* histogram =
    dynamic_cast<TH1*>(
      inputHistogram->Clone(
        Form("h_tmpResolutionFit_%s",info.histName.c_str())
      )
    );

  if(!histogram)
    return result;

  histogram->SetDirectory(nullptr);

  // Approximate AutoRangeRMS(h,5) used in the main analysis.
  const double initialMean = histogram->GetMean();
  const double initialRMS = histogram->GetRMS();

  if(!std::isfinite(initialMean) ||
     !std::isfinite(initialRMS) ||
     initialRMS <= 0.)
  {
    delete histogram;
    return result;
  }

  histogram->GetXaxis()->SetRangeUser(
    initialMean-5.*initialRMS,
    initialMean+5.*initialRMS
  );

  // Same nominal fit-range logic as FitAndSaveHisto:
  // peak +/- 1 RMS.
  const int peakBin = histogram->GetMaximumBin();
  const double peakX = histogram->GetXaxis()->GetBinCenter(peakBin);
  const double sigmaGuess = histogram->GetRMS();

  double xmin = peakX-sigmaGuess;
  double xmax = peakX+sigmaGuess;

  xmin = std::max(xmin,histogram->GetXaxis()->GetXmin());
  xmax = std::min(xmax,histogram->GetXaxis()->GetXmax());

  if(!(xmax > xmin))
  {
    delete histogram;
    return result;
  }

  TF1* fit =
    new TF1(
      Form("f_tmpResolution_%s",info.histName.c_str()),
      "gaus",
      xmin,
      xmax
    );

  fit->SetParameters(
    histogram->GetMaximum(),
    peakX,
    sigmaGuess
  );

  TFitResultPtr fitResult =
    histogram->Fit(fit,"QRSN");

  if(static_cast<int>(fitResult) == 0)
  {
    result.mean = fit->GetParameter(1);
    result.meanError = fit->GetParError(1);

    result.sigma = std::abs(fit->GetParameter(2));
    result.sigmaError = fit->GetParError(2);

    result.chi2 = fit->GetChisquare();
    result.ndf = fit->GetNDF();

    result.valid =
      std::isfinite(result.sigma) &&
      std::isfinite(result.sigmaError) &&
      result.sigma > 0. &&
      result.sigmaError >= 0.;

    if(result.valid)
      result.source = "refit";
  }

  delete fit;
  delete histogram;

  return result;
}


// ============================================================================
// Extract sigma: use stored fit first, fallback to refit if needed
// ============================================================================
SigmaResult ExtractSigma(
    TFile* inputFile,
    const ResolutionInfo& info)
{
  SigmaResult result =
    ReadStoredGaussianFit(inputFile,info);

  if(result.valid)
    return result;

  TH1* histogram =
    dynamic_cast<TH1*>(
      inputFile->Get(info.histName.c_str())
    );

  return RefitHistogram(histogram,info);
}


// ============================================================================
// Select records by side and method
// ============================================================================
std::vector<const ResolutionRecord*> SelectRecords(
    const std::vector<ResolutionRecord>& records,
    const std::string& side,
    const std::string& method)
{
  std::vector<const ResolutionRecord*> selected;

  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    if(record.info.side != side)
      continue;

    if(record.info.method != method)
      continue;

    selected.push_back(&record);
  }

  std::sort(
    selected.begin(),
    selected.end(),
    [](const ResolutionRecord* a,const ResolutionRecord* b)
    {
      return a->info.bar < b->info.bar;
    }
  );

  return selected;
}


// ============================================================================
// Build TGraphErrors:
//   x  = bar index
//   y  = sigma(DeltaT)
//   ey = Gaussian-fit uncertainty on sigma
// ============================================================================
TGraphErrors* BuildGraph(
    const std::vector<const ResolutionRecord*>& records,
    const std::string& name)
{
  TGraphErrors* graph = new TGraphErrors();
  graph->SetName(name.c_str());

  int point = 0;

  for(const auto* record : records)
  {
    graph->SetPoint(
      point,
      record->info.bar,
      record->fit.sigma
    );

    graph->SetPointError(
      point,
      0.,
      record->fit.sigmaError
    );

    ++point;
  }

  return graph;
}


// ============================================================================
// Determine a common Y range for the L and R pads
// ============================================================================
std::pair<double,double> DetermineYRange(
    const std::vector<const ResolutionRecord*>& energyL,
    const std::vector<const ResolutionRecord*>& lutL,
    const std::vector<const ResolutionRecord*>& energyR,
    const std::vector<const ResolutionRecord*>& lutR)
{
  double ymin = std::numeric_limits<double>::max();
  double ymax = -std::numeric_limits<double>::max();

  const std::vector<const std::vector<const ResolutionRecord*>*> groups =
  {
    &energyL,
    &lutL,
    &energyR,
    &lutR
  };

  for(const auto* group : groups)
  {
    for(const auto* record : *group)
    {
      ymin = std::min(
        ymin,
        record->fit.sigma-record->fit.sigmaError
      );

      ymax = std::max(
        ymax,
        record->fit.sigma+record->fit.sigmaError
      );
    }
  }

  if(!(ymax > ymin))
    return {0.,200.};

  const double width = ymax-ymin;

  return {
    std::max(0.,ymin-0.20*width),
    ymax+0.25*width
  };
}


// ============================================================================
// Draw one side (L or R) in one pad
// ============================================================================
void DrawSidePad(
    TPad* pad,
    TGraphErrors* graphEnergy,
    TGraphErrors* graphLUT,
    const std::vector<const ResolutionRecord*>& energyRecords,
    const std::vector<const ResolutionRecord*>& lutRecords,
    const std::string& side,
    const PlotKey& key,
    const std::pair<double,double>& yRange)
{
  if(!pad)
    return;

  pad->cd();

  pad->SetLeftMargin(0.13);
  pad->SetRightMargin(0.04);
  pad->SetBottomMargin(0.13);
  pad->SetTopMargin(0.12);
  pad->SetGridy();

  TH1F* frame =
    new TH1F(
      Form(
        "frame_sigmaResolution_%s_th%02d_%s",
        side.c_str(),
        key.ith2,
        key.phaseCorrected ? "phaseCor" : "AWConly"
      ),
      ";bar index;#sigma(#DeltaT) [ps]",
      16,
      -0.5,
      15.5
    );

  frame->SetStats(0);
  frame->SetMinimum(yRange.first);
  frame->SetMaximum(yRange.second);
  frame->GetXaxis()->SetNdivisions(16);
  frame->Draw("AXIS");

  graphEnergy->SetMarkerStyle(20);
  graphEnergy->SetMarkerSize(1.0);
  graphEnergy->SetMarkerColor(kBlue+1);
  graphEnergy->SetLineColor(kBlue+1);
  graphEnergy->SetLineWidth(2);

  graphLUT->SetMarkerStyle(21);
  graphLUT->SetMarkerSize(1.0);
  graphLUT->SetMarkerColor(kRed+1);
  graphLUT->SetLineColor(kRed+1);
  graphLUT->SetLineWidth(2);

  graphEnergy->Draw("P SAME");
  graphLUT->Draw("P SAME");

  const ChannelStats statsEnergy =
    ComputeChannelStats(energyRecords);

  const ChannelStats statsLUT =
    ComputeChannelStats(lutRecords);

  // Legend values are the mean and channel-to-channel RMS of sigma
  // for the selected side and correction method.
  TLegend* legend =
    new TLegend(
      0.39,
      0.69,
      0.95,
      0.88
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.031);

  legend->AddEntry(
    graphEnergy,
    Form(
      "Energy: #LT#sigma#GT = %.2f ps, RMS = %.2f ps",
      statsEnergy.mean,
      statsEnergy.rms
    ),
    "pe"
  );

  legend->AddEntry(
    graphLUT,
    Form(
      "LT: #LT#sigma#GT = %.2f ps, RMS = %.2f ps",
      statsLUT.mean,
      statsLUT.rms
    ),
    "pe"
  );

  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);

  latex.DrawLatex(
    0.15,
    0.93,
    Form(
      "Side %s   |   i_{th2} = %d DAC   |   V_{ov} = %.2f V",
      side.c_str(),
      key.ith2,
      key.Vov
    )
  );
}


// ============================================================================
// Produce one two-pad comparison canvas for one threshold and one stage
// ============================================================================
void MakeComparisonCanvas(
    const std::vector<ResolutionRecord>& records,
    const PlotKey& key,
    const std::string& plotDir,
    TFile* outputFile)
{
  const auto energyL = SelectRecords(records,"L","Energy");
  const auto lutL    = SelectRecords(records,"L","LUT");
  const auto energyR = SelectRecords(records,"R","Energy");
  const auto lutR    = SelectRecords(records,"R","LUT");

  const std::string stageTag =
    key.phaseCorrected ?
    "AWCplusPhase" :
    "AWConly";

  const std::string stageLabel =
    key.phaseCorrected ?
    "After amplitude-walk + phase correction" :
    "After amplitude-walk correction (before phase correction)";

  TGraphErrors* graphEnergyL =
    BuildGraph(
      energyL,
      Form(
        "g_sigmaDeltaT_Energy_L_th%02d_Vov%.2f_energyBin%02d_%s",
        key.ith2,key.Vov,key.energyBin,stageTag.c_str()
      )
    );

  TGraphErrors* graphLUTL =
    BuildGraph(
      lutL,
      Form(
        "g_sigmaDeltaT_LUT_L_th%02d_Vov%.2f_energyBin%02d_%s",
        key.ith2,key.Vov,key.energyBin,stageTag.c_str()
      )
    );

  TGraphErrors* graphEnergyR =
    BuildGraph(
      energyR,
      Form(
        "g_sigmaDeltaT_Energy_R_th%02d_Vov%.2f_energyBin%02d_%s",
        key.ith2,key.Vov,key.energyBin,stageTag.c_str()
      )
    );

  TGraphErrors* graphLUTR =
    BuildGraph(
      lutR,
      Form(
        "g_sigmaDeltaT_LUT_R_th%02d_Vov%.2f_energyBin%02d_%s",
        key.ith2,key.Vov,key.energyBin,stageTag.c_str()
      )
    );

  const auto yRange =
    DetermineYRange(
      energyL,
      lutL,
      energyR,
      lutR
    );

  TCanvas* canvas =
    new TCanvas(
      Form(
        "c_sigmaDeltaT_EnergyVsLUT_th%02d_Vov%.2f_energyBin%02d_%s",
        key.ith2,key.Vov,key.energyBin,stageTag.c_str()
      ),
      "",
      1400,
      650
    );

  TPad* padL =
    new TPad(
      Form("padL_th%02d_%s",key.ith2,stageTag.c_str()),
      "",
      0.,0.,0.5,1.
    );

  TPad* padR =
    new TPad(
      Form("padR_th%02d_%s",key.ith2,stageTag.c_str()),
      "",
      0.5,0.,1.,1.
    );

  padL->Draw();
  padR->Draw();

  DrawSidePad(
    padL,
    graphEnergyL,
    graphLUTL,
    energyL,
    lutL,
    "L",
    key,
    yRange
  );

  DrawSidePad(
    padR,
    graphEnergyR,
    graphLUTR,
    energyR,
    lutR,
    "R",
    key,
    yRange
  );

  canvas->cd();

  TLatex stageLatex;
  stageLatex.SetNDC();
  stageLatex.SetTextAlign(22);
  stageLatex.SetTextSize(0.025);

  //stageLatex.DrawLatex(
  //  0.50,
  //  0.985,
   // stageLabel.c_str()
  //);

  gSystem->mkdir(plotDir.c_str(),true);

  canvas->SaveAs(
    Form("%s/%s.png",plotDir.c_str(),canvas->GetName())
  );

  canvas->SaveAs(
    Form("%s/%s.pdf",plotDir.c_str(),canvas->GetName())
  );

  if(outputFile)
  {
    outputFile->cd();

    graphEnergyL->Write();
    graphLUTL->Write();
    graphEnergyR->Write();
    graphLUTR->Write();
    canvas->Write();
  }

  delete padL;
  delete padR;
  delete canvas;

  delete graphEnergyL;
  delete graphLUTL;
  delete graphEnergyR;
  delete graphLUTR;
}


// ============================================================================
// MAIN
// ============================================================================
void compareEnergyAndLUTTimingResolution(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const char* outputBaseDir =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/resolutionComparison",
    const char* plotBaseDir =
      "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_resolutionComparison",
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  gSystem->mkdir(outputBaseDir,true);
  gSystem->mkdir(plotBaseDir,true);

  const std::string outputRootName =
    std::string(outputBaseDir) +
    "/energyVsLUT_timingResolutionSummary.root";

  const std::string detailTSVName =
    std::string(outputBaseDir) +
    "/energyVsLUT_timingResolution_detail.tsv";

  const std::string summaryTSVName =
    std::string(outputBaseDir) +
    "/energyVsLUT_timingResolution_summary.tsv";


  // --------------------------------------------------------------------------
  // Open input ROOT file
  // --------------------------------------------------------------------------
  TFile* inputFile =
    TFile::Open(inputFileName,"READ");

  if(!inputFile || inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;

    return;
  }


  // --------------------------------------------------------------------------
  // Scan keys and identify requested timing histograms.
  // ROOT key cycles are deduplicated by nominal object name.
  // --------------------------------------------------------------------------
  std::vector<ResolutionInfo> infos;
  std::set<std::string> seenNames;

  TIter next(inputFile->GetListOfKeys());
  TObject* object = nullptr;

  while((object = next()))
  {
    const std::string name = object->GetName();

    ResolutionInfo info;

    if(!ParseResolutionHistogramName(name,info))
      continue;

    if(selectedVov >= 0. &&
       std::abs(info.Vov-selectedVov) > 1.e-6)
    {
      continue;
    }

    if(selectedEnergyBin >= 0 &&
       info.energyBin != selectedEnergyBin)
    {
      continue;
    }

    // LUT method exists only for ith2 > ith1 = 10.
    if(info.ith2 <= 10)
      continue;

    if(!seenNames.insert(name).second)
      continue;

    infos.push_back(info);
  }


  std::sort(
    infos.begin(),
    infos.end(),
    [](const ResolutionInfo& a,const ResolutionInfo& b)
    {
      if(a.Vov != b.Vov)
        return a.Vov < b.Vov;

      if(a.energyBin != b.energyBin)
        return a.energyBin < b.energyBin;

      if(a.ith2 != b.ith2)
        return a.ith2 < b.ith2;

      if(a.phaseCorrected != b.phaseCorrected)
        return a.phaseCorrected < b.phaseCorrected;

      if(a.side != b.side)
        return a.side < b.side;

      if(a.method != b.method)
        return a.method < b.method;

      return a.bar < b.bar;
    }
  );


  if(infos.empty())
  {
    std::cerr
      << "[ERROR] No matching timing-resolution histograms were found.\n"
      << "Check histogram names and selected Vov/energyBin."
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }


  std::cout
    << "[INFO] Matching unique histograms: "
    << infos.size()
    << std::endl;


  // --------------------------------------------------------------------------
  // Extract sigma for every bar / side / method / stage
  // --------------------------------------------------------------------------
  std::vector<ResolutionRecord> records;
  int nValid = 0;

  for(const auto& info : infos)
  {
    SigmaResult sigmaResult =
      ExtractSigma(inputFile,info);

    ResolutionRecord record;
    record.info = info;
    record.fit = sigmaResult;

    records.push_back(record);

    if(!sigmaResult.valid)
    {
      std::cerr
        << "[SKIP] Could not determine sigma for "
        << info.histName
        << std::endl;

      continue;
    }

    ++nValid;

    std::cout
      << "[SIGMA] "
      << info.method
      << " "
      << (info.phaseCorrected ? "AWC+phase" : "AWC-only")
      << " | bar "
      << info.bar
      << " "
      << info.side
      << " | ith2="
      << info.ith2
      << " | sigma="
      << sigmaResult.sigma
      << " +/- "
      << sigmaResult.sigmaError
      << " ps ["
      << sigmaResult.source
      << "]"
      << std::endl;
  }


  // --------------------------------------------------------------------------
  // Open ROOT summary output
  // --------------------------------------------------------------------------
  TFile* outputFile =
    TFile::Open(outputRootName.c_str(),"RECREATE");

  if(!outputFile || outputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot create output ROOT file:\n"
      << outputRootName
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }


  // --------------------------------------------------------------------------
  // Detailed TSV: one line per individual channel result
  // --------------------------------------------------------------------------
  std::ofstream detailFile(detailTSVName.c_str());
  detailFile << std::setprecision(12);

  detailFile
    << "bar\tside\tith2\tVov\tenergyBin\tstage\tmethod\t"
    << "sigma_ps\tsigmaError_ps\tmean_ps\tmeanError_ps\t"
    << "chi2\tndf\tfitSource\thistogram\n";

  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    detailFile
      << record.info.bar << '\t'
      << record.info.side << '\t'
      << record.info.ith2 << '\t'
      << record.info.Vov << '\t'
      << record.info.energyBin << '\t'
      << (record.info.phaseCorrected ? "AWCplusPhase" : "AWConly") << '\t'
      << record.info.method << '\t'
      << record.fit.sigma << '\t'
      << record.fit.sigmaError << '\t'
      << record.fit.mean << '\t'
      << record.fit.meanError << '\t'
      << record.fit.chi2 << '\t'
      << record.fit.ndf << '\t'
      << record.fit.source << '\t'
      << record.info.histName
      << '\n';
  }

  detailFile.close();


  // --------------------------------------------------------------------------
  // Group results by threshold and correction stage
  // --------------------------------------------------------------------------
  std::map<PlotKey,std::vector<ResolutionRecord>> plotGroups;

  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    const PlotKey key {
      record.info.Vov,
      record.info.ith2,
      record.info.energyBin,
      record.info.phaseCorrected
    };

    plotGroups[key].push_back(record);
  }


  // --------------------------------------------------------------------------
  // Summary TSV and plots
  // --------------------------------------------------------------------------
  std::ofstream summaryFile(summaryTSVName.c_str());
  summaryFile << std::setprecision(12);

  summaryFile
    << "ith2\tVov\tenergyBin\tstage\tside\tmethod\t"
    << "nChannels\tmeanSigma_ps\trmsSigma_ps\n";

  for(const auto& groupIt : plotGroups)
  {
    const PlotKey& key = groupIt.first;
    const auto& groupRecords = groupIt.second;

    for(const std::string side : {"L","R"})
    {
      for(const std::string method : {"Energy","LUT"})
      {
        const auto selected =
          SelectRecords(
            groupRecords,
            side,
            method
          );

        const ChannelStats stats =
          ComputeChannelStats(selected);

        summaryFile
          << key.ith2 << '\t'
          << key.Vov << '\t'
          << key.energyBin << '\t'
          << (key.phaseCorrected ? "AWCplusPhase" : "AWConly") << '\t'
          << side << '\t'
          << method << '\t'
          << stats.n << '\t'
          << stats.mean << '\t'
          << stats.rms
          << '\n';
      }
    }

    const std::string stageDir =
      std::string(plotBaseDir) +
      "/" +
      (key.phaseCorrected ? "AWC_plus_phase" : "AWC_only");

    MakeComparisonCanvas(
      groupRecords,
      key,
      stageDir,
      outputFile
    );
  }

  summaryFile.close();


  // --------------------------------------------------------------------------
  // Finalize
  // --------------------------------------------------------------------------
  outputFile->Write();
  outputFile->Close();
  delete outputFile;

  inputFile->Close();
  delete inputFile;

  std::cout
    << "\n============================================================\n"
    << "Energy vs LUT timing-resolution comparison completed\n"
    << "  matching histograms = " << infos.size() << "\n"
    << "  valid sigma values  = " << nValid << "\n"
    << "  output ROOT         = " << outputRootName << "\n"
    << "  detail TSV          = " << detailTSVName << "\n"
    << "  summary TSV         = " << summaryTSVName << "\n"
    << "  plots               = " << plotBaseDir << "\n"
    << "============================================================"
    << std::endl;
}
