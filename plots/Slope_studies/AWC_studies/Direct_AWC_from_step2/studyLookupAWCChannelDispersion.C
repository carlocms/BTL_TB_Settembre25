// ============================================================================
// studyLookupAWCChannelDispersion.C
//
// Channel-to-channel study of the AWC coefficient obtained with the LUT-slope
// method.
//
// Input profiles:
//   p1_deltaTL_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//   p1_deltaTR_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//
// Fit model:
//   DeltaT_raw [ps] = q0 + q1 * (1/S_LUT) [ns/uA]
//
// Since DeltaT is stored in ps, the physical AWC coefficient is:
//
//   AWC [uA] = q1 / 1000
//
// Main outputs:
//   - detail TSV: one row per channel / side / threshold;
//   - summary TSV: channel-to-channel dispersion at fixed threshold;
//   - ROOT file containing fit and summary objects;
//   - individual fit QA plots (optional);
//   - AWC vs channel plots;
//   - AWC distributions for all / L / R channels;
//   - AWC_R - AWC_L vs bar;
//   - summary plots vs ith2;
//   - channel x threshold heatmaps.
//
// Usage:
//   root -l
//   .L studyLookupAWCChannelDispersion.C+
//   studyLookupAWCChannelDispersion();
//
// ============================================================================

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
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


// ============================================================================
// Metadata encoded in each LUT-profile name
// ============================================================================
struct ProfileInfo
{
  std::string name;
  std::string side;

  int bar = -1;
  double Vov = 0.;
  int vth = -1;
  int energyBin = -1;
};


// ============================================================================
// Result of the linear fit:
//
//   DeltaT_raw = q0 + q1 * (1/S_LUT)
//
// q1 is stored in ps*uA/ns.
// The corresponding physical AWC coefficient is q1 / 1000 in uA.
// ============================================================================
struct FitResult
{
  bool valid = false;

  double entries = 0.;
  int goodBins = 0;

  double xmin = 0.;
  double xmax = 0.;

  double q0 = 0.;
  double q0Err = 0.;

  double q1 = 0.;
  double q1Err = 0.;

  double awc = 0.;
  double awcErr = 0.;

  double chi2 = 0.;
  double ndf = 0.;
  double chi2ndf = 0.;

  // Correlation coefficient between intercept and slope.
  double corrQ0Q1 = 0.;
};


// ============================================================================
// Complete information for one fitted channel / side / threshold
// ============================================================================
struct Record
{
  ProfileInfo info;
  FitResult fit;

  // Robust outlier diagnostic. It is only a flag:
  // flagged channels are NOT removed from the nominal statistics.
  double robustZ = 0.;
  bool robustOutlier = false;
};


// ============================================================================
// Key used to group channels at the same operating point
// ============================================================================
struct GroupKey
{
  double Vov = 0.;
  int vth = -1;
  int energyBin = -1;

  bool operator<(const GroupKey& other) const
  {
    if(Vov != other.Vov)
      return Vov < other.Vov;

    if(vth != other.vth)
      return vth < other.vth;

    return energyBin < other.energyBin;
  }
};


// ============================================================================
// Statistical summary of the AWC distribution across channels
// ============================================================================
struct Stats
{
  int n = 0;

  // Standard, unweighted channel population statistics.
  double mean = 0.;
  double rms = 0.;

  // Robust location and spread.
  double median = 0.;
  double mad = 0.;
  double robustSigma = 0.;

  // Typical fit uncertainty and approximate intrinsic channel spread.
  double meanFitErr = 0.;
  double intrinsicRMS = 0.;

  // Relative channel dispersion in percent.
  double relRMS = 0.;
  double relIntrinsicRMS = 0.;

  // Weighted common-AWC estimate.
  double weightedMean = 0.;
  double weightedMeanErr = 0.;
  double commonChi2Ndf = 0.;

  // Typical fit precision and fit quality.
  double medianRelFitErr = 0.;
  double medianChi2Ndf = 0.;
};


// ============================================================================
// Parse a LUT AWC profile name.
//
// Expected forms:
//
//   p1_deltaTL_tAveRefCor_vs_invSlopeLookup_bar08_Vov3.00_th25_energyBin01
//   p1_deltaTR_tAveRefCor_vs_invSlopeLookup_bar08_Vov3.00_th25_energyBin01
//
// ============================================================================
bool ParseName(const std::string& name, ProfileInfo& info)
{ 
  static const std::regex re(R"(^p1_deltaT([LR])_tAveRefCor_vs_invSlopeLookup_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)");
 
  std::smatch match;
  if(!std::regex_match(name,match,re))
    return false;

  info.name = name;
  info.side = match[1].str();
  info.bar = std::stoi(match[2].str());
  info.Vov = std::stod(match[3].str());
  info.vth = std::stoi(match[4].str());
  info.energyBin = std::stoi(match[5].str());

  return true;
}


// ============================================================================
// Median of a vector. The vector is passed by value intentionally because it is sorted locally.
// ============================================================================
double Median(std::vector<double> values)
{
  if(values.empty())
    return 0.;

  std::sort(values.begin(),values.end());
  const std::size_t n = values.size();

  if(n % 2)
    return values[n/2];

  return 0.5*(values[n/2-1] + values[n/2]);
}

// ============================================================================
// Select valid records, optionally restricting to one side.
// side = ""  -> all channels
// side = "L" -> left channels only
// side = "R" -> right channels only
// ============================================================================
std::vector<const Record*> Select(const std::vector<Record>& records,const std::string& side = "")
{  
  std::vector<const Record*> selected;

  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    if(!side.empty() && record.info.side != side)
      continue;

    selected.push_back(&record);
  }

  return selected;
}


// ============================================================================
// Compute the channel-to-channel AWC statistics for a selected group.
//
// Quantities:
//   - mean and RMS of the channel population;
//   - median, MAD and Gaussian-equivalent robust sigma = 1.4826*MAD;
//   - approximate intrinsic RMS after subtracting the average fit variance;
//   - weighted common-AWC estimate and chi2/ndf;
//   - median relative fit uncertainty;
//   - median profile-fit chi2/ndf.
//
// NOTE:
//   intrinsicRMS is an approximate deconvolution:
//
//     sigma_intrinsic^2 ~= sigma_observed^2 - <sigma_fit^2>
//
// ============================================================================
Stats ComputeStats(const std::vector<const Record*>& records)
{ 
  Stats stats;

  std::vector<double> values;
  std::vector<double> errors;
  std::vector<double> relativeErrors;
  std::vector<double> chi2NdfValues;

  for(const auto* record : records)
  {
    if(!record || !record->fit.valid)
      continue;

    if(!std::isfinite(record->fit.awc) || !std::isfinite(record->fit.awcErr))
    { 
      continue;
    }

    values.push_back(record->fit.awc);
    errors.push_back(record->fit.awcErr);

    if(std::abs(record->fit.awc) > 1.e-12)
    {
      relativeErrors.push_back(100.*std::abs(record->fit.awcErr/record->fit.awc));
    } 

    if(record->fit.ndf > 0. && std::isfinite(record->fit.chi2ndf))
    { 
      chi2NdfValues.push_back(record->fit.chi2ndf);
    }
  }

  stats.n = static_cast<int>(values.size());

  if(stats.n == 0)
    return stats;

  // --------------------------------------------------------------------------
  // Unweighted mean and RMS across channels
  // --------------------------------------------------------------------------
  stats.mean = std::accumulate(values.begin(),values.end(),0.) / static_cast<double>(stats.n);
  double variance = 0.;
  double meanFitVariance = 0.;

  for(std::size_t i = 0; i < values.size(); ++i)
  {
    variance +=(values[i]-stats.mean) *(values[i]-stats.mean);
    meanFitVariance += errors[i]*errors[i];
  }

  variance /= static_cast<double>(stats.n);
  meanFitVariance /= static_cast<double>(stats.n);
  stats.rms =std::sqrt(std::max(0.,variance));
  stats.meanFitErr =std::sqrt(std::max(0.,meanFitVariance));
  stats.intrinsicRMS = std::sqrt(std::max(0.,stats.rms*stats.rms - meanFitVariance));


  // --------------------------------------------------------------------------
  // Robust location and spread
  // --------------------------------------------------------------------------
  stats.median = Median(values);

  std::vector<double> absoluteDeviations;
  absoluteDeviations.reserve(values.size());

  for(const double value : values)
  {
    absoluteDeviations.push_back(std::abs(value-stats.median));
  } 

  stats.mad = Median(absoluteDeviations);
  // Gaussian-equivalent robust sigma.
  stats.robustSigma = 1.4826*stats.mad;
 

  // --------------------------------------------------------------------------
  // Relative channel dispersion
  // --------------------------------------------------------------------------
  if(std::abs(stats.mean) > 1.e-12)
  {
    stats.relRMS = 100.*stats.rms/std::abs(stats.mean);
    stats.relIntrinsicRMS = 100.*stats.intrinsicRMS/std::abs(stats.mean);
  } 


  // --------------------------------------------------------------------------
  // Weighted common-AWC hypothesis
  // --------------------------------------------------------------------------
  double sumWeights = 0.;
  double sumWeightedValues = 0.;

  for(std::size_t i = 0; i < values.size(); ++i)
  {
    if(errors[i] <= 0. || !std::isfinite(errors[i]))
      continue;

    const double weight = 1./(errors[i]*errors[i]);
    sumWeights += weight;
    sumWeightedValues += weight*values[i];
  }

  if(sumWeights > 0.)
  {
    stats.weightedMean = sumWeightedValues/sumWeights;
    stats.weightedMeanErr = 1./std::sqrt(sumWeights);
    double commonChi2 = 0.;
    int nWeighted = 0;

    for(std::size_t i = 0; i < values.size(); ++i)
    {
      if(errors[i] <= 0. || !std::isfinite(errors[i]))
        continue;

      const double pull = (values[i]-stats.weightedMean)/errors[i];
      commonChi2 += pull*pull;
      ++nWeighted;
    }

    if(nWeighted > 1)
    {
      stats.commonChi2Ndf = commonChi2/static_cast<double>(nWeighted-1);
    } 
  }


  // --------------------------------------------------------------------------
  // Typical fit precision and fit quality
  // --------------------------------------------------------------------------
  stats.medianRelFitErr = Median(relativeErrors);
  stats.medianChi2Ndf = Median(chi2NdfValues);
  return stats;
}


// ============================================================================
// Fit one LUT profile.
//
// Selection intentionally mirrors the logic used in the main analysis:
//   - at least 10 total profile entries;
//   - at least minEntriesPerBin entries in a profile bin;
//   - retain the bulk region within meanY +/- nSigmaY*RMSY;
//   - require at least minGoodBins usable bins;
//   - perform a linear fit over the selected X range.
//
// Fit:
//   DeltaT_raw = q0 + q1 * (1/S_LUT)
//
// ============================================================================
FitResult FitProfile(
    TProfile* profile,
    const ProfileInfo& info,
    const int minEntriesPerBin,
    const int minGoodBins,
    const double nSigmaY,
    TF1*& fit)
{
  FitResult result;
  fit = nullptr;

  if(!profile)
    return result;

  result.entries = profile->GetEntries();
 
  if(result.entries < 10.)
    return result;


  // Use the standard TProfile uncertainty: error on the mean.
  profile->SetErrorOption("");

  const double meanY = profile->GetMean(2);
  const double rmsY = profile->GetRMS(2);
  int firstBin = -1;
  int lastBin = -1;
  int goodBins = 0;


  // --------------------------------------------------------------------------
  // Select populated bins in the central Y region
  // --------------------------------------------------------------------------
  for(int bin = 1; bin <= profile->GetNbinsX(); ++bin)
  {
    if(profile->GetBinEntries(bin) < minEntriesPerBin)
      continue;

    const double y = profile->GetBinContent(bin);

    if(!std::isfinite(y))
      continue;

    if(rmsY > 0. && std::abs(y-meanY) > nSigmaY*rmsY)
    { 
      continue;
    }

    if(firstBin < 0)
      firstBin = bin;

    lastBin = bin;
    ++goodBins;
  }

  result.goodBins = goodBins;

  if(goodBins < minGoodBins || firstBin < 0 || lastBin < 0)
  {
    return result;
  }


  // --------------------------------------------------------------------------
  // Define fit range from first to last accepted profile bin
  // --------------------------------------------------------------------------
  result.xmin = profile->GetXaxis()->GetBinLowEdge(firstBin);
  result.xmax = profile->GetXaxis()->GetBinUpEdge(lastBin);
 
  if(!(result.xmax > result.xmin))
    return result;


  // --------------------------------------------------------------------------
  // Linear fit
  // --------------------------------------------------------------------------
  fit = new TF1(Form("f_AWClookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.bar,info.side.c_str(),info.Vov,info.vth,info.energyBin),"pol1",result.xmin,result.xmax);
         
  TFitResultPtr fitResult =profile->Fit(fit,"QRSN");
 
  if(static_cast<int>(fitResult) != 0)
  {
    delete fit;
    fit = nullptr;
    return result;
  }


  // --------------------------------------------------------------------------
  // Store fit parameters and convert q1 -> AWC
  // --------------------------------------------------------------------------
  result.q0 = fit->GetParameter(0);
  result.q0Err = fit->GetParError(0);
  result.q1 = fit->GetParameter(1);
  result.q1Err = fit->GetParError(1);
 
  // q1: ps*uA/ns  ->  AWC: uA
  result.awc = result.q1/1000.;
  result.awcErr = result.q1Err/1000.;
  result.chi2 = fit->GetChisquare();
  result.ndf = fit->GetNDF();
 
  if(result.ndf > 0.)
  {
    result.chi2ndf = result.chi2/result.ndf;
  } 

  if(fitResult.Get())
  {
    result.corrQ0Q1 = fitResult->Correlation(0,1);
  } 


  // --------------------------------------------------------------------------
  // Final validity check
  // --------------------------------------------------------------------------
  result.valid = std::isfinite(result.q0) && std::isfinite(result.q0Err) && std::isfinite(result.q1) && std::isfinite(result.q1Err) && std::isfinite(result.awc) && std::isfinite(result.awcErr);
      
  return result;
}


// ============================================================================
// Save QA plot for an individual channel fit.
//
// Top pad:
//   LUT profile + linear fit.
//
// Bottom pad:
//   residuals = data - fit.
//
// ============================================================================
void SaveFitQA(
    TProfile* profile,
    TF1* fit,
    const ProfileInfo& info,
    const FitResult& result,
    const std::string& dir,
    const int minEntriesPerBin)
{
  if(!profile || !fit || !result.valid)
    return;

  gSystem->mkdir(dir.c_str(),true);


  // --------------------------------------------------------------------------
  // Canvas and pads
  // --------------------------------------------------------------------------
  TCanvas* canvas = new TCanvas(Form("c_AWCfit_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",info.bar,info.side.c_str(),info.Vov,info.vth,info.energyBin),"",950,820);
        
  TPad* top = new TPad("top","",0.,0.30,1.,1.);
  TPad* bottom = new TPad("bottom","",0.,0.,1.,0.30);
 
  top->SetBottomMargin(0.03);
  top->SetLeftMargin(0.13);
  top->SetGrid();

  bottom->SetTopMargin(0.03);
  bottom->SetBottomMargin(0.34);
  bottom->SetLeftMargin(0.13);
  bottom->SetGrid();

  top->Draw();
  bottom->Draw();


  // --------------------------------------------------------------------------
  // Top pad: profile and linear fit
  // --------------------------------------------------------------------------
  top->cd();

  profile->SetMarkerStyle(20);
  profile->SetMarkerSize(0.70);
  profile->SetMarkerColor(kBlack);
  profile->SetLineColor(kBlack);

  profile->GetXaxis()->SetRangeUser(result.xmin,result.xmax );
  profile->GetYaxis()->SetTitle("#DeltaT_{raw} [ps]");
  profile->Draw("E");

  profile->GetXaxis()->SetLabelSize(0.);
  profile->GetXaxis()->SetTitleSize(0.);

  fit->SetLineColor(kRed+1);
  fit->SetLineWidth(3);
  fit->Draw("same");


  // Fit information
  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);

  latex.DrawLatex(0.16,0.89,Form("bar %02d %s, i_{th2}=%d DAC, V_{ov}=%.2f V",info.bar,info.side.c_str(),info.vth,info.Vov));
    
  latex.DrawLatex(
    0.16,
    0.83,
    Form(
      "AWC = %.4f #pm %.4f #muA",
      result.awc,
      result.awcErr
    )
  );

  latex.DrawLatex(
    0.16,
    0.77,
    Form(
      "q_{1} = %.1f #pm %.1f ps #upoint #muA/ns",result.q1,result.q1Err));

  latex.DrawLatex(0.16,0.71,Form("#chi^{2}/ndf = %.2f, good bins = %d",result.chi2ndf,result.goodBins));
   

  // --------------------------------------------------------------------------
  // Bottom pad: residuals
  // --------------------------------------------------------------------------
  bottom->cd();

  TGraphErrors* residualGraph =
    new TGraphErrors();

  int point = 0;

  for(int bin = 1; bin <= profile->GetNbinsX(); ++bin)
  {
    if(profile->GetBinEntries(bin) < minEntriesPerBin)
      continue;

    const double x =
      profile->GetXaxis()->GetBinCenter(bin);

    if(x < result.xmin || x > result.xmax)
      continue;

    const double y =
      profile->GetBinContent(bin);

    const double ey =
      profile->GetBinError(bin);

    if(!std::isfinite(y) ||
       !std::isfinite(ey) ||
       ey <= 0.)
    {
      continue;
    }

    residualGraph->SetPoint(
      point,
      x,
      y-fit->Eval(x)
    );

    residualGraph->SetPointError(
      point,
      0.,
      ey
    );

    ++point;
  }

  residualGraph->SetMarkerStyle(20);
  residualGraph->SetMarkerSize(0.65);

  residualGraph->SetTitle(
    ";1/S_{LUT} [ns/#muA];Data-fit [ps]"
  );

  residualGraph->Draw("AP");

  residualGraph->GetXaxis()->SetTitleSize(0.12);
  residualGraph->GetXaxis()->SetLabelSize(0.10);

  residualGraph->GetYaxis()->SetTitleSize(0.10);
  residualGraph->GetYaxis()->SetLabelSize(0.085);
  residualGraph->GetYaxis()->SetTitleOffset(0.55);

  TLine* zeroLine =
    new TLine(
      result.xmin,
      0.,
      result.xmax,
      0.
    );

  zeroLine->SetLineStyle(2);
  zeroLine->Draw("same");


  // --------------------------------------------------------------------------
  // Save
  // --------------------------------------------------------------------------
  canvas->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvas->GetName()
    )
  );

  canvas->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvas->GetName()
    )
  );


  // --------------------------------------------------------------------------
  // Cleanup
  // --------------------------------------------------------------------------
  delete zeroLine;
  delete residualGraph;
  delete top;
  delete bottom;
  delete canvas;
}


// ============================================================================
// Determine a convenient dynamic Y range for AWC-vs-channel plots
// ============================================================================
std::pair<double,double> YRange(
    const std::vector<const Record*>& records)
{
  double ymin =
    std::numeric_limits<double>::max();

  double ymax =
    -std::numeric_limits<double>::max();

  for(const auto* record : records)
  {
    ymin =
      std::min(
        ymin,
        record->fit.awc-record->fit.awcErr
      );

    ymax =
      std::max(
        ymax,
        record->fit.awc+record->fit.awcErr
      );
  }

  if(!(ymax > ymin))
    return {-1.,1.};

  const double width =
    ymax-ymin;

  return {
    ymin-0.20*width,
    ymax+0.20*width
  };
}


// ============================================================================
// Produce all plots associated with one fixed threshold.
//
// Plots:
//   1. AWC vs DUT channel;
//   2. AWC distribution for all / L / R channels;
//   3. AWC_R - AWC_L vs bar.
//
// ============================================================================
void PlotThreshold(
    const std::vector<Record>& records,
    const GroupKey& key,
    const std::string& dir,
    TFile* out)
{
  gSystem->mkdir(dir.c_str(),true);

  const auto all =
    Select(records);

  const auto left =
    Select(records,"L");

  const auto right =
    Select(records,"R");

  if(all.empty())
    return;

  const Stats stats =
    ComputeStats(all);

  const Stats statsL =
    ComputeStats(left);

  const Stats statsR =
    ComputeStats(right);

  const auto yRange =
    YRange(all);


  // ==========================================================================
  // 1. AWC vs channel
  // ==========================================================================
  TGraphErrors* graphL =
    new TGraphErrors();

  TGraphErrors* graphR =
    new TGraphErrors();

  int pointL = 0;
  int pointR = 0;

  for(const auto* record : all)
  {
    const int channel =
      2*record->info.bar +
      (record->info.side == "R");

    TGraphErrors* graph =
      (record->info.side == "L") ?
      graphL :
      graphR;

    int& point =
      (record->info.side == "L") ?
      pointL :
      pointR;

    graph->SetPoint(
      point,
      channel,
      record->fit.awc
    );

    graph->SetPointError(
      point,
      0.,
      record->fit.awcErr
    );

    ++point;
  }

  graphL->SetName(
    Form(
      "g_AWC_L_th%02d_Vov%.2f_energyBin%02d",
      key.vth,
      key.Vov,
      key.energyBin
    )
  );

  graphR->SetName(
    Form(
      "g_AWC_R_th%02d_Vov%.2f_energyBin%02d",
      key.vth,
      key.Vov,
      key.energyBin
    )
  );

  graphL->SetMarkerStyle(20);
  graphL->SetMarkerColor(kBlue+1);
  graphL->SetLineColor(kBlue+1);

  graphR->SetMarkerStyle(21);
  graphR->SetMarkerColor(kRed+1);
  graphR->SetLineColor(kRed+1);


  TH1D* frame =
    new TH1D(
      Form(
        "frame_AWC_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      ),
      ";DUT channel;AWC [#muA]",
      32,
      -0.5,
      31.5
    );

  for(int bar = 0; bar < 16; ++bar)
  {
    frame->GetXaxis()->SetBinLabel(
      2*bar+1,
      Form("%02dL",bar)
    );

    frame->GetXaxis()->SetBinLabel(
      2*bar+2,
      Form("%02dR",bar)
    );
  }

  frame->SetMinimum(yRange.first);
  frame->SetMaximum(yRange.second);
  frame->SetStats(0);


  TCanvas* canvasChannels =
    new TCanvas(
      Form(
        "c_AWC_vs_channel_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      ),
      "",
      1250,
      650
    );

  canvasChannels->SetBottomMargin(0.17);
  canvasChannels->SetLeftMargin(0.10);
  canvasChannels->SetGridy();

  frame->Draw("AXIS");
  frame->GetXaxis()->LabelsOption("v");

  graphL->Draw("P SAME");
  graphR->Draw("P SAME");


  // Mean AWC across all channels.
  TLine* meanLine =
    new TLine(
      -0.5,
      stats.mean,
      31.5,
      stats.mean
    );

  meanLine->SetLineStyle(2);
  meanLine->SetLineWidth(2);
  meanLine->Draw("same");


  TLegend* legendChannels =
    new TLegend(
      0.72,
      0.72,
      0.91,
      0.89
    );

  legendChannels->SetBorderSize(0);
  legendChannels->SetFillStyle(0);

  legendChannels->AddEntry(
    graphL,
    "L Channels",
    "pe"
  );

  legendChannels->AddEntry(
    graphR,
    "R Channels",
    "pe"
  );

  legendChannels->AddEntry(
    meanLine,
    "all-channel mean",
    "l"
  );

  legendChannels->Draw();


  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.035);

  latex.DrawLatex(
    0.12,
    0.86,
    Form(
      "i_{th2}=%d DAC, V_{ov}=%.2f V",
      key.vth,
      key.Vov
    )
  );

  latex.DrawLatex(
    0.12,
    0.80,
    Form(
      "mean=%.4f #muA, RMS=%.4f #muA (%.1f%%)",
      stats.mean,
      stats.rms,
      stats.relRMS
    )
  );
/*
  latex.DrawLatex(
    0.12,
    0.80,
    Form(
      "intrinsic RMS #approx %.4f #muA (%.1f%%), N=%d",
      stats.intrinsicRMS,
      stats.relIntrinsicRMS,
      stats.n
    )
  );
*/
  canvasChannels->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasChannels->GetName()
    )
  );

  canvasChannels->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasChannels->GetName()
    )
  );


  // ==========================================================================
  // 2. Distribution of AWC values: all / L / R
  // ==========================================================================
  double xmin = std::numeric_limits<double>::max();
  double xmax = -std::numeric_limits<double>::max();
 
  for(const auto* record : all)
  {
    xmin = std::min(xmin,record->fit.awc);
    xmax = std::max(xmax,record->fit.awc);
  } 

  if(!(xmax > xmin))
  {
    xmin -= 1.;
    xmax += 1.;
  }
  else
  {
    const double width = xmax-xmin;
    xmin -= 0.20*width;
    xmax += 0.20*width;
  }

  const int nBins = std::max(10,std::min(24,static_cast<int>(all.size())));
 
  TH1D* histAll =
    new TH1D(
      Form(
        "h_AWC_all_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xmin,
      xmax
    );

  TH1D* histL =
    new TH1D(
      Form(
        "h_AWC_L_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xmin,
      xmax
    );

  TH1D* histR =
    new TH1D(
      Form(
        "h_AWC_R_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xmin,
      xmax
    );


  for(const auto* record : all)
    histAll->Fill(record->fit.awc);

  for(const auto* record : left)
    histL->Fill(record->fit.awc);

  for(const auto* record : right)
    histR->Fill(record->fit.awc);


  histAll->SetLineColor(kBlack);
  histL->SetLineColor(kBlue+1);
  histR->SetLineColor(kRed+1);

  histAll->SetLineWidth(2);
  histL->SetLineWidth(2);
  histR->SetLineWidth(2);
  histAll->SetLineStyle(2);

  TCanvas* canvasDistribution = new TCanvas(Form( "c_AWC_distribution_th%02d_Vov%.2f_energyBin%02d",key.vth,key.Vov,key.energyBin),"",900,700);

  canvasDistribution->SetLeftMargin(0.13);
  histAll->SetMaximum(1.35 *std::max({histAll->GetMaximum(),histL->GetMaximum(),histR->GetMaximum()}));
 
  histL->Draw("HIST");
  histR->Draw("HIST SAME");
  histAll->Draw("HIST SAME");

/*
  // Optional Gaussian description of the all-channel distribution.
  TF1* gaus = nullptr;

  if(all.size() >= 8 && stats.rms > 0.)
  {
    const double fitMin =std::max(xmin,stats.mean-2.*stats.rms);
    const double fitMax = std::min(xmax,stats.mean+2.*stats.rms);
 
    if(fitMax > fitMin)
    {
      gaus =
        new TF1(
          Form(
            "f_AWCgaus_th%02d_Vov%.2f_energyBin%02d",
            key.vth,
            key.Vov,
            key.energyBin),"gaus",fitMin,fitMax);

      gaus->SetParameters(
        histAll->GetMaximum(),
        stats.mean,
        stats.rms
      );

      histAll->Fit(
        gaus,
        "QRSN"
      );

      gaus->SetLineColor(kGreen+2);
      gaus->Draw("same");
    }
  }

*/


  TLegend* legendDistribution = new TLegend(0.66,0.67,0.91,0.85);
  legendDistribution->SetBorderSize(0);
  legendDistribution->SetFillStyle(0);
  legendDistribution->AddEntry(histAll,"all","l");
  legendDistribution->AddEntry(histL,"L","l");
  legendDistribution->AddEntry(histR,"R","l");
/*
  if(gaus)
  {
    legendDistribution->AddEntry(
      gaus,
      "Gaussian (all)",
      "l"
    );
  }
*/
  legendDistribution->Draw();
  latex.DrawLatex(0.16,0.85,Form("i_{th2}=%d DAC",key.vth));
  latex.DrawLatex(0.16,0.80,Form("mean=%.4f #muA, RMS=%.1f%%", stats.mean,stats.relRMS));
  
  /*
  latex.DrawLatex(
    0.16,
    0.85,
    Form(
      "median=%.4f #muA, 1.4826 MAD=%.4f #muA",
      stats.median,
      stats.robustSigma
    )
  );
*/
  canvasDistribution->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasDistribution->GetName()
    )
  );

  canvasDistribution->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasDistribution->GetName()
    )
  );


  // ==========================================================================
  // 3. Difference AWC_R - AWC_L for the two sides of each bar
  // ==========================================================================
  std::map<int,const Record*> leftMap;
  std::map<int,const Record*> rightMap;

  for(const auto* record : all)
  {
    if(record->info.side == "L")
      leftMap[record->info.bar] = record;
    else
      rightMap[record->info.bar] = record;
  }


  TGraphErrors* differenceGraph =
    new TGraphErrors();

  int differencePoint = 0;

  for(int bar = 0; bar < 16; ++bar)
  {
    if(!leftMap.count(bar) ||
       !rightMap.count(bar))
    {
      continue;
    }

    const double difference =
      rightMap[bar]->fit.awc -
      leftMap[bar]->fit.awc;

    const double differenceError =
      std::hypot(
        rightMap[bar]->fit.awcErr,
        leftMap[bar]->fit.awcErr
      );

    differenceGraph->SetPoint(
      differencePoint,
      bar,
      difference
    );

    differenceGraph->SetPointError(
      differencePoint,
      0.,
      differenceError
    );

    ++differencePoint;
  }


  TCanvas* canvasDifference = nullptr;
  TLine* zeroLine = nullptr;

  if(differencePoint > 0)
  {
    differenceGraph->SetName(
      Form(
        "g_AWC_RminusL_th%02d_Vov%.2f_energyBin%02d",
        key.vth,
        key.Vov,
        key.energyBin
      )
    );

    differenceGraph->SetMarkerStyle(20);

    differenceGraph->SetTitle(
      ";bar index;AWC_{R}-AWC_{L} [#muA]"
    );

    canvasDifference =
      new TCanvas(
        Form(
          "c_AWC_RminusL_th%02d_Vov%.2f_energyBin%02d",
          key.vth,
          key.Vov,
          key.energyBin
        ),
        "",
        900,
        650
      );

    canvasDifference->SetGridy();

    differenceGraph->Draw("AP");

    differenceGraph->GetXaxis()->SetLimits(
      -0.5,
      15.5
    );

    zeroLine =
      new TLine(
        -0.5,
        0.,
        15.5,
        0.
      );

    zeroLine->SetLineStyle(2);
    zeroLine->Draw("same");


    latex.DrawLatex(
      0.16,
      0.91,
      Form(
        "#LT AWC_{R}#GT-#LT AWC_{L}#GT = %.4f #muA",
        statsR.mean-statsL.mean
      )
    );

    canvasDifference->SaveAs(
      Form(
        "%s/%s.png",
        dir.c_str(),
        canvasDifference->GetName()
      )
    );

    canvasDifference->SaveAs(
      Form(
        "%s/%s.pdf",
        dir.c_str(),
        canvasDifference->GetName()
      )
    );
  }


  // ==========================================================================
  // Write objects to ROOT output
  // ==========================================================================
  if(out)
  {
    out->cd();

    graphL->Write();
    graphR->Write();

    histAll->Write();
    histL->Write();
    histR->Write();

    //if(gaus)
    //  gaus->Write();

    if(differencePoint > 0)
      differenceGraph->Write();

    canvasChannels->Write();
    canvasDistribution->Write();

    if(canvasDifference)
      canvasDifference->Write();
  }


  // ==========================================================================
  // Cleanup
  // ==========================================================================
  delete zeroLine;
  delete canvasDifference;
  delete differenceGraph;

  //delete gaus;
  delete legendDistribution;
  delete canvasDistribution;

  delete histAll;
  delete histL;
  delete histR;

  delete legendChannels;
  delete meanLine;
  delete canvasChannels;

  delete frame;
  delete graphL;
  delete graphR;
}


// ============================================================================
// Produce summary plots vs ith2 for a fixed (Vov, energyBin).
//
// Summary quantities:
//   - mean AWC for all / L / R channels;
//   - relative RMS, intrinsic RMS and robust spread;
//   - median relative statistical error on AWC;
//   - fit-quality and common-AWC chi2/ndf;
//   - AWC heatmap: channel x threshold;
//   - relative-deviation heatmap: channel x threshold.
//
// ============================================================================
void PlotSummary(
    const std::map<int,std::vector<Record>>& byTh,
    const double Vov,
    const int energyBin,
    const std::string& dir,
    TFile* out)
{
  gSystem->mkdir(dir.c_str(),true);


  // ==========================================================================
  // Build summary graphs
  // ==========================================================================
  TGraphErrors* graphAll =
    new TGraphErrors();

  TGraphErrors* graphL =
    new TGraphErrors();

  TGraphErrors* graphR =
    new TGraphErrors();

  TGraph* graphRelRMS =
    new TGraph();

  TGraph* graphRelIntrinsicRMS =
    new TGraph();

  TGraph* graphRobustSpread =
    new TGraph();

  TGraph* graphFitError =
    new TGraph();

  TGraph* graphMedianChi2 =
    new TGraph();

  TGraph* graphCommonChi2 =
    new TGraph();


  int pointAll = 0;
  int pointL = 0;
  int pointR = 0;

  std::vector<int> thresholds;


  for(const auto& thresholdIt : byTh)
  {
    const int threshold =
      thresholdIt.first;

    const auto all =
      Select(thresholdIt.second);

    const auto left =
      Select(thresholdIt.second,"L");

    const auto right =
      Select(thresholdIt.second,"R");

    const Stats statsAll =
      ComputeStats(all);

    const Stats statsL =
      ComputeStats(left);

    const Stats statsR =
      ComputeStats(right);

    thresholds.push_back(threshold);


    // ------------------------------------------------------------------------
    // All channels
    // ------------------------------------------------------------------------
    if(statsAll.n > 0)
    {
      graphAll->SetPoint(
        pointAll,
        threshold,
        statsAll.mean
      );

      // Error bar intentionally represents the channel population RMS.
      graphAll->SetPointError(
        pointAll,
        0.,
        statsAll.rms
      );

      graphRelRMS->SetPoint(
        pointAll,
        threshold,
        statsAll.relRMS
      );

      graphRelIntrinsicRMS->SetPoint(
        pointAll,
        threshold,
        statsAll.relIntrinsicRMS
      );

      const double relativeRobustSpread =
        (std::abs(statsAll.median) > 1.e-12) ?
        100.*statsAll.robustSigma/std::abs(statsAll.median) :
        0.;

      graphRobustSpread->SetPoint(
        pointAll,
        threshold,
        relativeRobustSpread
      );

      graphFitError->SetPoint(
        pointAll,
        threshold,
        statsAll.medianRelFitErr
      );

      graphMedianChi2->SetPoint(
        pointAll,
        threshold,
        statsAll.medianChi2Ndf
      );

      graphCommonChi2->SetPoint(
        pointAll,
        threshold,
        statsAll.commonChi2Ndf
      );

      ++pointAll;
    }


    // ------------------------------------------------------------------------
    // Left channels
    // ------------------------------------------------------------------------
    if(statsL.n > 0)
    {
      graphL->SetPoint(pointL,threshold,statsL.mean);
      graphL->SetPointError(pointL,0.,statsL.rms);
      ++pointL;
    }


    // ------------------------------------------------------------------------
    // Right channels
    // ------------------------------------------------------------------------
    if(statsR.n > 0)
    {
      graphR->SetPoint(pointR,threshold,statsR.mean);
      graphR->SetPointError(pointR,0.,statsR.rms);
      ++pointR;
    }
  }


  // ==========================================================================
  // 1. Mean AWC vs ith2
  // ==========================================================================
  graphAll->SetName(Form("g_meanAWC_all_Vov%.2f_energyBin%02d",Vov,energyBin));
  graphL->SetName(Form("g_meanAWC_L_Vov%.2f_energyBin%02d",Vov,energyBin));
  graphR->SetName(Form("g_meanAWC_R_Vov%.2f_energyBin%02d",Vov,energyBin));
  
  graphAll->SetMarkerStyle(20);
  graphAll->SetLineColor(kBlack);
  graphAll->SetMarkerColor(kBlack);

  graphL->SetMarkerStyle(21);
  graphL->SetLineColor(kBlue+1);
  graphL->SetMarkerColor(kBlue+1);

  graphR->SetMarkerStyle(22);
  graphR->SetLineColor(kRed+1);
  graphR->SetMarkerColor(kRed+1);

  TCanvas* canvasMean = new TCanvas(Form("c_meanAWC_vs_ith2_Vov%.2f_energyBin%02d",Vov,energyBin),"",900,700);
  canvasMean->SetGrid();
  graphAll->SetTitle(";i_{th2} [DAC];Mean AWC [#muA]");
 
  graphAll->Draw("APL");
  graphL->Draw("PL SAME");
  graphR->Draw("PL SAME");

  TLegend* legendMean = new TLegend(0.5,0.70,0.80,0.88);
  legendMean->SetBorderSize(0);
  legendMean->SetFillStyle(0);
  legendMean->AddEntry(graphAll,"all (error=channel RMS)","pl");
  legendMean->AddEntry(graphL,"L","pl");
  legendMean->AddEntry(graphR,"R","pl");
  legendMean->Draw();

  canvasMean->SaveAs(Form("%s/%s.png",dir.c_str(),canvasMean->GetName()));
  canvasMean->SaveAs(Form("%s/%s.pdf",dir.c_str(),canvasMean->GetName()));   

  // ==========================================================================
  // 2. Relative channel-to-channel spread vs ith2
  // ==========================================================================
  graphRelRMS->SetName(Form("g_AWC_relRMS_Vov%.2f_energyBin%02d",Vov,energyBin));
  graphRelIntrinsicRMS->SetName(Form("g_AWC_relIntrinsicRMS_Vov%.2f_energyBin%02d",Vov,energyBin));
  graphRobustSpread->SetName(Form("g_AWC_relRobustSigma_Vov%.2f_energyBin%02d",Vov,energyBin));
  
  graphRelRMS->SetMarkerStyle(20);
  graphRelRMS->SetLineColor(kBlack);
  graphRelRMS->SetMarkerColor(kBlack);

  graphRelIntrinsicRMS->SetMarkerStyle(21);
  graphRelIntrinsicRMS->SetLineColor(kBlue+1);
  graphRelIntrinsicRMS->SetMarkerColor(kBlue+1);

  graphRobustSpread->SetMarkerStyle(22);
  graphRobustSpread->SetLineColor(kRed+1);
  graphRobustSpread->SetMarkerColor(kRed+1);


  TCanvas* canvasSpread =
    new TCanvas(
      Form(
        "c_AWC_relativeSpread_vs_ith2_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      "",
      900,
      700
    );

  canvasSpread->SetGrid();

  graphRelRMS->SetTitle(
    ";i_{th2} [DAC];Channel-to-channel AWC spread [%]"
  );

  graphRelRMS->Draw("APL");
  //graphRelIntrinsicRMS->Draw("PL SAME");
  //graphRobustSpread->Draw("PL SAME");


  TLegend* legendSpread =
    new TLegend(
      0.58,
      0.69,
      0.90,
      0.88
    );

  legendSpread->SetBorderSize(0);
  legendSpread->SetFillStyle(0);

  legendSpread->AddEntry(
    graphRelRMS,
    "RMS / |mean|",
    "pl"
  );

  //legendSpread->AddEntry(graphRelIntrinsicRMS,"intrinsic RMS / |mean|","pl");
  //legendSpread->AddEntry(graphRobustSpread,"1.4826 MAD / |median|","pl");
   
  legendSpread->Draw();


  canvasSpread->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasSpread->GetName()
    )
  );

  canvasSpread->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasSpread->GetName()
    )
  );


  // ==========================================================================
  // 3. Median relative statistical uncertainty on AWC vs ith2
  // ==========================================================================
  graphFitError->SetName(
    Form(
      "g_AWC_medianRelFitErr_Vov%.2f_energyBin%02d",
      Vov,
      energyBin
    )
  );

  graphFitError->SetMarkerStyle(20);


  TCanvas* canvasFitPrecision =
    new TCanvas(
      Form(
        "c_AWC_fitPrecision_vs_ith2_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      "",
      900,
      700
    );

  canvasFitPrecision->SetGrid();

  graphFitError->SetTitle(
    ";i_{th2} [DAC];Median #sigma_{AWC}/|AWC| [%]"
  );

  graphFitError->Draw("APL");


  canvasFitPrecision->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasFitPrecision->GetName()
    )
  );

  canvasFitPrecision->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasFitPrecision->GetName()
    )
  );


  // ==========================================================================
  // 4. Fit-quality and common-AWC consistency vs ith2
  // ==========================================================================
  graphMedianChi2->SetName(
    Form(
      "g_AWC_medianProfileChi2Ndf_Vov%.2f_energyBin%02d",
      Vov,
      energyBin
    )
  );

  graphCommonChi2->SetName(
    Form(
      "g_AWC_commonChi2Ndf_Vov%.2f_energyBin%02d",
      Vov,
      energyBin
    )
  );

  graphMedianChi2->SetMarkerStyle(20);
  graphMedianChi2->SetLineColor(kBlack);
  graphMedianChi2->SetMarkerColor(kBlack);

  graphCommonChi2->SetMarkerStyle(21);
  graphCommonChi2->SetLineColor(kBlue+1);
  graphCommonChi2->SetMarkerColor(kBlue+1);


  TCanvas* canvasFitQuality =
    new TCanvas(
      Form(
        "c_AWC_fitQuality_vs_ith2_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      "",
      900,
      700
    );

  canvasFitQuality->SetGrid();

  graphMedianChi2->SetTitle(
    ";i_{th2} [DAC];#chi^{2}/ndf"
  );

  graphMedianChi2->Draw("APL");
  graphCommonChi2->Draw("PL SAME");


  TLegend* legendFitQuality =
    new TLegend(
      0.54,
      0.72,
      0.90,
      0.88
    );

  legendFitQuality->SetBorderSize(0);
  legendFitQuality->SetFillStyle(0);

  legendFitQuality->AddEntry(
    graphMedianChi2,
    "median profile-fit #chi^{2}/ndf",
    "pl"
  );

  legendFitQuality->AddEntry(
    graphCommonChi2,
    "common-AWC hypothesis #chi^{2}/ndf",
    "pl"
  );

  legendFitQuality->Draw();


  canvasFitQuality->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasFitQuality->GetName()
    )
  );

  canvasFitQuality->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasFitQuality->GetName()
    )
  );


  // ==========================================================================
  // 5. Heatmaps: 32 channels x thresholds
  // ==========================================================================
  const int nThresholds =
    static_cast<int>(thresholds.size());


  TH2D* heatmapAWC =
    new TH2D(
      Form(
        "h2_AWC_channel_vs_ith2_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      ";DUT channel;i_{th2};AWC [#muA]",
      32,
      -0.5,
      31.5,
      nThresholds,
      -0.5,
      nThresholds-0.5
    );

  TH2D* heatmapRelativeDeviation =
    new TH2D(
      Form(
        "h2_AWC_relDeviation_channel_vs_ith2_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      ";DUT channel;i_{th2};(AWC-mean_{th})/mean_{th} [%]",
      32,
      -0.5,
      31.5,
      nThresholds,
      -0.5,
      nThresholds-0.5
    );


  // Channel labels: 00L, 00R, ..., 15L, 15R.
  for(int bar = 0; bar < 16; ++bar)
  {
    heatmapAWC->GetXaxis()->SetBinLabel(
      2*bar+1,
      Form("%02dL",bar)
    );

    heatmapAWC->GetXaxis()->SetBinLabel(
      2*bar+2,
      Form("%02dR",bar)
    );

    heatmapRelativeDeviation->GetXaxis()->SetBinLabel(
      2*bar+1,
      Form("%02dL",bar)
    );

    heatmapRelativeDeviation->GetXaxis()->SetBinLabel(
      2*bar+2,
      Form("%02dR",bar)
    );
  }


  int thresholdBin = 0;

  for(const auto& thresholdIt : byTh)
  {
    ++thresholdBin;

    heatmapAWC->GetYaxis()->SetBinLabel(
      thresholdBin,
      Form("%d",thresholdIt.first)
    );

    heatmapRelativeDeviation->GetYaxis()->SetBinLabel(
      thresholdBin,
      Form("%d",thresholdIt.first)
    );


    const auto selected =
      Select(thresholdIt.second);

    const Stats stats =
      ComputeStats(selected);


    for(const auto* record : selected)
    {
      const int channel =
        2*record->info.bar +
        (record->info.side == "R");

      heatmapAWC->SetBinContent(
        channel+1,
        thresholdBin,
        record->fit.awc
      );

      if(std::abs(stats.mean) > 1.e-12)
      {
        heatmapRelativeDeviation->SetBinContent(
          channel+1,
          thresholdBin,
          100.*(record->fit.awc-stats.mean)/stats.mean
        );
      }
    }
  }


  // --------------------------------------------------------------------------
  // Absolute AWC heatmap
  // --------------------------------------------------------------------------
  gStyle->SetPaintTextFormat(".2f");

  TCanvas* canvasHeatmap =
    new TCanvas(
      Form(
        "c_AWC_heatmap_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      "",
      1400,
      700
    );

  canvasHeatmap->SetRightMargin(0.16);
  canvasHeatmap->SetBottomMargin(0.18);

  heatmapAWC->GetXaxis()->LabelsOption("v");
  heatmapAWC->Draw("COLZ TEXT");

  canvasHeatmap->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasHeatmap->GetName()
    )
  );

  canvasHeatmap->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasHeatmap->GetName()
    )
  );


  // --------------------------------------------------------------------------
  // Relative channel deviation heatmap
  // --------------------------------------------------------------------------
  TCanvas* canvasRelativeHeatmap =
    new TCanvas(
      Form(
        "c_AWC_relDeviation_heatmap_Vov%.2f_energyBin%02d",
        Vov,
        energyBin
      ),
      "",
      1400,
      700
    );

  canvasRelativeHeatmap->SetRightMargin(0.16);
  canvasRelativeHeatmap->SetBottomMargin(0.18);

  heatmapRelativeDeviation->GetXaxis()->LabelsOption("v");
  heatmapRelativeDeviation->Draw("COLZ TEXT");

  canvasRelativeHeatmap->SaveAs(
    Form(
      "%s/%s.png",
      dir.c_str(),
      canvasRelativeHeatmap->GetName()
    )
  );

  canvasRelativeHeatmap->SaveAs(
    Form(
      "%s/%s.pdf",
      dir.c_str(),
      canvasRelativeHeatmap->GetName()
    )
  );


  // ==========================================================================
  // Write summary objects
  // ==========================================================================
  if(out)
  {
    out->cd();

    graphAll->Write();
    graphL->Write();
    graphR->Write();

    graphRelRMS->Write();
    graphRelIntrinsicRMS->Write();
    graphRobustSpread->Write();

    graphFitError->Write();
    graphMedianChi2->Write();
    graphCommonChi2->Write();

    heatmapAWC->Write();
    heatmapRelativeDeviation->Write();

    canvasMean->Write();
    canvasSpread->Write();
    canvasFitPrecision->Write();
    canvasFitQuality->Write();
    canvasHeatmap->Write();
    canvasRelativeHeatmap->Write();
  }


  // ==========================================================================
  // Cleanup
  // ==========================================================================
  delete canvasRelativeHeatmap;
  delete canvasHeatmap;

  delete heatmapRelativeDeviation;
  delete heatmapAWC;

  delete legendFitQuality;
  delete canvasFitQuality;

  delete canvasFitPrecision;

  delete legendSpread;
  delete canvasSpread;

  delete legendMean;
  delete canvasMean;

  delete graphCommonChi2;
  delete graphMedianChi2;
  delete graphFitError;

  delete graphRobustSpread;
  delete graphRelIntrinsicRMS;
  delete graphRelRMS;

  delete graphR;
  delete graphL;
  delete graphAll;
}


// ============================================================================
// MAIN
// ============================================================================
void studyLookupAWCChannelDispersion(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const char* outputBaseDir =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_channelStudy",
    const char* plotBaseDir =
      "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_channelStudy",
    const int minEntriesPerBin = 5,
    const int minGoodBins = 3,
    const double outlierNSigmaY = 2.0,
    const bool saveIndividualFits = true)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);


  // ==========================================================================
  // Output paths
  // ==========================================================================
  gSystem->mkdir(outputBaseDir,true);
  gSystem->mkdir(plotBaseDir,true);

  const std::string detailName =
    std::string(outputBaseDir) +
    "/lookupAWC_channelFitResults.tsv";

  const std::string summaryName =
    std::string(outputBaseDir) +
    "/lookupAWC_channelDispersionSummary.tsv";

  const std::string rootName =
    std::string(outputBaseDir) +
    "/lookupAWC_channelStudy.root";


  std::cout
    << "[INFO] Input file:   "
    << inputFileName
    << "\n[INFO] Detail TSV:   "
    << detailName
    << "\n[INFO] Summary TSV:  "
    << summaryName
    << "\n[INFO] ROOT output:  "
    << rootName
    << "\n[INFO] Plot dir:     "
    << plotBaseDir
    << std::endl;


  // ==========================================================================
  // Open input ROOT file
  // ==========================================================================
  TFile* inputFile =
    TFile::Open(
      inputFileName,
      "READ"
    );

  if(!inputFile || inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open "
      << inputFileName
      << std::endl;

    return;
  }


  // ==========================================================================
  // Find all unique LUT AWC profiles
  //
  // The input analysis file can contain several ROOT cycles of the same
  // object because it is written in UPDATE mode. We keep each nominal name
  // only once; inputFile->Get(name) subsequently retrieves the latest cycle.
  // ==========================================================================
  std::vector<ProfileInfo> profileInfos;
  std::set<std::string> seenNames;

  TIter next(inputFile->GetListOfKeys());
  TObject* object = nullptr;

  while((object = next()))
  {
    const std::string name =
      object->GetName();

    ProfileInfo info;

    if(!ParseName(name,info))
      continue;

    // Slope method is defined only for ith2 > ith1 = 10.
    if(info.vth <= 10)
      continue;

    // Remove repeated ROOT cycles.
    if(!seenNames.insert(name).second)
      continue;

    profileInfos.push_back(info);
  }


  // Sort by operating point, threshold, bar and side.
  std::sort(
    profileInfos.begin(),
    profileInfos.end(),
    [](const ProfileInfo& a,const ProfileInfo& b)
    {
      if(a.Vov != b.Vov)
        return a.Vov < b.Vov;

      if(a.energyBin != b.energyBin)
        return a.energyBin < b.energyBin;

      if(a.vth != b.vth)
        return a.vth < b.vth;

      if(a.bar != b.bar)
        return a.bar < b.bar;

      return a.side < b.side;
    }
  );


  std::cout
    << "[INFO] Unique LUT AWC profiles: "
    << profileInfos.size()
    << std::endl;


  // ==========================================================================
  // Open ROOT output
  // ==========================================================================
  TFile* outputFile =
    TFile::Open(
      rootName.c_str(),
      "RECREATE"
    );

  if(!outputFile || outputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot create output ROOT file: "
      << rootName
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }


  // ==========================================================================
  // Fit all profiles
  // ==========================================================================
  std::vector<Record> records;
  int nValidFits = 0;

  for(const auto& info : profileInfos)
  {
    TProfile* profile =
      dynamic_cast<TProfile*>(
        inputFile->Get(info.name.c_str())
      );

    TF1* fit = nullptr;

    FitResult fitResult =
      FitProfile(
        profile,
        info,
        minEntriesPerBin,
        minGoodBins,
        outlierNSigmaY,
        fit
      );


    Record record;
    record.info = info;
    record.fit = fitResult;

    records.push_back(record);


    if(!fitResult.valid)
    {
      std::cerr
        << "[SKIP] "
        << info.name
        << " entries="
        << fitResult.entries
        << " goodBins="
        << fitResult.goodBins
        << std::endl;

      if(fit)
        delete fit;

      continue;
    }


    ++nValidFits;

    std::cout
      << "[FIT] bar "
      << info.bar
      << " "
      << info.side
      << " th"
      << info.vth
      << " AWC="
      << fitResult.awc
      << " +/- "
      << fitResult.awcErr
      << " uA  chi2/ndf="
      << fitResult.chi2ndf
      << std::endl;


    // Save the fit function to the ROOT output.
    outputFile->cd();
    fit->Write();


    // Optional detailed QA plot for every channel / side / threshold.
    if(saveIndividualFits)
    {
      const std::string individualFitDir =
        std::string(plotBaseDir) +
        Form(
          "/individualFits/Vov%.2f_energyBin%02d/th%02d",
          info.Vov,
          info.energyBin,
          info.vth
        );

      SaveFitQA(
        profile,
        fit,
        info,
        fitResult,
        individualFitDir,
        minEntriesPerBin
      );
    }


    delete fit;
  }


  // ==========================================================================
  // Group valid records by (Vov, ith2, energyBin)
  // ==========================================================================
  std::map<GroupKey,std::vector<Record>> groups;

  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    const GroupKey key {
      record.info.Vov,
      record.info.vth,
      record.info.energyBin
    };

    groups[key].push_back(record);
  }


  // ==========================================================================
  // Robust outlier diagnostic at fixed threshold
  //
  // Modified robust Z score:
  //
  //   z_robust = 0.67448975 * (AWC - median) / MAD
  //
  // A channel is flagged when |z_robust| > 3.5.
  // Flagging is diagnostic only: no channel is removed from nominal summaries.
  // ==========================================================================
  for(auto& groupIt : groups)
  {
    const Stats stats =
      ComputeStats(
        Select(groupIt.second)
      );

    for(auto& record : groupIt.second)
    {
      if(stats.mad <= 0.)
        continue;

      record.robustZ =
        0.67448975 *
        (record.fit.awc-stats.median) /
        stats.mad;

      record.robustOutlier =
        std::abs(record.robustZ) > 3.5;
    }
  }


  // Propagate the outlier information back to the master record vector.
  for(auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    const GroupKey key {
      record.info.Vov,
      record.info.vth,
      record.info.energyBin
    };

    const auto groupIt =
      groups.find(key);

    if(groupIt == groups.end())
      continue;

    for(const auto& groupedRecord : groupIt->second)
    {
      if(groupedRecord.info.bar == record.info.bar &&
         groupedRecord.info.side == record.info.side)
      {
        record.robustZ =
          groupedRecord.robustZ;

        record.robustOutlier =
          groupedRecord.robustOutlier;

        break;
      }
    }
  }


  // ==========================================================================
  // Write detailed TSV: one row for every valid fit
  // ==========================================================================
  std::ofstream detailFile(detailName);

  detailFile << std::setprecision(12);

  detailFile
    << "# DeltaT_raw[ps] = q0 + q1*(1/S_LUT)[ns/uA]\n"
    << "# AWC[uA] = q1/1000\n"
    << "# robustOutlier: |robustZ| > 3.5; flagged channels are not removed\n"
    << "bar\tside\tith2\tVov\tenergyBin\tentries\tgoodBins\t"
    << "fitXmin\tfitXmax\tq0_ps\tq0Err_ps\t"
    << "q1_ps_uA_per_ns\tq1Err_ps_uA_per_ns\t"
    << "AWC_uA\tAWCErr_uA\tchi2\tndf\tchi2ndf\t"
    << "corrQ0Q1\trobustZ\trobustOutlier\n";


  for(const auto& record : records)
  {
    if(!record.fit.valid)
      continue;

    detailFile
      << record.info.bar << '\t'
      << record.info.side << '\t'
      << record.info.vth << '\t'
      << record.info.Vov << '\t'
      << record.info.energyBin << '\t'
      << record.fit.entries << '\t'
      << record.fit.goodBins << '\t'
      << record.fit.xmin << '\t'
      << record.fit.xmax << '\t'
      << record.fit.q0 << '\t'
      << record.fit.q0Err << '\t'
      << record.fit.q1 << '\t'
      << record.fit.q1Err << '\t'
      << record.fit.awc << '\t'
      << record.fit.awcErr << '\t'
      << record.fit.chi2 << '\t'
      << record.fit.ndf << '\t'
      << record.fit.chi2ndf << '\t'
      << record.fit.corrQ0Q1 << '\t'
      << record.robustZ << '\t'
      << (record.robustOutlier ? 1 : 0)
      << '\n';
  }

  detailFile.close();


  // ==========================================================================
  // Write summary TSV and make per-threshold plots
  // ==========================================================================
  std::ofstream summaryFile(summaryName);

  summaryFile << std::setprecision(12);

  summaryFile
    << "ith2\tVov\tenergyBin\tnChannels\t"
    << "mean_uA\trms_uA\tmedian_uA\tMAD_uA\trobustSigma_uA\t"
    << "meanFitErr_uA\tintrinsicRMS_uA\t"
    << "relRMS_percent\trelIntrinsicRMS_percent\t"
    << "weightedMean_uA\tweightedMeanErr_uA\tcommonChi2Ndf\t"
    << "medianRelFitErr_percent\tmedianProfileChi2Ndf\t"
    << "nL\tmeanL_uA\trmsL_uA\t"
    << "nR\tmeanR_uA\trmsR_uA\tmeanRminusL_uA\n";


  for(const auto& groupIt : groups)
  {
    const GroupKey& key =
      groupIt.first;

    const auto all =
      Select(groupIt.second);

    const auto left =
      Select(groupIt.second,"L");

    const auto right =
      Select(groupIt.second,"R");

    const Stats stats =
      ComputeStats(all);

    const Stats statsL =
      ComputeStats(left);

    const Stats statsR =
      ComputeStats(right);


    summaryFile
      << key.vth << '\t'
      << key.Vov << '\t'
      << key.energyBin << '\t'
      << stats.n << '\t'
      << stats.mean << '\t'
      << stats.rms << '\t'
      << stats.median << '\t'
      << stats.mad << '\t'
      << stats.robustSigma << '\t'
      << stats.meanFitErr << '\t'
      << stats.intrinsicRMS << '\t'
      << stats.relRMS << '\t'
      << stats.relIntrinsicRMS << '\t'
      << stats.weightedMean << '\t'
      << stats.weightedMeanErr << '\t'
      << stats.commonChi2Ndf << '\t'
      << stats.medianRelFitErr << '\t'
      << stats.medianChi2Ndf << '\t'
      << statsL.n << '\t'
      << statsL.mean << '\t'
      << statsL.rms << '\t'
      << statsR.n << '\t'
      << statsR.mean << '\t'
      << statsR.rms << '\t'
      << (statsR.mean-statsL.mean)
      << '\n';


    const std::string thresholdPlotDir =
      std::string(plotBaseDir) +
      Form(
        "/Vov%.2f_energyBin%02d/th%02d",
        key.Vov,
        key.energyBin,
        key.vth
      );

    PlotThreshold(
      groupIt.second,
      key,
      thresholdPlotDir,
      outputFile
    );
  }

  summaryFile.close();


  // ==========================================================================
  // Regroup by (Vov, energyBin), with threshold as the inner key.
  // This structure is used for plots showing the evolution vs ith2.
  // ==========================================================================
  using ConfigurationKey =
    std::pair<int,int>;

  std::map<
    ConfigurationKey,
    std::map<int,std::vector<Record>>
  > configurations;


  for(const auto& groupIt : groups)
  {
    const ConfigurationKey configurationKey {
      static_cast<int>(
        std::lround(
          100.*groupIt.first.Vov
        )
      ),
      groupIt.first.energyBin
    };

    configurations[configurationKey][groupIt.first.vth] =
      groupIt.second;
  }


  // ==========================================================================
  // Produce summary plots for each (Vov, energyBin)
  // ==========================================================================
  for(const auto& configurationIt : configurations)
  {
    const double Vov =
      configurationIt.first.first/100.;

    const int energyBin =
      configurationIt.first.second;

    const std::string summaryPlotDir =
      std::string(plotBaseDir) +
      Form(
        "/Vov%.2f_energyBin%02d/summary",
        Vov,
        energyBin
      );

    PlotSummary(
      configurationIt.second,
      Vov,
      energyBin,
      summaryPlotDir,
      outputFile
    );
  }


  // ==========================================================================
  // Finalize outputs
  // ==========================================================================
  outputFile->Write();
  outputFile->Close();
  delete outputFile;

  inputFile->Close();
  delete inputFile;


  std::cout
    << "\n============================================================\n"
    << "Lookup AWC channel study completed\n"
    << "  profiles found = " << profileInfos.size() << "\n"
    << "  valid fits     = " << nValidFits << "\n"
    << "  detail TSV     = " << detailName << "\n"
    << "  summary TSV    = " << summaryName << "\n"
    << "  ROOT output    = " << rootName << "\n"
    << "  plots          = " << plotBaseDir << "\n"
    << "============================================================"
    << std::endl;
}

