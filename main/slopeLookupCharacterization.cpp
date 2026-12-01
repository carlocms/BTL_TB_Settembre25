#include "interface/AnalysisUtils.h"
#include "interface/SetTDRStyle.h"
#include "interface/referenceCharacterization_helper.h"
#include "CfgManager/interface/CfgManager.h"
#include "CfgManager/interface/CfgManagerT.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2F.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TList.h"
#include "TObjString.h"
#include "TProfile.h"
#include "TPaveText.h"
#include "TStyle.h"
#include "TTree.h"


// ============================================================================
// Calibration key: one independent slope calibration for each
// (bar, side, ith2, Vov).
// ============================================================================
struct ChannelKey
{
  int bar = -1;
  int vth = -1;
  int vov100 = -1;
  std::string side;

  bool operator<(const ChannelKey& other) const
  {
    return std::tie(vov100,vth,bar,side) < std::tie(other.vov100,other.vth,other.bar,other.side);
  }
};


struct ChannelObjects
{
  TH2F* h2SlopeVsEnergy = nullptr;
  TProfile* p1SlopeVsEnergy = nullptr;
  Long64_t nFilled = 0;
};


struct SlopeBinning
{
  int nBinsSlope;
  double slopeMin;
  double slopeMax;
};


struct GaussianResult
{
  bool valid = false;
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  double chi2 = 0.;
  int ndf = 0;
};


struct LookupPoint
{
  double eMin = 0.;
  double eMax = 0.;
  double eCenter = 0.;
  Long64_t entries = 0;
  double rawMean = 0.;
  double rawMeanError = 0.;
  double rawRMS = 0.;
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  double chi2 = 0.;
  int ndf = 0;
};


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
  int ndf = 0;
};


// ============================================================================
// Same diagnostic slope ranges already validated in the slope study.
// They affect histogram display/storage only, not the numerical LUT values.
// ============================================================================
SlopeBinning GetSlopeBinning(const int vth)
{
  switch(vth)
  {
    case 11: return {200,0.,1.7};
    case 12: return {200,0.,3.2};
    case 13: return {200,0.,4.7};
    case 18: return {200,0.,13.5};
    case 25: return {200,0.,18.5};
    case 32: return {200,0.,25.0};
    default: return {200,0.,30.};
  }
}

// ============================================================================
int EncodeIndex1(const int bar, const int vth, const int vov100)
{
  return 10000*vov100 + 100*vth + bar;
}

// ============================================================================
std::string MakeLabel(const ChannelKey& key)
{
  return Form("bar%02d_Vov%.2f_th%02d_%s",key.bar,key.vov100/100.,key.vth,key.side.c_str());
}


// ============================================================================
bool IsSelectedThreshold(const int vth, const std::set<int>& selectedThresholds)
{
  if(selectedThresholds.empty())
    return true;

  return selectedThresholds.count(vth) > 0;
}


// ============================================================================
bool HasValidRanges(
    const std::map<std::string,std::map<int,std::vector<float>*>>& ranges,
    const int index1)
{
  for(const std::string side : {"L","R","L-R"})
  {
    const auto outer = ranges.find(side);
    if(outer == ranges.end())
      return false;

    const auto inner = outer->second.find(index1);
    if(inner == outer->second.end() ||
       inner->second == nullptr ||
       inner->second->size() < 2)
    {
      return false;
    }
  }

  return true;
}


// ============================================================================
double EstimatePeakSigma(TH1* hist)
{
  if(!hist || hist->GetEntries() <= 0.)
    return 0.;

  const int peakBin = hist->GetMaximumBin();
  const double maximum = hist->GetBinContent(peakBin);

  if(maximum <= 0.)
    return hist->GetRMS();

  const double halfMaximum = 0.5*maximum;

  int leftBin = peakBin;
  while(leftBin > 1 && hist->GetBinContent(leftBin) > halfMaximum)
    --leftBin;

  int rightBin = peakBin;
  while(rightBin < hist->GetNbinsX() &&
        hist->GetBinContent(rightBin) > halfMaximum)
    ++rightBin;

  const double xLeft = hist->GetXaxis()->GetBinCenter(leftBin);
  const double xRight = hist->GetXaxis()->GetBinCenter(rightBin);
  const double fwhm = xRight-xLeft;

  if(std::isfinite(fwhm) && fwhm > 0.)
    return fwhm/2.35482;

  return hist->GetRMS();
}


// ============================================================================
// Two-step Gaussian core fit used to determine the nominal LUT value in each
// energy bin.  The first fit is seeded from the histogram peak/FWHM; the
// second fit refines the Gaussian core around the first result.
// ============================================================================
GaussianResult FitGaussianCore(
    TH1* hist,
    const std::string& fitName,
    const double finalFitNSigma)
{
  GaussianResult result;

  if(!hist || hist->GetEntries() <= 0.)
    return result;

  const int peakBin = hist->GetMaximumBin();
  const double peakX = hist->GetXaxis()->GetBinCenter(peakBin);
  const double peakHeight = hist->GetBinContent(peakBin);

  double sigmaSeed = EstimatePeakSigma(hist);
  if(!std::isfinite(sigmaSeed) || sigmaSeed <= 0.)
    sigmaSeed = hist->GetRMS();

  if(!std::isfinite(sigmaSeed) || sigmaSeed <= 0.)
    return result;

  const double histMin = hist->GetXaxis()->GetXmin();
  const double histMax = hist->GetXaxis()->GetXmax();

  const double fitMin1 = std::max(histMin,peakX-2.*sigmaSeed);
  const double fitMax1 = std::min(histMax,peakX+2.*sigmaSeed);

  if(fitMin1 >= fitMax1)
    return result;

  TF1 fit1(Form("%s_first",fitName.c_str()),"gaus",fitMin1,fitMax1);
  fit1.SetParameters(peakHeight,peakX,sigmaSeed);

  const int status1 = hist->Fit(&fit1,"QNR");
  if(status1 != 0)
    return result;

  const double mean1 = fit1.GetParameter(1);
  const double sigma1 = std::abs(fit1.GetParameter(2));

  if(!std::isfinite(mean1) || !std::isfinite(sigma1) || sigma1 <= 0.)
    return result;

  const double fitMin2 = std::max(histMin,mean1-finalFitNSigma*sigma1);
  const double fitMax2 = std::min(histMax,mean1+finalFitNSigma*sigma1);

  if(fitMin2 >= fitMax2)
    return result;

  TF1 fit2(Form("%s_final",fitName.c_str()),"gaus",fitMin2,fitMax2);
  fit2.SetParameters(fit1.GetParameter(0),mean1,sigma1);

  const int status2 = hist->Fit(&fit2,"QNR");
  if(status2 != 0)
    return result;

  result.mean = fit2.GetParameter(1);
  result.meanError = fit2.GetParError(1);
  result.sigma = std::abs(fit2.GetParameter(2));
  result.sigmaError = fit2.GetParError(2);
  result.chi2 = fit2.GetChisquare();
  result.ndf = fit2.GetNDF();

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.sigma > 0. &&
    result.meanError >= 0. &&
    result.sigmaError >= 0.;

  return result;
}


// ============================================================================
std::vector<LookupPoint> BuildLookupPoints(
    TH2F* h2,
    const ChannelKey& key,
    const double fitEnergyMin,
    const double fitEnergyMax,
    const int minEntriesPerEnergyBin,
    const double gaussianFitNSigma)
{
  std::vector<LookupPoint> points;

  if(!h2)
    return points;

  for(int binX = 1; binX <= h2->GetNbinsX(); ++binX)
  {
    const double eCenter = h2->GetXaxis()->GetBinCenter(binX);

    if(eCenter < fitEnergyMin || eCenter > fitEnergyMax)
      continue;

    TH1D* projection = h2->ProjectionY(
      Form("h_tmpSlope_%s_energyBin%03d",MakeLabel(key).c_str(),binX),
      binX,
      binX
    );

    if(!projection)
      continue;

    const Long64_t entries = static_cast<Long64_t>(projection->GetEntries());

    if(entries < minEntriesPerEnergyBin)
    {
      delete projection;
      continue;
    }

    GaussianResult gaussian = FitGaussianCore(
      projection,
      Form("f_tmpSlope_%s_energyBin%03d",MakeLabel(key).c_str(),binX),
      gaussianFitNSigma
    );

    if(!gaussian.valid)
    {
      std::cerr
        << "[WARNING] Gaussian LUT fit failed for "
        << MakeLabel(key)
        << " energy bin " << binX
        << " (entries = " << entries << ")"
        << std::endl;

      delete projection;
      continue;
    }

    LookupPoint point;
    point.eMin = h2->GetXaxis()->GetBinLowEdge(binX);
    point.eMax = h2->GetXaxis()->GetBinUpEdge(binX);
    point.eCenter = eCenter;
    point.entries = entries;

    point.rawMean = projection->GetMean();
    point.rawMeanError = projection->GetMeanError();
    point.rawRMS = projection->GetRMS();

    point.mean = gaussian.mean;
    point.meanError = gaussian.meanError;
    point.sigma = gaussian.sigma;
    point.sigmaError = gaussian.sigmaError;
    point.chi2 = gaussian.chi2;
    point.ndf = gaussian.ndf;

    points.push_back(point);

    delete projection;
  }

  return points;
}


// ============================================================================
TGraphErrors* BuildLookupGraph(
    const std::vector<LookupPoint>& points,
    const ChannelKey& key)
{
  if(points.empty())
    return nullptr;

  TGraphErrors* graph = new TGraphErrors(points.size());
  graph->SetName(Form("g_slopeLookup_%s",MakeLabel(key).c_str()));
  graph->SetTitle(";Energy [ADC];S_{LUT} [#muA/ns]");

  for(size_t i = 0; i < points.size(); ++i)
  {
    graph->SetPoint(i,points[i].eCenter,points[i].mean);
    graph->SetPointError(i,0.,points[i].meanError);
  }

  return graph;
}


// ============================================================================
LinearFitResult FitLookupGraph(
    TGraphErrors* graph,
    const ChannelKey& key,
    const double fitEnergyMin,
    const double fitEnergyMax,
    TF1*& fitFunction)
{
  LinearFitResult result;
  fitFunction = nullptr;

  if(!graph || graph->GetN() < 4)
    return result;

  fitFunction = new TF1(
    Form("f_slopeLookupLinear_%s",MakeLabel(key).c_str()),
    "pol1",
    fitEnergyMin,
    fitEnergyMax
  );

  const int fitStatus = graph->Fit(fitFunction,"QNR");

  if(fitStatus != 0)
  {
    delete fitFunction;
    fitFunction = nullptr;
    return result;
  }

  result.nPoints = graph->GetN();
  result.fitMin = fitEnergyMin;
  result.fitMax = fitEnergyMax;
  result.p0 = fitFunction->GetParameter(0);
  result.p0Error = fitFunction->GetParError(0);
  result.p1 = fitFunction->GetParameter(1);
  result.p1Error = fitFunction->GetParError(1);
  result.chi2 = fitFunction->GetChisquare();
  result.ndf = fitFunction->GetNDF();

  result.valid =
    std::isfinite(result.p0) &&
    std::isfinite(result.p0Error) &&
    std::isfinite(result.p1) &&
    std::isfinite(result.p1Error);

  return result;
}


// ============================================================================
TGraphErrors* BuildResidualGraph(
    const std::vector<LookupPoint>& points,
    TF1* fit,
    const ChannelKey& key)
{
  if(points.empty() || !fit)
    return nullptr;

  TGraphErrors* graph = new TGraphErrors(points.size());
  graph->SetName(Form("g_slopeLookupResidual_%s",MakeLabel(key).c_str()));
  graph->SetTitle(";Energy [ADC];S_{LUT} - S_{fit} [#muA/ns]");

  for(size_t i = 0; i < points.size(); ++i)
  {
    const double residual = points[i].mean-fit->Eval(points[i].eCenter);
    graph->SetPoint(i,points[i].eCenter,residual);
    graph->SetPointError(i,0.,points[i].meanError);
  }

  return graph;
}


// ============================================================================
TDirectory* GetOrCreateRootDirectory(TFile* outFile, const ChannelKey& key)
{
  if(!outFile)
    return nullptr;

  outFile->cd();

  TDirectory* barDir = outFile->GetDirectory(Form("bar%02d",key.bar));
  if(!barDir)
    barDir = outFile->mkdir(Form("bar%02d",key.bar));

  barDir->cd();

  TDirectory* sideDir = barDir->GetDirectory(key.side.c_str());
  if(!sideDir)
    sideDir = barDir->mkdir(key.side.c_str());

  sideDir->cd();

  TDirectory* thDir = sideDir->GetDirectory(Form("th%02d",key.vth));
  if(!thDir)
    thDir = sideDir->mkdir(Form("th%02d",key.vth));

  return thDir;
}


// ============================================================================
void SaveLookupCanvas(
    TH2F* h2,
    TProfile* profile,
    TGraphErrors* lookupGraph,
    TF1* fit,
    const LinearFitResult& fitResult,
    const ChannelKey& key,
    const double displayEnergyMin,
    const double displayEnergyMax,
    const std::string& plotDirectory)
{
  if(!h2 || !profile || !lookupGraph)
    return;

  std::filesystem::create_directories(plotDirectory);
  TCanvas* canvas = new TCanvas(Form("c_slopeLookup_%s",MakeLabel(key).c_str()),"",1100,750);
  canvas->SetGridx();
  canvas->SetGridy();
  canvas->SetLeftMargin(0.14);
  canvas->SetRightMargin(0.14);
  canvas->SetBottomMargin(0.13);

  h2->GetXaxis()->SetRangeUser(displayEnergyMin,displayEnergyMax);
  h2->GetXaxis()->SetTitle("Energy [ADC]");
  h2->GetYaxis()->SetTitle("Slope [#muA/ns]");
  h2->GetXaxis()->SetTitleSize(0.050);
  h2->GetYaxis()->SetTitleSize(0.050);
  h2->GetXaxis()->SetLabelSize(0.043);
  h2->GetYaxis()->SetLabelSize(0.043);
  h2->GetYaxis()->SetTitleOffset(1.18);
  h2->Draw("COLZ");

  profile->SetMarkerStyle(24);
  profile->SetMarkerSize(0.7);
  profile->SetMarkerColor(kGray+2);
  profile->SetLineColor(kGray+2);
  profile->Draw("PE SAME");

  lookupGraph->SetMarkerStyle(20);
  lookupGraph->SetMarkerSize(1.0);
  lookupGraph->SetMarkerColor(kRed+1);
  lookupGraph->SetLineColor(kRed+1);
  lookupGraph->Draw("PE SAME");

  if(fit)
  {
    fit->SetLineColor(kBlue+1);
    fit->SetLineWidth(3);
    fit->Draw("SAME");
  }

  TLegend* legend = new TLegend(0.52,0.68,0.87,0.86);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.030);
  legend->AddEntry(profile,"TProfile: mean with RMS spread","pe");
  legend->AddEntry(lookupGraph,"LUT: Gaussian mean per energy bin","pe");
  if(fit)
    legend->AddEntry(fit,"Linear parametrization","l");
  legend->Draw();

  if(fitResult.valid)
  {
    TPaveText* box = new TPaveText(0.52,0.47,0.87,0.64,"NDC");
    box->SetBorderSize(0);
    box->SetFillStyle(0);
    box->SetTextFont(42);
    box->SetTextSize(0.027);
    box->SetTextAlign(12);
    box->AddText(Form("p_{0} = %.5g #pm %.2g #muA/ns",fitResult.p0,fitResult.p0Error));
    box->AddText(Form("p_{1} = %.5g #pm %.2g #muA/(ns#upointADC)",fitResult.p1,fitResult.p1Error));
    box->AddText(Form("#chi^{2}/ndf = %.2f/%d = %.2f",fitResult.chi2,fitResult.ndf,fitResult.ndf > 0 ? fitResult.chi2/fitResult.ndf : 0.));
    box->Draw();    
  }

  DrawHeaderLabel(h2->GetName());

  TLatex sideLabel;
  sideLabel.SetNDC();
  sideLabel.SetTextFont(42);
  sideLabel.SetTextSize(0.035);
  sideLabel.DrawLatex(0.17,0.88,Form("Side %s",key.side.c_str()));

  canvas->Modified();
  canvas->Update();

  canvas->SaveAs(Form("%s/%s.png",plotDirectory.c_str(),canvas->GetName()));
  canvas->SaveAs(Form("%s/%s.pdf",plotDirectory.c_str(),canvas->GetName()));

  delete legend;
  delete canvas;
}


// ============================================================================
void SaveResidualCanvas(
    TGraphErrors* residualGraph,
    const ChannelKey& key,
    const double displayEnergyMin,
    const double displayEnergyMax,
    const std::string& plotDirectory)
{
  if(!residualGraph)
    return;

  TCanvas* canvas = new TCanvas(
    Form("c_slopeLookupResidual_%s",MakeLabel(key).c_str()),
    "",
    1000,
    700
  );

  canvas->SetGridx();
  canvas->SetGridy();
  canvas->SetLeftMargin(0.15);
  canvas->SetBottomMargin(0.13);

  residualGraph->SetMarkerStyle(20);
  residualGraph->SetMarkerSize(1.0);
  residualGraph->SetMarkerColor(kBlack);
  residualGraph->SetLineColor(kBlack);
  residualGraph->Draw("APE");

  residualGraph->GetXaxis()->SetLimits(displayEnergyMin,displayEnergyMax);
  residualGraph->GetXaxis()->SetTitle("Energy [ADC]");
  residualGraph->GetYaxis()->SetTitle("S_{LUT} - S_{fit} [#muA/ns]");
  residualGraph->GetXaxis()->SetTitleSize(0.050);
  residualGraph->GetYaxis()->SetTitleSize(0.050);
  residualGraph->GetXaxis()->SetLabelSize(0.043);
  residualGraph->GetYaxis()->SetLabelSize(0.043);
  residualGraph->GetYaxis()->SetTitleOffset(1.30);

  TLine* zeroLine = new TLine(displayEnergyMin,0.,displayEnergyMax,0.);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("SAME");

  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.035);
  label.DrawLatex(0.17,0.88,Form("Bar %02d | Side %s | V_{OV} = %.2f V | i_{th2} = %d DAC",
                                  key.bar,key.side.c_str(),key.vov100/100.,key.vth));

  canvas->Modified();
  canvas->Update();

  canvas->SaveAs(Form("%s/%s.png",plotDirectory.c_str(),canvas->GetName()));
  canvas->SaveAs(Form("%s/%s.pdf",plotDirectory.c_str(),canvas->GetName()));

  delete zeroLine;
  delete canvas;
}


// ============================================================================
int main(int argc, char** argv)
{
  setTDRStyle();
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gErrorIgnoreLevel = kError;

  typedef std::numeric_limits<double> dbl;
  std::cout.precision(dbl::max_digits10);

  if(argc < 2)
  {
    std::cout
      << ">>> slopeLookupCharacterization::usage:   "
      << argv[0]
      << " configFile.cfg"
      << std::endl;
    return -1;
  }

  // ========================================================================
  // Configuration
  // ========================================================================
  CfgManager opts;
  opts.ParseConfigFile(argv[1]);

  const std::string refFileName =
    opts.GetOpt<std::string>("Output.refFileName");

  const std::string outFileName =
    opts.GetOpt<std::string>("Output.slopeLookupFileName");

  const std::string plotDirBase =
    opts.GetOpt<std::string>("Output.slopeLookupPlotDir");

  const std::string fitPayloadFileName =
    opts.GetOpt<std::string>("Output.slopeLookupFitFileName");

  const std::string pointsPayloadFileName =
    opts.GetOpt<std::string>("Output.slopeLookupPointsFileName");

  const std::vector<int> barList =
    opts.GetOpt<std::vector<int>>("Plots.barList");

  const std::vector<int> vthList =
    opts.GetOpt<std::vector<int>>("SlopeLookup.vthList");

  const int ith1 =
    opts.GetOpt<int>("SlopeLookup.ith1");

  const double DACToMicroAmpere =
    opts.GetOpt<double>("SlopeLookup.DACToMicroAmpere");

  const int nEnergyBins =
    opts.GetOpt<int>("SlopeLookup.energyBins");

  const double energyMin =
    opts.GetOpt<double>("SlopeLookup.energyMin");

  const double energyMax =
    opts.GetOpt<double>("SlopeLookup.energyMax");

  const double fitEnergyMaxCfg =
    opts.GetOpt<double>("SlopeLookup.fitEnergyMax");

  const int minEntriesPerEnergyBin =
    opts.GetOpt<int>("SlopeLookup.minEntriesPerEnergyBin");

  const double gaussianFitNSigma =
    opts.GetOpt<double>("SlopeLookup.gaussianFitNSigma");

  const bool applyTCoarseSelection =
    opts.GetOpt<bool>("SlopeLookup.applyTCoarseSelection");

  const double minimumDeltaTime_ns =
    opts.GetOpt<double>("SlopeLookup.minimumDeltaTime_ns");

  const int minLookupPointsForLinearFit =
    opts.GetOpt<int>("SlopeLookup.minLookupPointsForLinearFit");

  if(nEnergyBins <= 0 || energyMin >= energyMax)
  {
    std::cerr << "[ERROR] Invalid SlopeLookup energy binning" << std::endl;
    return -1;
  }

  if(minEntriesPerEnergyBin <= 0)
  {
    std::cerr << "[ERROR] minEntriesPerEnergyBin must be > 0" << std::endl;
    return -1;
  }

  std::filesystem::create_directories(plotDirBase);

  if(!std::filesystem::path(outFileName).parent_path().empty())
    std::filesystem::create_directories(std::filesystem::path(outFileName).parent_path());

  if(!std::filesystem::path(fitPayloadFileName).parent_path().empty())
    std::filesystem::create_directories(std::filesystem::path(fitPayloadFileName).parent_path());

  if(!std::filesystem::path(pointsPayloadFileName).parent_path().empty())
    std::filesystem::create_directories(std::filesystem::path(pointsPayloadFileName).parent_path());

  const std::set<int> selectedBars(barList.begin(),barList.end());
  const std::set<int> selectedThresholds(vthList.begin(),vthList.end());

  std::cout
    << "[INFO] Input corrected-reference file: " << refFileName << "\n"
    << "[INFO] Output slope-LUT ROOT file:     " << outFileName << "\n"
    << "[INFO] Fit payload:                    " << fitPayloadFileName << "\n"
    << "[INFO] Point payload:                  " << pointsPayloadFileName << "\n"
    << "[INFO] IMPORTANT: slope is built from RAW TBT = anEvent->totL/R; "
    << "the channel-centering TBT offset is intentionally NOT used."
    << std::endl;

  // ========================================================================
  // Open refCharacterization output
  // ========================================================================
  TFile* inFile = TFile::Open(refFileName.c_str(),"READ");
  if(!inFile || inFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input file: " << refFileName << std::endl;
    if(inFile) inFile->Close();
    return -1;
  }

  // ========================================================================
  // Read event-selection energy ranges produced by refCharacterization
  // ========================================================================
  TTree* rangeTree = dynamic_cast<TTree*>(inFile->Get("ranges"));
  if(!rangeTree)
  {
    std::cerr << "[ERROR] No 'ranges' tree found in " << refFileName << std::endl;
    inFile->Close();
    return -1;
  }

  std::map<std::string,std::map<int,std::vector<float>*>> ranges;

  int rangeBar = -1;
  int rangeVth = -1;
  float rangeVov = 0.;
  char rangeLR[16];
  float rangeMin = 0.;
  float rangeMax = 0.;

  rangeTree->SetBranchAddress("bar",&rangeBar);
  rangeTree->SetBranchAddress("vth",&rangeVth);
  rangeTree->SetBranchAddress("Vov",&rangeVov);
  rangeTree->SetBranchAddress("LR",rangeLR);
  rangeTree->SetBranchAddress("rmin",&rangeMin);
  rangeTree->SetBranchAddress("rmax",&rangeMax);

  for(Long64_t i = 0; i < rangeTree->GetEntries(); ++i)
  {
    rangeTree->GetEntry(i);

    const int vov100 = static_cast<int>(std::lround(100.*rangeVov));
    const int index1 = EncodeIndex1(rangeBar,rangeVth,vov100);

    ranges[rangeLR][index1] = new std::vector<float>{rangeMin,rangeMax};
  }

  // ========================================================================
  // Discover corrected event trees in the refCharacterization file
  // ========================================================================
  std::map<std::string,TTree*> trees;

  TIter next(inFile->GetListOfKeys());
  TObject* object = nullptr;

  while((object = next()))
  {
    const std::string name = object->GetName();

    if(name.find("data_") == std::string::npos)
      continue;

    TTree* tree = dynamic_cast<TTree*>(inFile->Get(name.c_str()));
    if(tree)
      trees[name] = tree;
  }

  if(trees.empty())
  {
    std::cerr << "[ERROR] No corrected data_* trees found in " << refFileName << std::endl;
    inFile->Close();
    return -1;
  }

  std::cout << "[INFO] Found " << trees.size() << " data trees" << std::endl;

  // ========================================================================
  // Book/fill slope-vs-energy objects
  // ========================================================================
  std::map<ChannelKey,ChannelObjects> channelObjects;

  Long64_t nInputEvents = 0;
  Long64_t nSelectedEvents = 0;
  Long64_t nValidSlopeL = 0;
  Long64_t nValidSlopeR = 0;

  for(const auto& treeItem : trees)
  {
    TTree* tree = treeItem.second;

    ModuleEventWithRefClass* anEvent = nullptr;
    tree->SetBranchAddress("event",&anEvent);

    const Long64_t nEntries = tree->GetEntries();

    for(Long64_t entry = 0; entry < nEntries; ++entry)
    {
      tree->GetEntry(entry);
      ++nInputEvents;

      if(entry%100000 == 0)
      {
        std::cout
          << ">>> slopeLookupCharacterization: "
          << treeItem.first
          << " entry " << entry << " / " << nEntries
          << " (" << 100.*entry/nEntries << "%)"
          << "\r" << std::flush;
      }

      if(!anEvent)
        continue;

      if(!selectedBars.empty() && !selectedBars.count(anEvent->barID))
        continue;

      const int currentVth = static_cast<int>(std::lround(anEvent->vth));
      if(currentVth <= ith1)
        continue;

      if(!IsSelectedThreshold(currentVth,selectedThresholds))
        continue;

      const int vov100 = static_cast<int>(std::lround(100.*anEvent->Vov));
      const int index1 = EncodeIndex1(anEvent->barID,currentVth,vov100);

      if(!HasValidRanges(ranges,index1))
      {
        std::cerr
          << "\n[WARNING] Missing ranges for bar " << anEvent->barID
          << " Vov " << anEvent->Vov
          << " th " << currentVth
          << std::endl;
        continue;
      }

      // Same side-energy lower cuts used in the current slope study.
      if(anEvent->energyL < ranges["L"][index1]->at(0))
        continue;
      if(anEvent->energyR < ranges["R"][index1]->at(0))
        continue;

      const double deltaTL =
        anEvent->timeL_ref - 0.5*(anEvent->timeL+anEvent->timeR);

      const double deltaTR =
        anEvent->timeR_ref - 0.5*(anEvent->timeL+anEvent->timeR);

      const double tAveRef =
        0.5*(anEvent->timeL_ref+anEvent->timeR_ref);

      const double deltaTL_AveRef = anEvent->timeL-tAveRef;
      const double deltaTR_AveRef = anEvent->timeR-tAveRef;

      const bool pass = PassSelection(
        anEvent,
        deltaTL,
        deltaTR,
        deltaTL_AveRef,
        deltaTR_AveRef,
        ranges,
        index1,
        anEvent->energyL,
        anEvent->energyR
      );

      if(!pass)
        continue;

      if(applyTCoarseSelection)
      {
        if(std::abs(static_cast<int>(anEvent->t1coarseL)-
                    static_cast<int>(anEvent->t1coarseL_ref)) > 0)
          continue;

        if(std::abs(static_cast<int>(anEvent->t1coarseR)-
                    static_cast<int>(anEvent->t1coarseR_ref)) > 0)
          continue;

        if(std::abs(static_cast<int>(anEvent->t1coarseL_ref)-
                    static_cast<int>(anEvent->t1coarseR_ref)) > 0)
          continue;
      }

      ++nSelectedEvents;

      const double deltaThreshold_uA =
        DACToMicroAmpere*static_cast<double>(currentVth-ith1);

      if(!std::isfinite(deltaThreshold_uA) || deltaThreshold_uA <= 0.)
        continue;

      const double tbtLRaw_ns = static_cast<double>(anEvent->totL);
      const double tbtRRaw_ns = static_cast<double>(anEvent->totR);

      bool validL =
        std::isfinite(tbtLRaw_ns) &&
        tbtLRaw_ns > minimumDeltaTime_ns;

      bool validR =
        std::isfinite(tbtRRaw_ns) &&
        tbtRRaw_ns > minimumDeltaTime_ns;

      const double slopeL = validL ? deltaThreshold_uA/tbtLRaw_ns : 0.;
      const double slopeR = validR ? deltaThreshold_uA/tbtRRaw_ns : 0.;

      validL = validL && std::isfinite(slopeL) && slopeL > 0.;
      validR = validR && std::isfinite(slopeR) && slopeR > 0.;

      const SlopeBinning slopeBinning = GetSlopeBinning(currentVth);

      if(validL)
      {
        ChannelKey key{anEvent->barID,currentVth,vov100,"L"};
        ChannelObjects& objects = channelObjects[key];

        if(!objects.h2SlopeVsEnergy)
        {
          const std::string label = MakeLabel(key);

          objects.h2SlopeVsEnergy = new TH2F(
            Form("h2_slopeVsEnergy_%s",label.c_str()),
            ";Energy_{L} [ADC];Slope_{L} [#muA/ns];Events",
            nEnergyBins,energyMin,energyMax,
            slopeBinning.nBinsSlope,slopeBinning.slopeMin,slopeBinning.slopeMax
          );
          objects.h2SlopeVsEnergy->SetDirectory(nullptr);

          objects.p1SlopeVsEnergy = new TProfile(
            Form("p1_slopeVsEnergy_%s",label.c_str()),
            ";Energy_{L} [ADC];Slope_{L} [#muA/ns]",
            nEnergyBins,energyMin,energyMax
          );
          objects.p1SlopeVsEnergy->SetDirectory(nullptr);
          objects.p1SlopeVsEnergy->SetErrorOption("s");
        }

        objects.h2SlopeVsEnergy->Fill(anEvent->energyL,slopeL);
        objects.p1SlopeVsEnergy->Fill(anEvent->energyL,slopeL);
        ++objects.nFilled;
        ++nValidSlopeL;
      }

      if(validR)
      {
        ChannelKey key{anEvent->barID,currentVth,vov100,"R"};
        ChannelObjects& objects = channelObjects[key];

        if(!objects.h2SlopeVsEnergy)
        {
          const std::string label = MakeLabel(key);

          objects.h2SlopeVsEnergy = new TH2F(
            Form("h2_slopeVsEnergy_%s",label.c_str()),
            ";Energy_{R} [ADC];Slope_{R} [#muA/ns];Events",
            nEnergyBins,energyMin,energyMax,
            slopeBinning.nBinsSlope,slopeBinning.slopeMin,slopeBinning.slopeMax
          );
          objects.h2SlopeVsEnergy->SetDirectory(nullptr);

          objects.p1SlopeVsEnergy = new TProfile(
            Form("p1_slopeVsEnergy_%s",label.c_str()),
            ";Energy_{R} [ADC];Slope_{R} [#muA/ns]",
            nEnergyBins,energyMin,energyMax
          );
          objects.p1SlopeVsEnergy->SetDirectory(nullptr);
          objects.p1SlopeVsEnergy->SetErrorOption("s");
        }

        objects.h2SlopeVsEnergy->Fill(anEvent->energyR,slopeR);
        objects.p1SlopeVsEnergy->Fill(anEvent->energyR,slopeR);
        ++objects.nFilled;
        ++nValidSlopeR;
      }
    }

    tree->ResetBranchAddresses();
    std::cout << std::endl;
  }

  // ========================================================================
  // Output files
  // ========================================================================
  TFile* outFile = TFile::Open(outFileName.c_str(),"RECREATE");
  if(!outFile || outFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot create output ROOT file: " << outFileName << std::endl;
    inFile->Close();
    return -1;
  }

  std::ofstream fitPayload(fitPayloadFileName);
  std::ofstream pointsPayload(pointsPayloadFileName);

  if(!fitPayload.is_open() || !pointsPayload.is_open())
  {
    std::cerr << "[ERROR] Cannot create slope-LUT payload files" << std::endl;
    outFile->Close();
    inFile->Close();
    return -1;
  }

  fitPayload
    << "# Slope LUT linear parametrization\n"
    << "# S_LUT(E) = p0 + p1 * E\n"
    << "# bar side ith2 Vov nPoints fitEmin fitEmax p0 p0Error p1 p1Error chi2 ndf chi2ndf\n";

  pointsPayload
    << "# Slope LUT points from Gaussian core fits in energy bins\n"
    << "# bar side ith2 Vov eMin eMax eCenter entries rawMean rawMeanError rawRMS "
    << "gausMean gausMeanError gausSigma gausSigmaError chi2 ndf chi2ndf\n";

  // ========================================================================
  // ROOT TTrees: convenient alternative to TXT payloads for downstream use
  // ========================================================================
  outFile->cd();

  TTree* pointsTree = new TTree("slopeLookupPoints","Slope LUT points");
  TTree* fitsTree = new TTree("slopeLookupFits","Slope LUT linear fit parameters");

  int treeBar = -1;
  int treeVth = -1;
  float treeVov = 0.;
  char treeSide[8];

  float treeEMin = 0.;
  float treeEMax = 0.;
  float treeECenter = 0.;
  Long64_t treeEntries = 0;
  double treeRawMean = 0.;
  double treeRawMeanError = 0.;
  double treeRawRMS = 0.;
  double treeGausMean = 0.;
  double treeGausMeanError = 0.;
  double treeGausSigma = 0.;
  double treeGausSigmaError = 0.;
  double treePointChi2 = 0.;
  int treePointNdf = 0;

  pointsTree->Branch("bar",&treeBar,"bar/I");
  pointsTree->Branch("side",treeSide,"side/C");
  pointsTree->Branch("vth",&treeVth,"vth/I");
  pointsTree->Branch("Vov",&treeVov,"Vov/F");
  pointsTree->Branch("eMin",&treeEMin,"eMin/F");
  pointsTree->Branch("eMax",&treeEMax,"eMax/F");
  pointsTree->Branch("eCenter",&treeECenter,"eCenter/F");
  pointsTree->Branch("entries",&treeEntries,"entries/L");
  pointsTree->Branch("rawMean",&treeRawMean,"rawMean/D");
  pointsTree->Branch("rawMeanError",&treeRawMeanError,"rawMeanError/D");
  pointsTree->Branch("rawRMS",&treeRawRMS,"rawRMS/D");
  pointsTree->Branch("gausMean",&treeGausMean,"gausMean/D");
  pointsTree->Branch("gausMeanError",&treeGausMeanError,"gausMeanError/D");
  pointsTree->Branch("gausSigma",&treeGausSigma,"gausSigma/D");
  pointsTree->Branch("gausSigmaError",&treeGausSigmaError,"gausSigmaError/D");
  pointsTree->Branch("chi2",&treePointChi2,"chi2/D");
  pointsTree->Branch("ndf",&treePointNdf,"ndf/I");

  int treeNPoints = 0;
  double treeFitMin = 0.;
  double treeFitMax = 0.;
  double treeP0 = 0.;
  double treeP0Error = 0.;
  double treeP1 = 0.;
  double treeP1Error = 0.;
  double treeFitChi2 = 0.;
  int treeFitNdf = 0;

  fitsTree->Branch("bar",&treeBar,"bar/I");
  fitsTree->Branch("side",treeSide,"side/C");
  fitsTree->Branch("vth",&treeVth,"vth/I");
  fitsTree->Branch("Vov",&treeVov,"Vov/F");
  fitsTree->Branch("nPoints",&treeNPoints,"nPoints/I");
  fitsTree->Branch("fitMin",&treeFitMin,"fitMin/D");
  fitsTree->Branch("fitMax",&treeFitMax,"fitMax/D");
  fitsTree->Branch("p0",&treeP0,"p0/D");
  fitsTree->Branch("p0Error",&treeP0Error,"p0Error/D");
  fitsTree->Branch("p1",&treeP1,"p1/D");
  fitsTree->Branch("p1Error",&treeP1Error,"p1Error/D");
  fitsTree->Branch("chi2",&treeFitChi2,"chi2/D");
  fitsTree->Branch("ndf",&treeFitNdf,"ndf/I");

  // ========================================================================
  // Build LUT, fit it, save plots and payloads
  // ========================================================================
  int nSuccessfulCalibrations = 0;
  int nFailedCalibrations = 0;

  for(auto& item : channelObjects)
  {
    const ChannelKey& key = item.first;
    ChannelObjects& objects = item.second;

    const int index1 = EncodeIndex1(key.bar,key.vth,key.vov100);

    if(!HasValidRanges(ranges,index1))
    {
      ++nFailedCalibrations;
      continue;
    }

    const double sideSelectionMin = ranges[key.side][index1]->at(0);
    const double sideSelectionMax = ranges[key.side][index1]->at(1);

    const double fitEnergyMin = std::max(energyMin,sideSelectionMin);
    const double fitEnergyMax = std::min(fitEnergyMaxCfg,sideSelectionMax);

    if(fitEnergyMin >= fitEnergyMax)
    {
      std::cerr << "[WARNING] Invalid fit energy range for " << MakeLabel(key) << std::endl;
      ++nFailedCalibrations;
      continue;
    }

    // Always store the raw characterization objects, even if the LUT or
    // linear fit later fails.  This is useful for calibration QA.
    TDirectory* rootDirectory = GetOrCreateRootDirectory(outFile,key);
    if(rootDirectory)
    {
      rootDirectory->cd();
      objects.h2SlopeVsEnergy->Write("",TObject::kOverwrite);
      objects.p1SlopeVsEnergy->Write("",TObject::kOverwrite);
    }

    std::vector<LookupPoint> points = BuildLookupPoints(
      objects.h2SlopeVsEnergy,
      key,
      fitEnergyMin,
      fitEnergyMax,
      minEntriesPerEnergyBin,
      gaussianFitNSigma
    );

    if(points.empty())
    {
      std::cerr
        << "[WARNING] No valid LUT points for " << MakeLabel(key)
        << std::endl;
      ++nFailedCalibrations;
      continue;
    }

    // ----------------------------------------------------------------------
    // Store the discrete LUT points independently of the success of the
    // linear parametrization.  The discrete table is therefore always
    // available as a calibration cross-check / fallback.
    // ----------------------------------------------------------------------
    treeBar = key.bar;
    treeVth = key.vth;
    treeVov = key.vov100/100.;
    snprintf(treeSide,sizeof(treeSide),"%s",key.side.c_str());

    for(const LookupPoint& point : points)
    {
      const double chi2ndf = point.ndf > 0 ? point.chi2/point.ndf : 0.;

      pointsPayload
        << key.bar << "\t"
        << key.side << "\t"
        << key.vth << "\t"
        << std::fixed << std::setprecision(2) << key.vov100/100. << "\t"
        << std::setprecision(6)
        << point.eMin << "\t"
        << point.eMax << "\t"
        << point.eCenter << "\t"
        << point.entries << "\t"
        << point.rawMean << "\t"
        << point.rawMeanError << "\t"
        << point.rawRMS << "\t"
        << point.mean << "\t"
        << point.meanError << "\t"
        << point.sigma << "\t"
        << point.sigmaError << "\t"
        << point.chi2 << "\t"
        << point.ndf << "\t"
        << chi2ndf
        << "\n";

      treeEMin = point.eMin;
      treeEMax = point.eMax;
      treeECenter = point.eCenter;
      treeEntries = point.entries;
      treeRawMean = point.rawMean;
      treeRawMeanError = point.rawMeanError;
      treeRawRMS = point.rawRMS;
      treeGausMean = point.mean;
      treeGausMeanError = point.meanError;
      treeGausSigma = point.sigma;
      treeGausSigmaError = point.sigmaError;
      treePointChi2 = point.chi2;
      treePointNdf = point.ndf;
      pointsTree->Fill();
    }

    TGraphErrors* lookupGraph = BuildLookupGraph(points,key);
    if(rootDirectory && lookupGraph)
    {
      rootDirectory->cd();
      lookupGraph->Write("",TObject::kOverwrite);
    }

    const std::string channelPlotDir = Form(
      "%s/bar%02d/%s/th%02d",
      plotDirBase.c_str(),
      key.bar,
      key.side.c_str(),
      key.vth
    );

    if(static_cast<int>(points.size()) < minLookupPointsForLinearFit)
    {
      std::cerr
        << "[WARNING] Too few valid LUT points for linear fit: " << MakeLabel(key)
        << ": " << points.size()
        << " < " << minLookupPointsForLinearFit
        << std::endl;

      LinearFitResult noFitResult;
      SaveLookupCanvas(
        objects.h2SlopeVsEnergy,
        objects.p1SlopeVsEnergy,
        lookupGraph,
        nullptr,
        noFitResult,
        key,
        fitEnergyMin,
        fitEnergyMax,
        channelPlotDir
      );

      delete lookupGraph;
      ++nFailedCalibrations;
      continue;
    }

    TF1* linearFit = nullptr;
    LinearFitResult fitResult = FitLookupGraph(
      lookupGraph,
      key,
      points.front().eCenter,
      points.back().eCenter,
      linearFit
    );

    if(!fitResult.valid || !linearFit)
    {
      std::cerr << "[WARNING] Linear LUT fit failed for " << MakeLabel(key) << std::endl;

      LinearFitResult noFitResult;
      SaveLookupCanvas(
        objects.h2SlopeVsEnergy,
        objects.p1SlopeVsEnergy,
        lookupGraph,
        nullptr,
        noFitResult,
        key,
        fitEnergyMin,
        fitEnergyMax,
        channelPlotDir
      );

      delete lookupGraph;
      ++nFailedCalibrations;
      continue;
    }

    TGraphErrors* residualGraph = BuildResidualGraph(points,linearFit,key);

    const double fitChi2Ndf = fitResult.ndf > 0 ? fitResult.chi2/fitResult.ndf : 0.;

    fitPayload
      << key.bar << "\t"
      << key.side << "\t"
      << key.vth << "\t"
      << std::fixed << std::setprecision(2) << key.vov100/100. << "\t"
      << std::setprecision(8)
      << fitResult.nPoints << "\t"
      << fitResult.fitMin << "\t"
      << fitResult.fitMax << "\t"
      << fitResult.p0 << "\t"
      << fitResult.p0Error << "\t"
      << fitResult.p1 << "\t"
      << fitResult.p1Error << "\t"
      << fitResult.chi2 << "\t"
      << fitResult.ndf << "\t"
      << fitChi2Ndf
      << "\n";

    treeNPoints = fitResult.nPoints;
    treeFitMin = fitResult.fitMin;
    treeFitMax = fitResult.fitMax;
    treeP0 = fitResult.p0;
    treeP0Error = fitResult.p0Error;
    treeP1 = fitResult.p1;
    treeP1Error = fitResult.p1Error;
    treeFitChi2 = fitResult.chi2;
    treeFitNdf = fitResult.ndf;
    fitsTree->Fill();

    if(rootDirectory)
    {
      rootDirectory->cd();
      linearFit->Write("",TObject::kOverwrite);
      if(residualGraph)
        residualGraph->Write("",TObject::kOverwrite);
    }

    SaveLookupCanvas(
      objects.h2SlopeVsEnergy,
      objects.p1SlopeVsEnergy,
      lookupGraph,
      linearFit,
      fitResult,
      key,
      fitEnergyMin,
      fitEnergyMax,
      channelPlotDir
    );

    SaveResidualCanvas(
      residualGraph,
      key,
      fitEnergyMin,
      fitEnergyMax,
      channelPlotDir
    );

    std::cout
      << "[LUT] " << MakeLabel(key)
      << " : S(E) = (" << fitResult.p0 << " +/- " << fitResult.p0Error << ")"
      << " + (" << fitResult.p1 << " +/- " << fitResult.p1Error << ") * E"
      << " ; chi2/ndf = " << fitChi2Ndf
      << " ; points = " << fitResult.nPoints
      << std::endl;

    ++nSuccessfulCalibrations;

    delete residualGraph;
    delete linearFit;
    delete lookupGraph;
  }

  // ========================================================================
  // Store configuration metadata in ROOT file
  // ========================================================================
  outFile->cd();

  TObjString metadata(Form(
    "ith1=%d;DACToMicroAmpere=%.9g;energyBins=%d;energyMin=%.9g;energyMax=%.9g;"
    "fitEnergyMax=%.9g;minEntriesPerEnergyBin=%d;gaussianFitNSigma=%.9g;"
    "minimumDeltaTime_ns=%.9g;rawTBT=1",
    ith1,
    DACToMicroAmpere,
    nEnergyBins,
    energyMin,
    energyMax,
    fitEnergyMaxCfg,
    minEntriesPerEnergyBin,
    gaussianFitNSigma,
    minimumDeltaTime_ns
  ));
  metadata.Write("slopeLookupConfiguration");

  pointsTree->Write("",TObject::kOverwrite);
  fitsTree->Write("",TObject::kOverwrite);

  // ========================================================================
  // Summary
  // ========================================================================
  std::cout
    << "\n============================================================\n"
    << " slopeLookupCharacterization summary\n"
    << "------------------------------------------------------------\n"
    << " Input events:              " << nInputEvents << "\n"
    << " Selected events:           " << nSelectedEvents << "\n"
    << " Valid L slope entries:     " << nValidSlopeL << "\n"
    << " Valid R slope entries:     " << nValidSlopeR << "\n"
    << " Successful calibrations:   " << nSuccessfulCalibrations << "\n"
    << " Failed calibrations:       " << nFailedCalibrations << "\n"
    << " ROOT output:               " << outFileName << "\n"
    << " Fit payload:               " << fitPayloadFileName << "\n"
    << " Point payload:             " << pointsPayloadFileName << "\n"
    << " Plot directory:            " << plotDirBase << "\n"
    << "============================================================"
    << std::endl;

  fitPayload.close();
  pointsPayload.close();

  outFile->Close();
  inFile->Close();

  // ROOT hist/profile objects were detached from files; clean them explicitly.
  for(auto& item : channelObjects)
  {
    delete item.second.h2SlopeVsEnergy;
    delete item.second.p1SlopeVsEnergy;
  }

  for(auto& sideItem : ranges)
  {
    for(auto& rangeItem : sideItem.second)
      delete rangeItem.second;
  }

  return 0;
}
