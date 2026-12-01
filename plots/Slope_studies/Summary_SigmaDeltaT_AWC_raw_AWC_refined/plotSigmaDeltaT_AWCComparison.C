#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TList.h>
#include <TObject.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

struct SigmaPoint
{
  int bar = -1;
  double sigmaA = 0.;
  double sigmaAErr = 0.;
  double sigmaB = 0.;
  double sigmaBErr = 0.;
  double sigmaC = 0.;
  double sigmaCErr = 0.;
};

struct SummaryStats
{
  double mean = 0.;
  double rms = 0.;
};

SummaryStats ComputeStats(const std::vector<double>& values)
{
  SummaryStats stats;
  if(values.empty()) return stats;

  for(const double value : values) stats.mean += value;
  stats.mean /= static_cast<double>(values.size());

  for(const double value : values)
    stats.rms += (value-stats.mean)*(value-stats.mean);

  stats.rms = std::sqrt(stats.rms/static_cast<double>(values.size()));
  return stats;
}


// Recover the Gaussian fit already stored with the Step-2 histogram.
// FitAndSaveHisto uses the name f_<histogramName>_gaus.
bool GetStoredGaussianSigma(
    TFile* inputFile,
    const std::string& histogramName,
    double& sigma,
    double& sigmaError)
{
  sigma = 0.;
  sigmaError = 0.;

  TH1* histogram = dynamic_cast<TH1*>(inputFile->Get(histogramName.c_str()));
  if(histogram == nullptr)
  {
    std::cerr << "[MISSING HISTOGRAM] " << histogramName << std::endl;
    return false;
  }

  const std::string expectedFitName = "f_" + histogramName + "_gaus";
  TF1* fit = histogram->GetFunction(expectedFitName.c_str());

  if(fit == nullptr && histogram->GetListOfFunctions() != nullptr)
  {
    TIter next(histogram->GetListOfFunctions());
    TObject* object = nullptr;

    while((object = next()))
    {
      TF1* candidate = dynamic_cast<TF1*>(object);
      if(candidate == nullptr) continue;

      const std::string fitName = candidate->GetName();
      if(fitName.find("_gaus") != std::string::npos || fitName == "gaus")
      {
        fit = candidate;
        break;
      }
    }
  }

  if(fit == nullptr)
  {
    std::cerr << "[MISSING GAUSSIAN FIT] " << histogramName << std::endl;
    return false;
  }

  if(fit->GetNpar() < 3)
  {
    std::cerr << "[INVALID GAUSSIAN FIT] " << histogramName << std::endl;
    return false;
  }

  sigma = std::abs(fit->GetParameter(2));
  sigmaError = std::abs(fit->GetParError(2));

  return std::isfinite(sigma) && std::isfinite(sigmaError);
}


std::string BuildHistogramName(
    const std::string& caseName,
    const std::string& side,
    const int bar,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  if(caseName == "A")
    return Form("h1_deltaT_t%s_tAveRefCor_lookupCor_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                side.c_str(),bar,Vov,ith2,energyBin);

  if(caseName == "B")
    return Form("h1_deltaT_t%s_tAveRefCor_lookupCor_universalAll_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                side.c_str(),bar,Vov,ith2,energyBin);

  if(caseName == "C")
    return Form("h1_deltaT_t%s_tAveRefCor_lookupCor_universalSides_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                side.c_str(),bar,Vov,ith2,energyBin);

  return "";
}


void DrawSideComparison(
    TFile* inputFile,
    const std::string& side,
    const int firstBar,
    const int lastBar,
    const double Vov,
    const int ith2,
    const int energyBin,
    const std::string& outputDir)
{
  std::vector<SigmaPoint> points;

  // Keep only bars for which all three cases exist.
  for(int bar = firstBar; bar <= lastBar; ++bar)
  {
    SigmaPoint point;
    point.bar = bar;

    const std::string histA = BuildHistogramName("A",side,bar,Vov,ith2,energyBin);
    const std::string histB = BuildHistogramName("B",side,bar,Vov,ith2,energyBin);
    const std::string histC = BuildHistogramName("C",side,bar,Vov,ith2,energyBin);

    const bool validA = GetStoredGaussianSigma(inputFile,histA,point.sigmaA,point.sigmaAErr);
    const bool validB = GetStoredGaussianSigma(inputFile,histB,point.sigmaB,point.sigmaBErr);
    const bool validC = GetStoredGaussianSigma(inputFile,histC,point.sigmaC,point.sigmaCErr);

    if(!(validA && validB && validC))
    {
      std::cerr << "[SKIP BAR] side " << side
                << ", bar " << bar
                << ": at least one case is missing." << std::endl;
      continue;
    }

    points.push_back(point);
  }

  if(points.empty())
  {
    std::cerr << "[ERROR] No valid bars found for side " << side << std::endl;
    return;
  }

  std::vector<double> x, ex;
  std::vector<double> sigmaA, sigmaAErr;
  std::vector<double> sigmaB, sigmaBErr;
  std::vector<double> sigmaC, sigmaCErr;

  for(const SigmaPoint& point : points)
  {
    x.push_back(point.bar);
    ex.push_back(0.);

    sigmaA.push_back(point.sigmaA);
    sigmaAErr.push_back(point.sigmaAErr);

    sigmaB.push_back(point.sigmaB);
    sigmaBErr.push_back(point.sigmaBErr);

    sigmaC.push_back(point.sigmaC);
    sigmaCErr.push_back(point.sigmaCErr);
  }

  const SummaryStats statsA = ComputeStats(sigmaA);
  const SummaryStats statsB = ComputeStats(sigmaB);
  const SummaryStats statsC = ComputeStats(sigmaC);

  std::cout << "\n============================================================\n"
            << "Side " << side << "   ith2 = " << ith2 << " DAC\n"
            << "============================================================\n"
            << std::fixed << std::setprecision(2)
            << "Case A - Slope LUT, raw channel-by-channel AWC"
            << " : mean = " << statsA.mean << " ps, RMS = " << statsA.rms << " ps\n"
            << "Case B - refined AWC, all channels"
            << "             : mean = " << statsB.mean << " ps, RMS = " << statsB.rms << " ps\n"
            << "Case C - refined AWC, separated sides"
            << "          : mean = " << statsC.mean << " ps, RMS = " << statsC.rms << " ps\n"
            << "============================================================\n"
            << std::endl;

  const int nPoints = static_cast<int>(points.size());

  TGraphErrors* graphA = new TGraphErrors(nPoints,x.data(),sigmaA.data(),ex.data(),sigmaAErr.data());
  TGraphErrors* graphB = new TGraphErrors(nPoints,x.data(),sigmaB.data(),ex.data(),sigmaBErr.data());
  TGraphErrors* graphC = new TGraphErrors(nPoints,x.data(),sigmaC.data(),ex.data(),sigmaCErr.data());
 
  graphA->SetName(Form("g_sigmaDeltaT_caseA_%s_th%02d",side.c_str(),ith2));
  graphB->SetName(Form("g_sigmaDeltaT_caseB_%s_th%02d",side.c_str(),ith2));
  graphC->SetName(Form("g_sigmaDeltaT_caseC_%s_th%02d",side.c_str(),ith2));

  graphA->SetLineColor(kBlack);
  graphA->SetMarkerColor(kBlack);
  graphA->SetMarkerStyle(20);
  graphA->SetMarkerSize(1.25);
  graphA->SetLineWidth(2);

  graphB->SetLineColor(kAzure+2);
  graphB->SetMarkerColor(kAzure+2);
  graphB->SetMarkerStyle(21);
  graphB->SetMarkerSize(1.25);
  graphB->SetLineWidth(2);

  graphC->SetLineColor(kRed+1);
  graphC->SetMarkerColor(kRed+1);
  graphC->SetMarkerStyle(22);
  graphC->SetMarkerSize(1.35);
  graphC->SetLineWidth(2);

  double yMin =
    std::min(*std::min_element(sigmaA.begin(),sigmaA.end()),
    std::min(*std::min_element(sigmaB.begin(),sigmaB.end()),
             *std::min_element(sigmaC.begin(),sigmaC.end())));

  double yMax =
    std::max(*std::max_element(sigmaA.begin(),sigmaA.end()),
    std::max(*std::max_element(sigmaB.begin(),sigmaB.end()),
             *std::max_element(sigmaC.begin(),sigmaC.end())));

  double ySpan = yMax-yMin;
  if(ySpan < 1.e-6) ySpan = 10.;

  yMin = std::max(0.,yMin-0.20*ySpan);
  yMax += 0.35*ySpan;

  TCanvas* canvas =
    new TCanvas(Form("c_sigmaDeltaT_AWCcomparison_%s_th%02d",side.c_str(),ith2),
                "",950,750);

  graphA->SetTitle(";DUT bar index;#sigma(#DeltaT) [ps]");
  graphA->Draw("AP");
  graphA->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
  graphA->GetXaxis()->SetNdivisions(lastBar-firstBar+1,false);
  graphA->GetYaxis()->SetRangeUser(yMin,yMax);

  graphA->Draw("AP");
  graphB->Draw("P SAME");
  graphC->Draw("P SAME");

  TLegend* legend = new TLegend(0.31,0.68,0.92,0.89);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.031);

  legend->AddEntry(
    graphA,
    Form("Slope LUT - raw AWC:  mean = %.1f ps, RMS = %.1f ps",
         statsA.mean,statsA.rms),
    "lp"
  );

  legend->AddEntry(
    graphB,
    Form("Refined AWC - all:  mean = %.1f ps, RMS = %.1f ps",
         statsB.mean,statsB.rms),
    "lp"
  );

  legend->AddEntry(graphC,Form("Refined AWC - separated sides:  mean = %.1f ps, RMS = %.1f ps",statsC.mean,statsC.rms),"lp");
    
  legend->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.048);
  latex.DrawLatex(0.16,0.93,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.036);
  latex.DrawLatex(0.255,0.93,"Private work");

  latex.SetTextFont(42);
  latex.SetTextSize(0.033);
  latex.DrawLatex(
    0.16,0.855,
    Form("PKU AA, V_{OV} = %.2f V, i_{th2} = %d DAC",Vov,ith2)
  );

  latex.DrawLatex(
    0.16,0.81,
    Form("%s channels, bars [%d,%d]",side.c_str(),firstBar,lastBar)
  );

  canvas->SetGridx();
  canvas->Modified();
  canvas->Update();

  const std::string baseName =
    outputDir + Form("/sigmaDeltaT_vs_bar_%s_th%02d",side.c_str(),ith2);

  canvas->SaveAs((baseName+".png").c_str());
  canvas->SaveAs((baseName+".pdf").c_str());

  // Save numerical values as TSV.
  const std::string tableName =
    outputDir + Form("/sigmaDeltaT_values_%s_th%02d.tsv",side.c_str(),ith2);

  std::ofstream table(tableName);

  table << "# bar"
        << "\tsigma_caseA_ps"
        << "\tsigmaErr_caseA_ps"
        << "\tsigma_caseB_ps"
        << "\tsigmaErr_caseB_ps"
        << "\tsigma_caseC_ps"
        << "\tsigmaErr_caseC_ps"
        << "\n";

  for(const SigmaPoint& point : points)
  {
    table << point.bar
          << "\t" << point.sigmaA
          << "\t" << point.sigmaAErr
          << "\t" << point.sigmaB
          << "\t" << point.sigmaBErr
          << "\t" << point.sigmaC
          << "\t" << point.sigmaCErr
          << "\n";
  }

  table.close();

  delete legend;
  delete graphA;
  delete graphB;
  delete graphC;
  delete canvas;
}


void plotSigmaDeltaT_AWCComparison(const char* inputFileName)
{
  //setTDRStyle();

  // ==========================================================
  // Hard-coded analysis settings.
  // Change these values here if you want to repeat the study.
  // ==========================================================
  const int ith2 = 32;
  const double Vov = 3.00;
  const int energyBin = 1;

  const int firstBar = 3;
  const int lastBar = 12;

  const std::string outputDir =
    "/eos/user/c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/"
    "Slope_studies/AWC_refinement_timingComparison";

  gSystem->mkdir(outputDir.c_str(),true);

  TFile* inputFile = TFile::Open(inputFileName,"READ");

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input ROOT file: "
              << inputFileName << std::endl;
    return;
  }

  std::cout << "[INFO] Input ROOT file: " << inputFileName
            << "\n[INFO] Output directory: " << outputDir
            << "\n[INFO] ith2 = " << ith2 << " DAC"
            << "\n[INFO] Vov = " << Vov << " V"
            << "\n[INFO] bars = [" << firstBar << "," << lastBar << "]"
            << std::endl;

  DrawSideComparison(
    inputFile,"L",firstBar,lastBar,Vov,ith2,energyBin,outputDir
  );

  DrawSideComparison(
    inputFile,"R",firstBar,lastBar,Vov,ith2,energyBin,outputDir
  );

  inputFile->Close();
  delete inputFile;
}

