#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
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
#include <numeric>
#include <string>
#include <vector>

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

struct ChannelPoint
{
  int bar = -1;
  SigmaResult caseA;
  SigmaResult caseB;
  SigmaResult caseC;
};

struct ChannelStats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
};

ChannelStats ComputeStats(const std::vector<double>& values)
{
  ChannelStats stats;
  std::vector<double> valid;

  for(const double value : values)
    if(std::isfinite(value))
      valid.push_back(value);

  stats.n = static_cast<int>(valid.size());
  if(stats.n == 0) return stats;

  stats.mean = std::accumulate(valid.begin(),valid.end(),0.) /
               static_cast<double>(stats.n);

  double variance = 0.;
  for(const double value : valid)
    variance += (value-stats.mean)*(value-stats.mean);

  variance /= static_cast<double>(stats.n);
  stats.rms = std::sqrt(std::max(0.,variance));

  return stats;
}

std::string BuildHistogramName(const std::string& caseName,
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

SigmaResult ReadStoredGaussianFit(TFile* inputFile,
                                  const std::string& histogramName)
{
  SigmaResult result;
  if(!inputFile) return result;

  const std::string fitName = "f_" + histogramName + "_gaus";

  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(fitName.c_str()));

  if(!fit)
  {
    TH1* histogram = dynamic_cast<TH1*>(inputFile->Get(histogramName.c_str()));
    if(histogram)
      fit = histogram->GetFunction(fitName.c_str());
  }

  if(!fit || fit->GetNpar() < 3)
    return result;

  result.mean = fit->GetParameter(1);
  result.meanError = fit->GetParError(1);
  result.sigma = std::abs(fit->GetParameter(2));
  result.sigmaError = std::abs(fit->GetParError(2));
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

SigmaResult RefitHistogram(TH1* inputHistogram,
                           const std::string& histogramName)
{
  SigmaResult result;

  if(!inputHistogram || inputHistogram->GetEntries() < 10.)
    return result;

  TH1* histogram =
    dynamic_cast<TH1*>(
      inputHistogram->Clone(Form("h_tmpResolutionFit_%s",
                                 histogramName.c_str()))
    );

  if(!histogram) return result;

  histogram->SetDirectory(nullptr);

  const double initialMean = histogram->GetMean();
  const double initialRMS = histogram->GetRMS();

  if(!std::isfinite(initialMean) ||
     !std::isfinite(initialRMS) ||
     initialRMS <= 0.)
  {
    delete histogram;
    return result;
  }

  histogram->GetXaxis()->SetRangeUser(initialMean-5.*initialRMS,
                                      initialMean+5.*initialRMS);

  const int peakBin = histogram->GetMaximumBin();
  const double peakX = histogram->GetXaxis()->GetBinCenter(peakBin);
  const double sigmaGuess = histogram->GetRMS();

  double xmin = std::max(peakX-sigmaGuess,
                         histogram->GetXaxis()->GetXmin());

  double xmax = std::min(peakX+sigmaGuess,
                         histogram->GetXaxis()->GetXmax());

  if(!(xmax > xmin))
  {
    delete histogram;
    return result;
  }

  TF1* fit =
    new TF1(Form("f_tmpResolution_%s",histogramName.c_str()),
            "gaus",xmin,xmax);

  fit->SetParameters(histogram->GetMaximum(),
                     peakX,
                     sigmaGuess);

  TFitResultPtr fitResult = histogram->Fit(fit,"QRSN");

  if(static_cast<int>(fitResult) == 0)
  {
    result.mean = fit->GetParameter(1);
    result.meanError = fit->GetParError(1);
    result.sigma = std::abs(fit->GetParameter(2));
    result.sigmaError = std::abs(fit->GetParError(2));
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

SigmaResult ExtractSigma(TFile* inputFile,
                         const std::string& histogramName)
{
  SigmaResult result =
    ReadStoredGaussianFit(inputFile,histogramName);

  if(result.valid)
    return result;

  TH1* histogram =
    dynamic_cast<TH1*>(inputFile->Get(histogramName.c_str()));

  if(!histogram)
  {
    std::cerr << "[MISSING HISTOGRAM] "
              << histogramName << std::endl;
    return result;
  }

  result = RefitHistogram(histogram,histogramName);

  if(!result.valid)
    std::cerr << "[SKIP] Could not determine sigma for "
              << histogramName << std::endl;

  return result;
}

std::vector<ChannelPoint> CollectSidePoints(TFile* inputFile,
                                            const std::string& side,
                                            const int firstBar,
                                            const int lastBar,
                                            const double Vov,
                                            const int ith2,
                                            const int energyBin)
{
  std::vector<ChannelPoint> points;

  for(int bar = firstBar; bar <= lastBar; ++bar)
  {
    ChannelPoint point;
    point.bar = bar;

    point.caseA =
      ExtractSigma(inputFile,
                   BuildHistogramName("A",side,bar,Vov,ith2,energyBin));

    point.caseB =
      ExtractSigma(inputFile,
                   BuildHistogramName("B",side,bar,Vov,ith2,energyBin));

    point.caseC =
      ExtractSigma(inputFile,
                   BuildHistogramName("C",side,bar,Vov,ith2,energyBin));

    if(!(point.caseA.valid &&
         point.caseB.valid &&
         point.caseC.valid))
    {
      std::cerr << "[SKIP BAR] side " << side
                << ", bar " << bar
                << ": at least one A/B/C sigma is invalid."
                << std::endl;
      continue;
    }

    points.push_back(point);
  }

  return points;
}

std::vector<double> GetSigmaValues(const std::vector<ChannelPoint>& points,
                                   const std::string& caseName)
{
  std::vector<double> values;

  for(const auto& point : points)
  {
    if(caseName == "A") values.push_back(point.caseA.sigma);
    if(caseName == "B") values.push_back(point.caseB.sigma);
    if(caseName == "C") values.push_back(point.caseC.sigma);
  }

  return values;
}

std::vector<double> GetDifferenceValues(const std::vector<ChannelPoint>& points,
                                        const std::string& pair)
{
  std::vector<double> values;

  for(const auto& point : points)
  {
    if(pair == "AB") values.push_back(point.caseA.sigma-point.caseB.sigma);
    if(pair == "AC") values.push_back(point.caseA.sigma-point.caseC.sigma);
    if(pair == "BC") values.push_back(point.caseB.sigma-point.caseC.sigma);
  }

  return values;
}

TGraphErrors* BuildSigmaGraph(const std::vector<ChannelPoint>& points,
                              const std::string& caseName,
                              const std::string& name)
{
  TGraphErrors* graph = new TGraphErrors();
  graph->SetName(name.c_str());

  int i = 0;

  for(const auto& point : points)
  {
    const SigmaResult* result = nullptr;

    if(caseName == "A") result = &point.caseA;
    if(caseName == "B") result = &point.caseB;
    if(caseName == "C") result = &point.caseC;

    if(!result || !result->valid) continue;

    graph->SetPoint(i,point.bar,result->sigma);
    graph->SetPointError(i,0.,result->sigmaError);
    ++i;
  }

  return graph;
}

TGraphErrors* BuildDifferenceGraph(const std::vector<ChannelPoint>& points,
                                   const std::string& pair,
                                   const std::string& name)
{
  TGraphErrors* graph = new TGraphErrors();
  graph->SetName(name.c_str());

  int i = 0;

  for(const auto& point : points)
  {
    const SigmaResult* first = nullptr;
    const SigmaResult* second = nullptr;

    if(pair == "AB")
    {
      first = &point.caseA;
      second = &point.caseB;
    }

    if(pair == "AC")
    {
      first = &point.caseA;
      second = &point.caseC;
    }

    if(pair == "BC")
    {
      first = &point.caseB;
      second = &point.caseC;
    }

    if(!first || !second || !first->valid || !second->valid)
      continue;

    const double difference = first->sigma-second->sigma;

    const double error =
      std::sqrt(first->sigmaError*first->sigmaError +
                second->sigmaError*second->sigmaError);

    graph->SetPoint(i,point.bar,difference);
    graph->SetPointError(i,0.,error);
    ++i;
  }

  return graph;
}

std::pair<double,double> DetermineSigmaYRange(
    const std::vector<ChannelPoint>& pointsL,
    const std::vector<ChannelPoint>& pointsR)
{
  double ymin = std::numeric_limits<double>::max();
  double ymax = -std::numeric_limits<double>::max();

  const std::vector<const std::vector<ChannelPoint>*> groups =
  {
    &pointsL,
    &pointsR
  };

  for(const auto* group : groups)
  {
    for(const auto& point : *group)
    {
      const SigmaResult results[3] =
      {
        point.caseA,
        point.caseB,
        point.caseC
      };

      for(const auto& result : results)
      {
        ymin = std::min(ymin,result.sigma-result.sigmaError);
        ymax = std::max(ymax,result.sigma+result.sigmaError);
      }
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

std::pair<double,double> DetermineDifferenceYRange(
    const std::vector<ChannelPoint>& pointsL,
    const std::vector<ChannelPoint>& pointsR)
{
  double ymin = 0.;
  double ymax = 0.;

  const std::vector<const std::vector<ChannelPoint>*> groups =
  {
    &pointsL,
    &pointsR
  };

  for(const auto* group : groups)
  {
    for(const auto& point : *group)
    {
      const double diffs[3] =
      {
        point.caseA.sigma-point.caseB.sigma,
        point.caseA.sigma-point.caseC.sigma,
        point.caseB.sigma-point.caseC.sigma
      };

      const double errors[3] =
      {
        std::sqrt(point.caseA.sigmaError*point.caseA.sigmaError +
                  point.caseB.sigmaError*point.caseB.sigmaError),

        std::sqrt(point.caseA.sigmaError*point.caseA.sigmaError +
                  point.caseC.sigmaError*point.caseC.sigmaError),

        std::sqrt(point.caseB.sigmaError*point.caseB.sigmaError +
                  point.caseC.sigmaError*point.caseC.sigmaError)
      };

      for(int i = 0; i < 3; ++i)
      {
        ymin = std::min(ymin,diffs[i]-errors[i]);
        ymax = std::max(ymax,diffs[i]+errors[i]);
      }
    }
  }

  if(!(ymax > ymin))
    return {-10.,10.};

  const double width = ymax-ymin;

  return {
    ymin-0.20*width,
    ymax+0.20*width
  };
}

void StyleSigmaGraphs(TGraphErrors* graphA,
                      TGraphErrors* graphB,
                      TGraphErrors* graphC)
{
  graphA->SetMarkerStyle(20);
  graphA->SetMarkerSize(1.0);
  graphA->SetMarkerColor(kBlue+1);
  graphA->SetLineColor(kBlue+1);
  graphA->SetLineWidth(2);

  graphB->SetMarkerStyle(21);
  graphB->SetMarkerSize(1.0);
  graphB->SetMarkerColor(kRed+1);
  graphB->SetLineColor(kRed+1);
  graphB->SetLineWidth(2);

  graphC->SetMarkerStyle(22);
  graphC->SetMarkerSize(1.1);
  graphC->SetMarkerColor(kGreen+2);
  graphC->SetLineColor(kGreen+2);
  graphC->SetLineWidth(2);
}

void StyleDifferenceGraphs(TGraphErrors* graphAB,
                           TGraphErrors* graphAC,
                           TGraphErrors* graphBC)
{
  graphAB->SetMarkerStyle(20);
  graphAB->SetMarkerSize(1.0);
  graphAB->SetMarkerColor(kBlue+1);
  graphAB->SetLineColor(kBlue+1);
  graphAB->SetLineWidth(2);

  graphAC->SetMarkerStyle(21);
  graphAC->SetMarkerSize(1.0);
  graphAC->SetMarkerColor(kRed+1);
  graphAC->SetLineColor(kRed+1);
  graphAC->SetLineWidth(2);

  graphBC->SetMarkerStyle(22);
  graphBC->SetMarkerSize(1.1);
  graphBC->SetMarkerColor(kGreen+2);
  graphBC->SetLineColor(kGreen+2);
  graphBC->SetLineWidth(2);
}

void DrawSigmaSidePad(TPad* pad,
                      TGraphErrors* graphA,
                      TGraphErrors* graphB,
                      TGraphErrors* graphC,
                      const std::vector<ChannelPoint>& points,
                      const std::string& side,
                      const int ith2,
                      const double Vov,
                      const int firstBar,
                      const int lastBar,
                      const std::pair<double,double>& yRange)
{
  if(!pad) return;

  pad->cd();

  pad->SetLeftMargin(0.13);
  pad->SetRightMargin(0.04);
  pad->SetBottomMargin(0.13);
  pad->SetTopMargin(0.12);
  pad->SetGridy();

  TH1F* frame =
    new TH1F(Form("frame_sigmaResolution_%s_th%02d",side.c_str(),ith2),
             ";bar index;#sigma(#DeltaT) [ps]",
             lastBar-firstBar+1,
             firstBar-0.5,
             lastBar+0.5);

  frame->SetStats(0);
  frame->SetMinimum(yRange.first);
  frame->SetMaximum(yRange.second);
  frame->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
  frame->Draw("AXIS");

  StyleSigmaGraphs(graphA,graphB,graphC);

  graphA->Draw("P SAME");
  graphB->Draw("P SAME");
  graphC->Draw("P SAME");

  const ChannelStats statsA = ComputeStats(GetSigmaValues(points,"A"));
  const ChannelStats statsB = ComputeStats(GetSigmaValues(points,"B"));
  const ChannelStats statsC = ComputeStats(GetSigmaValues(points,"C"));

  TLegend* legend =
    new TLegend(0.31,0.66,0.95,0.88);

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.028);

  legend->AddEntry(
    graphA,
    Form("Raw AWC: #LT#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsA.mean,statsA.rms),
    "pe"
  );

  legend->AddEntry(
    graphB,
    Form("Trim all ch: #LT#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsB.mean,statsB.rms),
    "pe"
  );

  legend->AddEntry(
    graphC,
    Form("Trim L/R ch: #LT#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsC.mean,statsC.rms),
    "pe"
  );

  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);

  latex.DrawLatex(
    0.15,
    0.93,
    Form("Side %s   |   i_{th2} = %d DAC   |   V_{ov} = %.2f V",
         side.c_str(),ith2,Vov)
  );
}

void DrawDifferenceSidePad(TPad* pad,
                           TGraphErrors* graphAB,
                           TGraphErrors* graphAC,
                           TGraphErrors* graphBC,
                           const std::vector<ChannelPoint>& points,
                           const std::string& side,
                           const int ith2,
                           const double Vov,
                           const int firstBar,
                           const int lastBar,
                           const std::pair<double,double>& yRange)
{
  if(!pad) return;

  pad->cd();

  pad->SetLeftMargin(0.13);
  pad->SetRightMargin(0.04);
  pad->SetBottomMargin(0.13);
  pad->SetTopMargin(0.12);
  pad->SetGridy();

  TH1F* frame =
    new TH1F(Form("frame_deltaSigmaResolution_%s_th%02d",side.c_str(),ith2),
             ";bar index;#Delta#sigma(#DeltaT) [ps]",
             lastBar-firstBar+1,
             firstBar-0.5,
             lastBar+0.5);

  frame->SetStats(0);
  frame->SetMinimum(yRange.first);
  frame->SetMaximum(yRange.second);
  frame->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
  frame->Draw("AXIS");

  TLine* zeroLine =
    new TLine(firstBar-0.5,0.,lastBar+0.5,0.);

  zeroLine->SetLineColor(kBlack);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("SAME");

  StyleDifferenceGraphs(graphAB,graphAC,graphBC);

  graphAB->Draw("P SAME");
  graphAC->Draw("P SAME");
  graphBC->Draw("P SAME");

  const ChannelStats statsAB = ComputeStats(GetDifferenceValues(points,"AB"));
  const ChannelStats statsAC = ComputeStats(GetDifferenceValues(points,"AC"));
  const ChannelStats statsBC = ComputeStats(GetDifferenceValues(points,"BC"));

  TLegend* legend =
    new TLegend(0.31,0.66,0.95,0.88);

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.028);

  legend->AddEntry(
    graphAB,
    Form("A-B: #LT#Delta#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsAB.mean,statsAB.rms),
    "pe"
  );

  legend->AddEntry(
    graphAC,
    Form("A-C: #LT#Delta#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsAC.mean,statsAC.rms),
    "pe"
  );

  legend->AddEntry(
    graphBC,
    Form("B-C: #LT#Delta#sigma#GT = %.2f ps, RMS = %.2f ps",
         statsBC.mean,statsBC.rms),
    "pe"
  );

  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);

  latex.DrawLatex(
    0.15,
    0.93,
    Form("Side %s   |   i_{th2} = %d DAC   |   V_{ov} = %.2f V",
         side.c_str(),ith2,Vov)
  );
}

void WriteDetailTSV(const std::vector<ChannelPoint>& pointsL,
                    const std::vector<ChannelPoint>& pointsR,
                    const std::string& outputDir,
                    const int ith2,
                    const double Vov,
                    const int energyBin)
{
  const std::string fileName =
    outputDir +
    Form("/AWC_timingResolutionComparison_th%02d.tsv",ith2);

  std::ofstream output(fileName.c_str());
  output << std::setprecision(12);

  output
    << "bar\tside\tith2\tVov\tenergyBin\t"
    << "sigmaA_ps\tsigmaAErr_ps\t"
    << "sigmaB_ps\tsigmaBErr_ps\t"
    << "sigmaC_ps\tsigmaCErr_ps\t"
    << "deltaSigmaAB_ps\tdeltaSigmaABErr_ps\t"
    << "deltaSigmaAC_ps\tdeltaSigmaACErr_ps\t"
    << "deltaSigmaBC_ps\tdeltaSigmaBCErr_ps\n";

  auto writeSide =
    [&](const std::vector<ChannelPoint>& points,
        const std::string& side)
  {
    for(const auto& point : points)
    {
      const double diffAB = point.caseA.sigma-point.caseB.sigma;
      const double diffAC = point.caseA.sigma-point.caseC.sigma;
      const double diffBC = point.caseB.sigma-point.caseC.sigma;

      const double errAB =
        std::sqrt(point.caseA.sigmaError*point.caseA.sigmaError +
                  point.caseB.sigmaError*point.caseB.sigmaError);

      const double errAC =
        std::sqrt(point.caseA.sigmaError*point.caseA.sigmaError +
                  point.caseC.sigmaError*point.caseC.sigmaError);

      const double errBC =
        std::sqrt(point.caseB.sigmaError*point.caseB.sigmaError +
                  point.caseC.sigmaError*point.caseC.sigmaError);

      output
        << point.bar << '\t'
        << side << '\t'
        << ith2 << '\t'
        << Vov << '\t'
        << energyBin << '\t'
        << point.caseA.sigma << '\t'
        << point.caseA.sigmaError << '\t'
        << point.caseB.sigma << '\t'
        << point.caseB.sigmaError << '\t'
        << point.caseC.sigma << '\t'
        << point.caseC.sigmaError << '\t'
        << diffAB << '\t'
        << errAB << '\t'
        << diffAC << '\t'
        << errAC << '\t'
        << diffBC << '\t'
        << errBC
        << '\n';
    }
  };

  writeSide(pointsL,"L");
  writeSide(pointsR,"R");

  output.close();
}

void plotSigmaDeltaT_AWCComparison(const char* inputFileName)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // --------------------------------------------------------------------------
  // Hard-coded study settings.
  // Change ith2 here if needed.
  // --------------------------------------------------------------------------
  const int ith2 = 32;
  const double Vov = 3.00;
  const int energyBin = 1;

  const int firstBar = 3;
  const int lastBar = 12;

  // --------------------------------------------------------------------------
  // Dedicated output directory
  // --------------------------------------------------------------------------
  const std::string outputDir =
    "/eos/user/c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/"
    "Slope_studies/AWC_refinement_timingComparison";

  gSystem->mkdir(outputDir.c_str(),true);

  TFile* inputFile = TFile::Open(inputFileName,"READ");

  if(!inputFile || inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;
    return;
  }

  const auto pointsL =
    CollectSidePoints(inputFile,"L",firstBar,lastBar,Vov,ith2,energyBin);

  const auto pointsR =
    CollectSidePoints(inputFile,"R",firstBar,lastBar,Vov,ith2,energyBin);

  if(pointsL.empty() || pointsR.empty())
  {
    std::cerr << "[ERROR] No complete A/B/C channel set found." << std::endl;

    inputFile->Close();
    delete inputFile;
    return;
  }

  // --------------------------------------------------------------------------
  // Sigma graphs
  // --------------------------------------------------------------------------
  TGraphErrors* graphAL =
    BuildSigmaGraph(pointsL,"A",Form("g_sigmaDeltaT_A_L_th%02d",ith2));

  TGraphErrors* graphBL =
    BuildSigmaGraph(pointsL,"B",Form("g_sigmaDeltaT_B_L_th%02d",ith2));

  TGraphErrors* graphCL =
    BuildSigmaGraph(pointsL,"C",Form("g_sigmaDeltaT_C_L_th%02d",ith2));

  TGraphErrors* graphAR =
    BuildSigmaGraph(pointsR,"A",Form("g_sigmaDeltaT_A_R_th%02d",ith2));

  TGraphErrors* graphBR =
    BuildSigmaGraph(pointsR,"B",Form("g_sigmaDeltaT_B_R_th%02d",ith2));

  TGraphErrors* graphCR =
    BuildSigmaGraph(pointsR,"C",Form("g_sigmaDeltaT_C_R_th%02d",ith2));

  const auto sigmaYRange =
    DetermineSigmaYRange(pointsL,pointsR);

  TCanvas* sigmaCanvas =
    new TCanvas(
      Form("c_sigmaDeltaT_AWCcomparison_th%02d_Vov%.2f_energyBin%02d",
           ith2,Vov,energyBin),
      "",
      1400,
      650
    );

  TPad* sigmaPadL =
    new TPad("sigmaPadL","",0.,0.,0.5,1.);

  TPad* sigmaPadR =
    new TPad("sigmaPadR","",0.5,0.,1.,1.);

  sigmaPadL->Draw();
  sigmaPadR->Draw();

  DrawSigmaSidePad(sigmaPadL,
                   graphAL,graphBL,graphCL,
                   pointsL,"L",
                   ith2,Vov,
                   firstBar,lastBar,
                   sigmaYRange);

  DrawSigmaSidePad(sigmaPadR,
                   graphAR,graphBR,graphCR,
                   pointsR,"R",
                   ith2,Vov,
                   firstBar,lastBar,
                   sigmaYRange);

  sigmaCanvas->SaveAs(
    Form("%s/%s.png",outputDir.c_str(),sigmaCanvas->GetName())
  );

  sigmaCanvas->SaveAs(
    Form("%s/%s.pdf",outputDir.c_str(),sigmaCanvas->GetName())
  );

  // --------------------------------------------------------------------------
  // Difference graphs
  //
  // Convention:
  //   A-B = sigma_A - sigma_B
  //   A-C = sigma_A - sigma_C
  //   B-C = sigma_B - sigma_C
  // --------------------------------------------------------------------------
  TGraphErrors* graphABL =
    BuildDifferenceGraph(pointsL,"AB",Form("g_deltaSigma_AB_L_th%02d",ith2));

  TGraphErrors* graphACL =
    BuildDifferenceGraph(pointsL,"AC",Form("g_deltaSigma_AC_L_th%02d",ith2));

  TGraphErrors* graphBCL =
    BuildDifferenceGraph(pointsL,"BC",Form("g_deltaSigma_BC_L_th%02d",ith2));

  TGraphErrors* graphABR =
    BuildDifferenceGraph(pointsR,"AB",Form("g_deltaSigma_AB_R_th%02d",ith2));

  TGraphErrors* graphACR =
    BuildDifferenceGraph(pointsR,"AC",Form("g_deltaSigma_AC_R_th%02d",ith2));

  TGraphErrors* graphBCR =
    BuildDifferenceGraph(pointsR,"BC",Form("g_deltaSigma_BC_R_th%02d",ith2));

  const auto differenceYRange =
    DetermineDifferenceYRange(pointsL,pointsR);

  TCanvas* differenceCanvas =
    new TCanvas(
      Form("c_deltaSigmaDeltaT_AWCcomparison_th%02d_Vov%.2f_energyBin%02d",
           ith2,Vov,energyBin),
      "",
      1400,
      650
    );

  TPad* differencePadL =
    new TPad("differencePadL","",0.,0.,0.5,1.);

  TPad* differencePadR =
    new TPad("differencePadR","",0.5,0.,1.,1.);

  differencePadL->Draw();
  differencePadR->Draw();

  DrawDifferenceSidePad(differencePadL,
                        graphABL,graphACL,graphBCL,
                        pointsL,"L",
                        ith2,Vov,
                        firstBar,lastBar,
                        differenceYRange);

  DrawDifferenceSidePad(differencePadR,
                        graphABR,graphACR,graphBCR,
                        pointsR,"R",
                        ith2,Vov,
                        firstBar,lastBar,
                        differenceYRange);

  differenceCanvas->SaveAs(
    Form("%s/%s.png",outputDir.c_str(),differenceCanvas->GetName())
  );

  differenceCanvas->SaveAs(
    Form("%s/%s.pdf",outputDir.c_str(),differenceCanvas->GetName())
  );

  WriteDetailTSV(pointsL,pointsR,outputDir,ith2,Vov,energyBin);

  // --------------------------------------------------------------------------
  // Terminal summary
  // --------------------------------------------------------------------------
  for(const std::string side : {"L","R"})
  {
    const std::vector<ChannelPoint>& points =
      (side == "L") ? pointsL : pointsR;

    const ChannelStats statsA = ComputeStats(GetSigmaValues(points,"A"));
    const ChannelStats statsB = ComputeStats(GetSigmaValues(points,"B"));
    const ChannelStats statsC = ComputeStats(GetSigmaValues(points,"C"));

    const ChannelStats statsAB = ComputeStats(GetDifferenceValues(points,"AB"));
    const ChannelStats statsAC = ComputeStats(GetDifferenceValues(points,"AC"));
    const ChannelStats statsBC = ComputeStats(GetDifferenceValues(points,"BC"));

    std::cout
      << "\n---------------- Side " << side << " ----------------\n"
      << std::fixed << std::setprecision(2)
      << "A raw AWC       : <sigma> = " << statsA.mean
      << " ps, RMS = " << statsA.rms << " ps\n"
      << "B refined all   : <sigma> = " << statsB.mean
      << " ps, RMS = " << statsB.rms << " ps\n"
      << "C refined L/R   : <sigma> = " << statsC.mean
      << " ps, RMS = " << statsC.rms << " ps\n"
      << "A-B             : <Delta sigma> = " << statsAB.mean
      << " ps, RMS = " << statsAB.rms << " ps\n"
      << "A-C             : <Delta sigma> = " << statsAC.mean
      << " ps, RMS = " << statsAC.rms << " ps\n"
      << "B-C             : <Delta sigma> = " << statsBC.mean
      << " ps, RMS = " << statsBC.rms << " ps\n";
  }

  std::cout
    << "\n============================================================\n"
    << "Plots saved in:\n"
    << outputDir
    << "\nDifference convention:\n"
    << "  A-B = sigma_A - sigma_B\n"
    << "  A-C = sigma_A - sigma_C\n"
    << "  B-C = sigma_B - sigma_C\n"
    << "============================================================\n"
    << std::endl;

  delete sigmaPadL;
  delete sigmaPadR;
  delete sigmaCanvas;

  delete differencePadL;
  delete differencePadR;
  delete differenceCanvas;

  delete graphAL;
  delete graphBL;
  delete graphCL;
  delete graphAR;
  delete graphBR;
  delete graphCR;

  delete graphABL;
  delete graphACL;
  delete graphBCL;
  delete graphABR;
  delete graphACR;
  delete graphBCR;

  inputFile->Close();
  delete inputFile;
}

