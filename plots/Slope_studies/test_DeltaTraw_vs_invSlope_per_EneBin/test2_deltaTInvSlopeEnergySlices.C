#include <TFile.h>
#include <TH2.h>
#include <TProfile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TAxis.h>
#include <TString.h>
#include <TROOT.h>

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <limits>


// ============================================================================
// Result of the linear fit in one energy slice
// ============================================================================

struct SliceFitResult
{
  bool valid = false;

  int vth = -1;
  int slice = -1;

  std::string side;

  double eMin = 0.;
  double eMax = 0.;
  double eCenter = 0.;
  double eHalfWidth = 0.;

  int nValidProfileBins = 0;

  double xFitMin = 0.;
  double xFitMax = 0.;

  double intercept = 0.;
  double interceptError = 0.;

  double slope = 0.;
  double slopeError = 0.;

  double chi2 = 0.;
  double ndf = 0.;

  double significance = 0.;
  double correlation = 0.;
};


// ============================================================================
// Get an object trying different possible names.
//
// This makes the macro robust against small differences in the histogram
// naming convention.
// ============================================================================

template <class T>
T* GetObjectWithFallback(
    TFile* inFile,
    const std::vector<std::string>& names
)
{
  if(!inFile)
    return nullptr;

  for(const auto& name : names)
  {
    TObject* obj =
      inFile->Get(name.c_str());

    if(!obj)
      continue;

    T* casted =
      dynamic_cast<T*>(obj);

    if(casted)
      return casted;
  }

  return nullptr;
}


// ============================================================================
// Determine the X range to be used for the linear fit.
//
// Conditions:
//   1. X must lie inside meanX +/- fitXRMS * RMSX
//   2. profile bin must contain at least minEntriesPerProfileBin events
//
// This avoids fitting tails and nearly empty profile bins.
// ============================================================================

bool DetermineFitRange(
    TH2* h2,
    TProfile* prof,
    const int minEntriesPerProfileBin,
    const double fitXRMS,
    double& xFitMin,
    double& xFitMax,
    int& nValidBins
)
{
  if(!h2 || !prof)
    return false;


  const double meanX =
    h2->GetMean(1);

  const double rmsX =
    h2->GetRMS(1);


  if(!std::isfinite(meanX) ||
     !std::isfinite(rmsX) ||
     rmsX <= 0.)
  {
    return false;
  }


  const double coreMin =
    std::max(
      h2->GetXaxis()->GetXmin(),
      meanX - fitXRMS*rmsX
    );

  const double coreMax =
    std::min(
      h2->GetXaxis()->GetXmax(),
      meanX + fitXRMS*rmsX
    );


  bool firstValidBin = true;

  nValidBins = 0;


  for(int bin = 1;
      bin <= prof->GetNbinsX();
      ++bin)
  {
    const double x =
      prof->GetXaxis()->GetBinCenter(bin);


    if(x < coreMin ||
       x > coreMax)
      continue;


    const double entries =
      prof->GetBinEntries(bin);


    if(entries < minEntriesPerProfileBin)
      continue;


    if(firstValidBin)
    {
      xFitMin =
        prof->GetXaxis()->GetBinLowEdge(bin);

      firstValidBin = false;
    }


    xFitMax =
      prof->GetXaxis()->GetBinUpEdge(bin);

    ++nValidBins;
  }


  if(nValidBins < 4)
    return false;


  if(xFitMax <= xFitMin)
    return false;


  return true;
}


// ============================================================================
// Perform the linear fit of DeltaT raw versus inverse slope
// in one fixed-energy slice.
// ============================================================================

SliceFitResult FitEnergySlice(
    TH2* h2,
    TProfile* prof,
    const int vth,
    const std::string& side,
    const int slice,
    const double eMin,
    const double eMax,
    const int minEntriesPerProfileBin,
    const double fitXRMS,
    TF1*& fitFunction
)
{
  SliceFitResult result;
  result.vth = vth;
  result.side = side;
  result.slice = slice;
  result.eMin = eMin;
  result.eMax = eMax;
  result.eCenter = 0.5*(eMin + eMax);
  result.eHalfWidth = 0.5*(eMax - eMin);

  fitFunction = nullptr;

  if(!h2 || !prof)
    return result;

  result.correlation = h2->GetCorrelationFactor();

  double xFitMin = 0.;
  double xFitMax = 0.;
  int nValidBins = 0;

  const bool validRange =
    DetermineFitRange(
      h2,
      prof,
      minEntriesPerProfileBin,
      fitXRMS,
      xFitMin,
      xFitMax,
      nValidBins
    );


  if(!validRange)
    return result;

  result.xFitMin = xFitMin;
  result.xFitMax = xFitMax;
  result.nValidProfileBins = nValidBins;
 
  fitFunction =
    new TF1(
      Form(
        "f_test2_%s_th%02d_slice%02d",
        side.c_str(),
        vth,
        slice
      ),
      "pol1",
      xFitMin,
      xFitMax
    );


  const int fitStatus =
    prof->Fit(
      fitFunction,
      "QNR"
    );


  if(fitStatus != 0)
  {
    delete fitFunction;
    fitFunction = nullptr;

    return result;
  }

  result.intercept = fitFunction->GetParameter(0);
  result.interceptError = fitFunction->GetParError(0);
  result.slope = fitFunction->GetParameter(1);
  result.slopeError = fitFunction->GetParError(1);
  result.chi2 = fitFunction->GetChisquare();
  result.ndf = fitFunction->GetNDF();
 
  if(result.slopeError > 0.)
  {
    result.significance =
      result.slope /
      result.slopeError;
  }


  result.valid =
    std::isfinite(result.slope) &&
    std::isfinite(result.slopeError);


  return result;
}


// ============================================================================
// Save one individual TH2 + TProfile + fit.
// ============================================================================

void SaveSlicePlot(
    TH2* h2,
    TProfile* prof,
    TF1* fit,
    const SliceFitResult& result,
    const std::string& outputDir
)
{
  if(!h2 || !prof)
    return;


  TCanvas* c =
    new TCanvas(
      Form(
        "c_test2_%s_th%02d_E%.0f_%.0f",
        result.side.c_str(),
        result.vth,
        result.eMin,
        result.eMax
      ),
      "",
      1100,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.14);
  c->SetRightMargin(0.14);
  c->SetBottomMargin(0.13);


  // ------------------------------------------------------------
  // Display X range:
  // mean +/- 5 RMS
  // ------------------------------------------------------------

  const double meanX =
    h2->GetMean(1);

  const double rmsX =
    h2->GetRMS(1);


  if(std::isfinite(meanX) &&
     std::isfinite(rmsX) &&
     rmsX > 0.)
  {
    const double xMin =
      std::max(
        h2->GetXaxis()->GetXmin(),
        meanX - 5.*rmsX
      );

    const double xMax =
      std::min(
        h2->GetXaxis()->GetXmax(),
        meanX + 5.*rmsX
      );

    h2->GetXaxis()->SetRangeUser(
      xMin,
      xMax
    );
  }


  // ------------------------------------------------------------
  // Display Y range:
  // mean +/- 5 RMS
  // ------------------------------------------------------------

  const double meanY =
    h2->GetMean(2);

  const double rmsY =
    h2->GetRMS(2);


  if(std::isfinite(meanY) &&
     std::isfinite(rmsY) &&
     rmsY > 0.)
  {
    h2->GetYaxis()->SetRangeUser(
      meanY - 5.*rmsY,
      meanY + 5.*rmsY
    );
  }


  h2->GetXaxis()->SetTitle(
    prof->GetXaxis()->GetTitle()
  );

  h2->GetYaxis()->SetTitle(
    prof->GetYaxis()->GetTitle()
  );


  h2->GetXaxis()->SetTitleSize(0.050);
  h2->GetYaxis()->SetTitleSize(0.050);

  h2->GetXaxis()->SetLabelSize(0.045);
  h2->GetYaxis()->SetLabelSize(0.045);

  h2->GetYaxis()->SetTitleOffset(1.20);


  h2->Draw("COLZ");


  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  prof->Draw("same");


  if(fit)
  {
    fit->SetLineColor(kRed+1);
    fit->SetLineWidth(3);

    fit->Draw("same");
  }


  // ------------------------------------------------------------
  // Text box
  // ------------------------------------------------------------

  TLatex latex;

  latex.SetNDC();
  latex.SetTextSize(0.035);


  latex.DrawLatex(
    0.17,
    0.88,
    Form(
      "E_{%s}: %.0f - %.0f ADC",
      result.side.c_str(),
      result.eMin,
      result.eMax
    )
  );


  if(result.valid)
  {
    latex.DrawLatex(
      0.17,
      0.83,
      Form(
        "p_{1} = %.3g #pm %.3g ps#upoint#muA/ns",
        result.slope,
        result.slopeError
      )
    );


    latex.DrawLatex(
      0.17,
      0.78,
      Form(
        "p_{1}/#sigma_{p_{1}} = %.2f",
        result.significance
      )
    );


    if(result.ndf > 0.)
    {
      latex.DrawLatex(
        0.17,
        0.73,
        Form(
          "#chi^{2}/ndf = %.2f",
          result.chi2/result.ndf
        )
      );
    }
  }


  c->Modified();
  c->Update();


  c->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      c->GetName()
    )
  );


  delete c;
}


// ============================================================================
// Draw the 8 energy slices in a single 4x2 canvas.
// ============================================================================

void SaveMultiPad(
    const std::vector<TH2*>& histos,
    const std::vector<TProfile*>& profiles,
    const std::vector<TF1*>& fits,
    const std::vector<SliceFitResult>& results,
    const int vth,
    const std::string& side,
    const std::string& outputDir
)
{
  TCanvas* c =
    new TCanvas(
      Form(
        "c_test2_unrolled_%s_th%02d",
        side.c_str(),
        vth
      ),
      "",
      1800,
      900
    );


  c->Divide(4,2);


  const size_t nPlots =
    std::min(
      histos.size(),
      static_cast<size_t>(8)
    );


  for(size_t i = 0;
      i < nPlots;
      ++i)
  {
    c->cd(i+1);


    gPad->SetGridx();
    gPad->SetGridy();

    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.12);
    gPad->SetBottomMargin(0.13);


    TH2* h2 =
      histos[i];

    TProfile* prof =
      profiles[i];


    if(!h2 || !prof)
      continue;


    const double meanX =
      h2->GetMean(1);

    const double rmsX =
      h2->GetRMS(1);


    if(std::isfinite(meanX) &&
       std::isfinite(rmsX) &&
       rmsX > 0.)
    {
      h2->GetXaxis()->SetRangeUser(
        std::max(
          h2->GetXaxis()->GetXmin(),
          meanX - 5.*rmsX
        ),
        std::min(
          h2->GetXaxis()->GetXmax(),
          meanX + 5.*rmsX
        )
      );
    }


    const double meanY =
      h2->GetMean(2);

    const double rmsY =
      h2->GetRMS(2);


    if(std::isfinite(meanY) &&
       std::isfinite(rmsY) &&
       rmsY > 0.)
    {
      h2->GetYaxis()->SetRangeUser(
        meanY - 5.*rmsY,
        meanY + 5.*rmsY
      );
    }


    h2->Draw("COLZ");


    prof->SetMarkerStyle(20);
    prof->SetMarkerSize(0.55);
    prof->SetMarkerColor(kBlack);
    prof->SetLineColor(kBlack);

    prof->Draw("same");


    if(i < fits.size() &&
       fits[i])
    {
      fits[i]->SetLineColor(kRed+1);
      fits[i]->SetLineWidth(2);

      fits[i]->Draw("same");
    }


    TLatex latex;

    latex.SetNDC();
    latex.SetTextSize(0.050);


    if(i < results.size())
    {
      latex.DrawLatex(
        0.16,
        0.88,
        Form(
          "%.0f < E < %.0f ADC",
          results[i].eMin,
          results[i].eMax
        )
      );


      if(results[i].valid)
      {
        latex.DrawLatex(
          0.16,
          0.81,
          Form(
            "p_{1}=%.2g#pm%.1g",
            results[i].slope,
            results[i].slopeError
          )
        );
      }
    }
  }


  c->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      c->GetName()
    )
  );


  delete c;
}


// ============================================================================
// Fit the global, non-energy-sliced profile.
//
// This is used only as a reference in the summary plot.
// ============================================================================

bool GetGlobalSlope(
    TFile* inFile,
    const std::string& profileName,
    double& slope,
    double& slopeError
)
{
  slope = 0.;
  slopeError = 0.;


  TProfile* prof =
    dynamic_cast<TProfile*>(
      inFile->Get(
        profileName.c_str()
      )
    );


  if(!prof)
    return false;


  int firstBin = -1;
  int lastBin = -1;


  for(int bin = 1;
      bin <= prof->GetNbinsX();
      ++bin)
  {
    if(prof->GetBinEntries(bin) < 20)
      continue;


    if(firstBin < 0)
      firstBin = bin;

    lastBin = bin;
  }


  if(firstBin < 0 ||
     lastBin < 0 ||
     lastBin <= firstBin)
  {
    return false;
  }


  const double xMin =
    prof->GetXaxis()->GetBinLowEdge(
      firstBin
    );

  const double xMax =
    prof->GetXaxis()->GetBinUpEdge(
      lastBin
    );


  TF1 fit(
    "f_globalSlope_tmp",
    "pol1",
    xMin,
    xMax
  );


  const int status =
    prof->Fit(
      &fit,
      "QNR"
    );


  if(status != 0)
    return false;


  slope =
    fit.GetParameter(1);

  slopeError =
    fit.GetParError(1);


  return
    std::isfinite(slope) &&
    std::isfinite(slopeError);
}


// ============================================================================
// Summary of p1 = dDeltaT/d(1/S) versus energy.
//
// L = red
// R = blue
//
// Dashed horizontal lines = global, non-energy-sliced slope.
// ============================================================================

void SaveSlopeSummary(
    const std::vector<SliceFitResult>& resultsL,
    const std::vector<SliceFitResult>& resultsR,
    const int vth,
    const bool validGlobalL,
    const double globalSlopeL,
    const bool validGlobalR,
    const double globalSlopeR,
    const std::string& outputDir
)
{
  TGraphErrors* gL =
    new TGraphErrors();

  TGraphErrors* gR =
    new TGraphErrors();


  gL->SetName(
    Form(
      "g_test2_slopeVsEnergy_L_th%02d",
      vth
    )
  );

  gR->SetName(
    Form(
      "g_test2_slopeVsEnergy_R_th%02d",
      vth
    )
  );


  double globalYMin =
    std::numeric_limits<double>::max();

  double globalYMax =
    -std::numeric_limits<double>::max();


  int iL = 0;

  for(const auto& r : resultsL)
  {
    if(!r.valid)
      continue;


    gL->SetPoint(
      iL,
      r.eCenter,
      r.slope
    );

    gL->SetPointError(
      iL,
      r.eHalfWidth,
      r.slopeError
    );


    globalYMin =
      std::min(
        globalYMin,
        r.slope-r.slopeError
      );

    globalYMax =
      std::max(
        globalYMax,
        r.slope+r.slopeError
      );


    ++iL;
  }


  int iR = 0;

  for(const auto& r : resultsR)
  {
    if(!r.valid)
      continue;


    gR->SetPoint(
      iR,
      r.eCenter,
      r.slope
    );

    gR->SetPointError(
      iR,
      r.eHalfWidth,
      r.slopeError
    );


    globalYMin =
      std::min(
        globalYMin,
        r.slope-r.slopeError
      );

    globalYMax =
      std::max(
        globalYMax,
        r.slope+r.slopeError
      );


    ++iR;
  }


  // Always include zero in the displayed range
  globalYMin =
    std::min(
      globalYMin,
      0.
    );

  globalYMax =
    std::max(
      globalYMax,
      0.
    );


  if(validGlobalL)
  {
    globalYMin =
      std::min(
        globalYMin,
        globalSlopeL
      );

    globalYMax =
      std::max(
        globalYMax,
        globalSlopeL
      );
  }


  if(validGlobalR)
  {
    globalYMin =
      std::min(
        globalYMin,
        globalSlopeR
      );

    globalYMax =
      std::max(
        globalYMax,
        globalSlopeR
      );
  }


  if(iL == 0 && iR == 0)
  {
    delete gL;
    delete gR;

    return;
  }


  double span =
    globalYMax -
    globalYMin;


  if(span <= 0.)
    span = 1.;


  const double margin =
    0.15*span;


  const double yMinPlot =
    globalYMin - margin;

  const double yMaxPlot =
    globalYMax + margin;


  // ------------------------------------------------------------
  // Style
  // ------------------------------------------------------------

  gL->SetMarkerStyle(20);
  gL->SetMarkerSize(1.1);
  gL->SetMarkerColor(kRed+1);
  gL->SetLineColor(kRed+1);


  gR->SetMarkerStyle(21);
  gR->SetMarkerSize(1.1);
  gR->SetMarkerColor(kBlue+1);
  gR->SetLineColor(kBlue+1);


  TCanvas* c =
    new TCanvas(
      Form(
        "c_test2_slopeVsEnergy_th%02d",
        vth
      ),
      "",
      1000,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.16);
  c->SetBottomMargin(0.13);


  TGraphErrors* gAxis =
    (iL > 0) ?
      gL :
      gR;


  gAxis->SetTitle(
    ";Energy [ADC];"
    "d#LT#DeltaT_{raw}#GT/d(1/S) [ps#upoint#muA/ns]"
  );


  if(iL > 0)
    gL->Draw("AP");
  else
    gR->Draw("AP");


  gAxis->GetYaxis()->SetRangeUser(
    yMinPlot,
    yMaxPlot
  );


  gAxis->GetXaxis()->SetLimits(
    330.,
    770.
  );


  gAxis->GetXaxis()->SetTitleSize(0.05);
  gAxis->GetYaxis()->SetTitleSize(0.05);

  gAxis->GetXaxis()->SetLabelSize(0.045);
  gAxis->GetYaxis()->SetLabelSize(0.045);

  gAxis->GetYaxis()->SetTitleOffset(1.40);
  gAxis->GetXaxis()->SetTitleOffset(1.10);


  if(iR > 0 && gAxis != gR)
    gR->Draw("P SAME");

  if(iL > 0 && gAxis != gL)
    gL->Draw("P SAME");


  // ------------------------------------------------------------
  // Zero line
  // ------------------------------------------------------------

  TLine* zeroLine =
    new TLine(
      350.,
      0.,
      750.,
      0.
    );

  zeroLine->SetLineColor(kBlack);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);

  zeroLine->Draw("same");


  // ------------------------------------------------------------
  // Global slopes
  // ------------------------------------------------------------

  TLine* globalLineL = nullptr;
  TLine* globalLineR = nullptr;


  if(validGlobalL)
  {
    globalLineL =
      new TLine(
        350.,
        globalSlopeL,
        750.,
        globalSlopeL
      );

    globalLineL->SetLineColor(kRed+1);
    globalLineL->SetLineStyle(7);
    globalLineL->SetLineWidth(2);

    globalLineL->Draw("same");
  }


  if(validGlobalR)
  {
    globalLineR =
      new TLine(
        350.,
        globalSlopeR,
        750.,
        globalSlopeR
      );

    globalLineR->SetLineColor(kBlue+1);
    globalLineR->SetLineStyle(7);
    globalLineR->SetLineWidth(2);

    globalLineR->Draw("same");
  }


  // ------------------------------------------------------------
  // Legend
  // ------------------------------------------------------------

  TLegend* leg =
    new TLegend(
      0.60,
      0.68,
      0.88,
      0.88
    );


  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.038);


  if(iL > 0)
    leg->AddEntry(
      gL,
      "Side L: energy slices",
      "pe"
    );


  if(iR > 0)
    leg->AddEntry(
      gR,
      "Side R: energy slices",
      "pe"
    );


  if(globalLineL)
    leg->AddEntry(
      globalLineL,
      "Side L: global fit",
      "l"
    );


  if(globalLineR)
    leg->AddEntry(
      globalLineR,
      "Side R: global fit",
      "l"
    );


  leg->Draw();


  TLatex latex;

  latex.SetNDC();
  latex.SetTextSize(0.040);

  latex.DrawLatex(
    0.18,
    0.88,
    Form(
      "i_{th2} = %d DAC",
      vth
    )
  );


  c->Modified();
  c->Update();


  c->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      c->GetName()
    )
  );


  delete leg;
  delete zeroLine;

  if(globalLineL)
    delete globalLineL;

  if(globalLineR)
    delete globalLineR;

  delete c;

  delete gL;
  delete gR;
}





// ============================================================================
// Robust statistics helpers
// ============================================================================

double GetMedian(std::vector<double> values)
{
  if(values.empty())
    return 0.;

  std::sort(
    values.begin(),
    values.end()
  );

  const size_t n =
    values.size();

  if(n % 2 == 0)
  {
    return 0.5*
      (
        values[n/2 - 1] +
        values[n/2]
      );
  }

  return values[n/2];
}


// ============================================================================

double GetMAD(
    const std::vector<double>& values,
    const double median
)
{
  if(values.empty())
    return 0.;

  std::vector<double> deviations;

  deviations.reserve(
    values.size()
  );

  for(const double value : values)
  {
    deviations.push_back(
      std::abs(value-median)
    );
  }

  return GetMedian(
    deviations
  );
}

struct ThresholdSummaryResult
{
  bool valid = false;

  int vth = -1;
  std::string side;

  int nValidSlices = 0;

  double medianSlope = 0.;
  double madSlope = 0.;

  double medianCorrelation = 0.;
  double madCorrelation = 0.;

  double sharedT1Prediction = 0.;

  double kappa = 0.;
  double kappaSpread = 0.;
};


// ============================================================================
// Build threshold summary from all valid energy slices
// ============================================================================

ThresholdSummaryResult BuildThresholdSummary(
    const std::vector<SliceFitResult>& results,
    const int vth,
    const std::string& side
)
{
  ThresholdSummaryResult summary;

  summary.vth =
    vth;

  summary.side =
    side;


  std::vector<double> slopes;
  std::vector<double> correlations;


  for(const auto& result : results)
  {
    if(!result.valid)
      continue;

    if(std::isfinite(result.slope))
    {
      slopes.push_back(
        result.slope
      );
    }

    if(std::isfinite(result.correlation))
    {
      correlations.push_back(
        result.correlation
      );
    }
  }


  if(slopes.empty())
    return summary;


  summary.nValidSlices =
    static_cast<int>(
      slopes.size()
    );


  // ============================================================
  // Median slope and slice-to-slice spread
  // ============================================================

  summary.medianSlope =
    GetMedian(slopes);

  summary.madSlope =
    GetMAD(
      slopes,
      summary.medianSlope
    );


  // ============================================================
  // Median Pearson correlation
  // ============================================================

  if(!correlations.empty())
  {
    summary.medianCorrelation =
      GetMedian(correlations);

    summary.madCorrelation =
      GetMAD(
        correlations,
        summary.medianCorrelation
      );
  }


  // ============================================================
  // Shared-t1 prediction
  //
  // p1 = -1000 * DeltaI
  // DeltaI = 0.313 * (ith2 - ith1)
  //
  // ith1 = 10 DAC
  // ============================================================

  const double DACToMicroAmpere =
    0.313;

  const int ith1 =
    10;


  const double deltaI_uA =
    DACToMicroAmpere *
    static_cast<double>(
      vth - ith1
    );


  summary.sharedT1Prediction =
    -1000.*deltaI_uA;


  // ============================================================
  // Kappa:
  //
  // measured negative slope /
  // maximum shared-t1 slope
  // ============================================================

  if(summary.sharedT1Prediction != 0.)
  {
    summary.kappa =
      summary.medianSlope /
      summary.sharedT1Prediction;

    summary.kappaSpread =
      summary.madSlope /
      std::abs(
        summary.sharedT1Prediction
      );
  }


  summary.valid = true;

  return summary;
}




// ============================================================================
// Summary:
// median slice slope versus threshold
//
// L = red
// R = blue
// black dashed = pure shared-t1 prediction
// ============================================================================

void SaveMedianSlopeVsThreshold(
    const std::vector<ThresholdSummaryResult>& resultsL,
    const std::vector<ThresholdSummaryResult>& resultsR,
    const std::string& outputDir
)
{
  TGraphErrors* gL =
    new TGraphErrors();

  TGraphErrors* gR =
    new TGraphErrors();

  TGraph* gExpected =
    new TGraph();


  double yMin =
    std::numeric_limits<double>::max();

  double yMax =
    -std::numeric_limits<double>::max();


  int iL = 0;

  for(const auto& result : resultsL)
  {
    if(!result.valid)
      continue;

    gL->SetPoint(
      iL,
      result.vth,
      result.medianSlope
    );

    gL->SetPointError(
      iL,
      0.,
      result.madSlope
    );

    yMin =
      std::min(
        yMin,
        result.medianSlope-result.madSlope
      );

    yMax =
      std::max(
        yMax,
        result.medianSlope+result.madSlope
      );

    ++iL;
  }


  int iR = 0;

  for(const auto& result : resultsR)
  {
    if(!result.valid)
      continue;

    gR->SetPoint(
      iR,
      result.vth,
      result.medianSlope
    );

    gR->SetPointError(
      iR,
      0.,
      result.madSlope
    );

    yMin =
      std::min(
        yMin,
        result.medianSlope-result.madSlope
      );

    yMax =
      std::max(
        yMax,
        result.medianSlope+result.madSlope
      );

    ++iR;
  }


  // Expected pure shared-t1 line
  int iExpected = 0;

  for(const auto& result : resultsL)
  {
    if(!result.valid)
      continue;

    gExpected->SetPoint(
      iExpected,
      result.vth,
      result.sharedT1Prediction
    );

    yMin =
      std::min(
        yMin,
        result.sharedT1Prediction
      );

    yMax =
      std::max(
        yMax,
        result.sharedT1Prediction
      );

    ++iExpected;
  }


  yMax =
    std::max(
      yMax,
      0.
    );

  yMin =
    std::min(
      yMin,
      0.
    );


  const double span =
    yMax-yMin;

  yMin -=
    0.12*span;

  yMax +=
    0.12*span;


  // ============================================================
  // Style
  // ============================================================

  gL->SetMarkerStyle(20);
  gL->SetMarkerSize(1.2);
  gL->SetMarkerColor(kRed+1);
  gL->SetLineColor(kRed+1);


  gR->SetMarkerStyle(21);
  gR->SetMarkerSize(1.2);
  gR->SetMarkerColor(kBlue+1);
  gR->SetLineColor(kBlue+1);


  gExpected->SetLineColor(kBlack);
  gExpected->SetLineStyle(2);
  gExpected->SetLineWidth(3);


  TCanvas* c =
    new TCanvas(
      "c_test2_medianSlope_vs_vth",
      "",
      1000,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.16);
  c->SetBottomMargin(0.13);


  gL->SetTitle(
    ";i_{th2} [DAC];"
    "median_{E}[d#LT#DeltaT_{raw}#GT/d(1/S)] "
    "[ps#upoint#muA/ns]"
  );


  gL->Draw("AP");

  gL->GetYaxis()->SetRangeUser(
    yMin,
    yMax
  );

  gL->GetXaxis()->SetTitleSize(0.05);
  gL->GetYaxis()->SetTitleSize(0.05);

  gL->GetXaxis()->SetLabelSize(0.045);
  gL->GetYaxis()->SetLabelSize(0.045);

  gL->GetYaxis()->SetTitleOffset(1.45);


  gR->Draw("P SAME");

  gExpected->Draw("L SAME");


  TLine* zeroLine =
    new TLine(
      10.,
      0.,
      33.,
      0.
    );

  zeroLine->SetLineStyle(3);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("same");


  TLegend* leg =
    new TLegend(
      0.52,
      0.70,
      0.88,
      0.88
    );

  leg->SetBorderSize(0);
  leg->SetFillStyle(0);

  leg->AddEntry(
    gL,
    "Side L: median energy slices",
    "pe"
  );

  leg->AddEntry(
    gR,
    "Side R: median energy slices",
    "pe"
  );

  leg->AddEntry(
    gExpected,
    "Shared t_{1} only: -1000 #DeltaI",
    "l"
  );

  leg->Draw();


  c->SaveAs(
    Form(
      "%s/c_test2_medianSlope_vs_vth.png",
      outputDir.c_str()
    )
  );


  delete leg;
  delete zeroLine;

  delete c;

  delete gL;
  delete gR;
  delete gExpected;
}








// ============================================================================
// Median Pearson correlation coefficient versus threshold
// ============================================================================

void SaveMedianCorrelationVsThreshold(
    const std::vector<ThresholdSummaryResult>& resultsL,
    const std::vector<ThresholdSummaryResult>& resultsR,
    const std::string& outputDir
)
{
  TGraphErrors* gL =
    new TGraphErrors();

  TGraphErrors* gR =
    new TGraphErrors();


  int iL = 0;

  for(const auto& result : resultsL)
  {
    if(!result.valid)
      continue;

    gL->SetPoint(
      iL,
      result.vth,
      result.medianCorrelation
    );

    gL->SetPointError(
      iL,
      0.,
      result.madCorrelation
    );

    ++iL;
  }


  int iR = 0;

  for(const auto& result : resultsR)
  {
    if(!result.valid)
      continue;

    gR->SetPoint(
      iR,
      result.vth,
      result.medianCorrelation
    );

    gR->SetPointError(
      iR,
      0.,
      result.madCorrelation
    );

    ++iR;
  }


  gL->SetMarkerStyle(20);
  gL->SetMarkerSize(1.2);
  gL->SetMarkerColor(kRed+1);
  gL->SetLineColor(kRed+1);


  gR->SetMarkerStyle(21);
  gR->SetMarkerSize(1.2);
  gR->SetMarkerColor(kBlue+1);
  gR->SetLineColor(kBlue+1);


  TCanvas* c =
    new TCanvas(
      "c_test2_medianCorrelation_vs_vth",
      "",
      1000,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.14);
  c->SetBottomMargin(0.13);


  gL->SetTitle(
    ";i_{th2} [DAC];"
    "median_{E}[#rho(#DeltaT_{raw},1/S)]"
  );


  gL->Draw("AP");

  gL->GetYaxis()->SetRangeUser(
    -1.,
    1.
  );


  gL->GetXaxis()->SetTitleSize(0.05);
  gL->GetYaxis()->SetTitleSize(0.05);

  gL->GetXaxis()->SetLabelSize(0.045);
  gL->GetYaxis()->SetLabelSize(0.045);


  gR->Draw("P SAME");


  TLine* zeroLine =
    new TLine(
      10.,
      0.,
      33.,
      0.
    );

  zeroLine->SetLineColor(kBlack);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);

  zeroLine->Draw("same");


  TLegend* leg =
    new TLegend(
      0.68,
      0.76,
      0.88,
      0.88
    );

  leg->SetBorderSize(0);
  leg->SetFillStyle(0);

  leg->AddEntry(
    gL,
    "Side L",
    "pe"
  );

  leg->AddEntry(
    gR,
    "Side R",
    "pe"
  );

  leg->Draw();


  c->SaveAs(
    Form(
      "%s/c_test2_medianCorrelation_vs_vth.png",
      outputDir.c_str()
    )
  );


  delete leg;
  delete zeroLine;

  delete c;

  delete gL;
  delete gR;
}








// ============================================================================
// Kappa versus threshold
//
// kappa = measured median slope / pure shared-t1 prediction
// ============================================================================

void SaveKappaVsThreshold(
    const std::vector<ThresholdSummaryResult>& resultsL,
    const std::vector<ThresholdSummaryResult>& resultsR,
    const std::string& outputDir
)
{
  TGraphErrors* gL =
    new TGraphErrors();

  TGraphErrors* gR =
    new TGraphErrors();


  double yMax = 1.;


  int iL = 0;

  for(const auto& result : resultsL)
  {
    if(!result.valid)
      continue;

    gL->SetPoint(
      iL,
      result.vth,
      result.kappa
    );

    gL->SetPointError(
      iL,
      0.,
      result.kappaSpread
    );

    yMax =
      std::max(
        yMax,
        result.kappa+result.kappaSpread
      );

    ++iL;
  }


  int iR = 0;

  for(const auto& result : resultsR)
  {
    if(!result.valid)
      continue;

    gR->SetPoint(
      iR,
      result.vth,
      result.kappa
    );

    gR->SetPointError(
      iR,
      0.,
      result.kappaSpread
    );

    yMax =
      std::max(
        yMax,
        result.kappa+result.kappaSpread
      );

    ++iR;
  }


  gL->SetMarkerStyle(20);
  gL->SetMarkerSize(1.2);
  gL->SetMarkerColor(kRed+1);
  gL->SetLineColor(kRed+1);


  gR->SetMarkerStyle(21);
  gR->SetMarkerSize(1.2);
  gR->SetMarkerColor(kBlue+1);
  gR->SetLineColor(kBlue+1);


  TCanvas* c =
    new TCanvas(
      "c_test2_kappa_vs_vth",
      "",
      1000,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.14);
  c->SetBottomMargin(0.13);


  gL->SetTitle(
    ";i_{th2} [DAC];"
    "#kappa = p_{1}^{median}/(-1000 #DeltaI)"
  );


  gL->Draw("AP");

  gL->GetYaxis()->SetRangeUser(
    std::min(-0.2,0.),
    1.15*yMax
  );


  gL->GetXaxis()->SetTitleSize(0.05);
  gL->GetYaxis()->SetTitleSize(0.05);

  gL->GetXaxis()->SetLabelSize(0.045);
  gL->GetYaxis()->SetLabelSize(0.045);


  gR->Draw("P SAME");


  // ------------------------------------------------------------
  // kappa = 1:
  // pure shared-t1 fluctuation
  // ------------------------------------------------------------

  TLine* pureT1Line =
    new TLine(
      10.,
      1.,
      33.,
      1.
    );

  pureT1Line->SetLineColor(kBlack);
  pureT1Line->SetLineStyle(2);
  pureT1Line->SetLineWidth(2);

  pureT1Line->Draw("same");


  TLine* zeroLine =
    new TLine(
      10.,
      0.,
      33.,
      0.
    );

  zeroLine->SetLineColor(kBlack);
  zeroLine->SetLineStyle(3);
  zeroLine->Draw("same");


  TLegend* leg =
    new TLegend(
      0.61,
      0.72,
      0.88,
      0.88
    );

  leg->SetBorderSize(0);
  leg->SetFillStyle(0);

  leg->AddEntry(
    gL,
    "Side L",
    "pe"
  );

  leg->AddEntry(
    gR,
    "Side R",
    "pe"
  );

  leg->AddEntry(
    pureT1Line,
    "Pure shared-t_{1} limit",
    "l"
  );

  leg->Draw();


  c->SaveAs(
    Form(
      "%s/c_test2_kappa_vs_vth.png",
      outputDir.c_str()
    )
  );


  delete leg;
  delete pureT1Line;
  delete zeroLine;

  delete c;

  delete gL;
  delete gR;
}







// ============================================================================
// Main macro
// ============================================================================

void test2_deltaTInvSlopeEnergySlices(
    const int barID = 8,
    const double Vov = 3.00,
    const int energyBin = 1
)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);


  // ============================================================
  // Input ROOT file
  // ============================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";


  // ============================================================
  // Output directory
  // ============================================================

  const std::string baseOutputDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/Test_deltaT_invSlope_EneSlice";


  const std::string outputDir =
    Form(
      "%s/bar%02d",
      baseOutputDir.c_str(),
      barID
    );


  gSystem->mkdir(
    baseOutputDir.c_str(),
    true
  );

  gSystem->mkdir(
    outputDir.c_str(),
    true
  );


  std::cout
    << "[INFO] Output directory: "
    << outputDir
    << std::endl;


  // ============================================================
  // Thresholds
  // ============================================================

  const std::vector<int> thresholds =
  {
    11,
    12,
    13,
    18,
    25,
    32
  };


  // ============================================================
  // Energy slices
  // ============================================================

  const std::vector<double> energyEdges =
  {
    350.,
    400.,
    450.,
    500.,
    550.,
    600.,
    650.,
    700.,
    750.
  };


  const int nEnergySlices =
    static_cast<int>(
      energyEdges.size()
    ) - 1;


  // ============================================================
  // Fit configuration
  // ============================================================

  const int minEntriesPerProfileBin =
    20;

  const double fitXRMS =
    3.;


  // ============================================================
  // Open file
  // ============================================================

  TFile* inFile =
    TFile::Open(
      inputFileName.c_str(),
      "READ"
    );


  if(!inFile ||
     inFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open:\n"
      << inputFileName
      << std::endl;

    return;
  }


  // ============================================================
  // Text output
  // ============================================================

  const std::string txtName =
    Form(
      "%s/test2_fitSummary_bar%02d.txt",
      outputDir.c_str(),
      barID
    );


  std::ofstream txt(
    txtName.c_str()
  );


  txt
    << "# Test 2: DeltaT raw vs inverse slope in fixed-energy slices\n"
    << "# bar = " << barID << "\n"
    << "# columns:\n"
    << "# vth side slice Emin Emax Ecenter "
    << "nValidBins p0 p0Err p1 p1Err "
    << "p1Significance chi2 ndf chi2ndf\n";


  // ============================================================
  // Threshold loop
  // ============================================================

std::vector<ThresholdSummaryResult> thresholdSummaryL;
std::vector<ThresholdSummaryResult> thresholdSummaryR;

  for(const int vth : thresholds)
  {
    std::cout
      << "\n============================================================\n"
      << "TEST 2   bar "
      << barID
      << "   th "
      << vth
      << "\n============================================================"
      << std::endl;


    const std::string label =
      Form(
        "bar%02d_Vov%.02f_th%02d_energyBin%02d",
        barID,
        Vov,
        vth,
        energyBin
      );


    std::vector<TH2*> histosL;
    std::vector<TProfile*> profilesL;
    std::vector<TF1*> fitsL;
    std::vector<SliceFitResult> resultsL;


    std::vector<TH2*> histosR;
    std::vector<TProfile*> profilesR;
    std::vector<TF1*> fitsR;
    std::vector<SliceFitResult> resultsR;


    // ==========================================================
    // Energy-slice loop
    // ==========================================================

    for(int iE = 0;
        iE < nEnergySlices;
        ++iE)
    {
      const double eMin =
        energyEdges[iE];

      const double eMax =
        energyEdges[iE+1];


      // ----------------------------------------------------------
      // LEFT
      // ----------------------------------------------------------

      std::vector<std::string> h2NamesL =
      {
        Form(
          "h2_deltaTL_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "h2_deltaTL_tAveRefCor_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "h2_deltaTL_tAveRefCor_vs_inv_Slope_energySlice%02d_%s",
          iE,
          label.c_str()
        )
      };


      std::vector<std::string> p1NamesL =
      {
        Form(
          "p1_deltaTL_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "p1_deltaTL_tAveRefCor_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "p1_deltaTL_tAveRefCor_vs_inv_Slope_energySlice%02d_%s",
          iE,
          label.c_str()
        )
      };


      TH2* h2L =
        GetObjectWithFallback<TH2>(
          inFile,
          h2NamesL
        );


      TProfile* p1L =
        GetObjectWithFallback<TProfile>(
          inFile,
          p1NamesL
        );


      TF1* fitL = nullptr;


      SliceFitResult resultL =
        FitEnergySlice(
          h2L,
          p1L,
          vth,
          "L",
          iE,
          eMin,
          eMax,
          minEntriesPerProfileBin,
          fitXRMS,
          fitL
        );


      histosL.push_back(h2L);
      profilesL.push_back(p1L);
      fitsL.push_back(fitL);
      resultsL.push_back(resultL);


      if(h2L && p1L)
      {
        SaveSlicePlot(
          h2L,
          p1L,
          fitL,
          resultL,
          outputDir
        );
      }


      // ----------------------------------------------------------
      // RIGHT
      // ----------------------------------------------------------

      std::vector<std::string> h2NamesR =
      {
        Form(
          "h2_deltaTR_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "h2_deltaTR_tAveRefCor_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "h2_deltaTR_tAveRefCor_vs_inv_Slope_energySlice%02d_%s",
          iE,
          label.c_str()
        )
      };


      std::vector<std::string> p1NamesR =
      {
        Form(
          "p1_deltaTR_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "p1_deltaTR_tAveRefCor_vs_invSlope_energySlice%02d_%s",
          iE,
          label.c_str()
        ),

        Form(
          "p1_deltaTR_tAveRefCor_vs_inv_Slope_energySlice%02d_%s",
          iE,
          label.c_str()
        )
      };


      TH2* h2R =
        GetObjectWithFallback<TH2>(
          inFile,
          h2NamesR
        );


      TProfile* p1R =
        GetObjectWithFallback<TProfile>(
          inFile,
          p1NamesR
        );


      TF1* fitR = nullptr;


      SliceFitResult resultR =
        FitEnergySlice(
          h2R,
          p1R,
          vth,
          "R",
          iE,
          eMin,
          eMax,
          minEntriesPerProfileBin,
          fitXRMS,
          fitR
        );


      histosR.push_back(h2R);
      profilesR.push_back(p1R);
      fitsR.push_back(fitR);
      resultsR.push_back(resultR);


      if(h2R && p1R)
      {
        SaveSlicePlot(
          h2R,
          p1R,
          fitR,
          resultR,
          outputDir
        );
      }


      // ----------------------------------------------------------
      // Terminal + TXT output
      // ----------------------------------------------------------

      auto PrintResult =
        [&txt](const SliceFitResult& r)
        {
          if(!r.valid)
          {
            std::cout
              << "[SKIP] th "
              << r.vth
              << " side "
              << r.side
              << " E "
              << r.eMin
              << "-"
              << r.eMax
              << " ADC"
              << std::endl;

            return;
          }


          const double chi2ndf =
            (r.ndf > 0.) ?
            r.chi2/r.ndf :
            0.;


          std::cout
            << "[FIT] th "
            << r.vth
            << " side "
            << r.side
            << " E "
            << r.eMin
            << "-"
            << r.eMax
            << " ADC"
            << "   p1 = "
            << r.slope
            << " +/- "
            << r.slopeError
            << "   significance = "
            << r.significance
            << "   chi2/ndf = "
            << chi2ndf
            << std::endl;


          txt
            << r.vth << " "
            << r.side << " "
            << r.slice << " "
            << r.eMin << " "
            << r.eMax << " "
            << r.eCenter << " "
            << r.nValidProfileBins << " "
            << r.intercept << " "
            << r.interceptError << " "
            << r.slope << " "
            << r.slopeError << " "
            << r.significance << " "
            << r.chi2 << " "
            << r.ndf << " "
            << chi2ndf
            << "\n";
        };


      PrintResult(resultL);
      PrintResult(resultR);
    }


    // ==========================================================
    // 4x2 multipad plots
    // ==========================================================

    SaveMultiPad(
      histosL,
      profilesL,
      fitsL,
      resultsL,
      vth,
      "L",
      outputDir
    );


    SaveMultiPad(
      histosR,
      profilesR,
      fitsR,
      resultsR,
      vth,
      "R",
      outputDir
    );


    // ==========================================================
    // Global, non-sliced slopes
    // ==========================================================

    double globalSlopeL = 0.;
    double globalSlopeErrL = 0.;

    double globalSlopeR = 0.;
    double globalSlopeErrR = 0.;


    const bool validGlobalL =
      GetGlobalSlope(
        inFile,
        Form(
          "p1_deltaTL_tAveRefCor_vs_inv_Slope_%s",
          label.c_str()
        ),
        globalSlopeL,
        globalSlopeErrL
      );


    const bool validGlobalR =
      GetGlobalSlope(
        inFile,
        Form(
          "p1_deltaTR_tAveRefCor_vs_inv_Slope_%s",
          label.c_str()
        ),
        globalSlopeR,
        globalSlopeErrR
      );


    // ==========================================================
    // Summary p1(E)
    // ==========================================================

    SaveSlopeSummary(
      resultsL,
      resultsR,
      vth,
      validGlobalL,
      globalSlopeL,
      validGlobalR,
      globalSlopeR,
      outputDir
    );



    ThresholdSummaryResult summaryL =
  BuildThresholdSummary(
    resultsL,
    vth,
    "L"
  );

ThresholdSummaryResult summaryR =
  BuildThresholdSummary(
    resultsR,
    vth,
    "R"
  );


thresholdSummaryL.push_back(
  summaryL
);

thresholdSummaryR.push_back(
  summaryR
);


if(summaryL.valid)
{
  std::cout
    << "[THRESHOLD SUMMARY] th "
    << vth
    << " L"
    << "   median p1 = "
    << summaryL.medianSlope
    << "   MAD = "
    << summaryL.madSlope
    << "   shared-t1 prediction = "
    << summaryL.sharedT1Prediction
    << "   kappa = "
    << summaryL.kappa
    << "   median rho = "
    << summaryL.medianCorrelation
    << std::endl;
}


if(summaryR.valid)
{
  std::cout
    << "[THRESHOLD SUMMARY] th "
    << vth
    << " R"
    << "   median p1 = "
    << summaryR.medianSlope
    << "   MAD = "
    << summaryR.madSlope
    << "   shared-t1 prediction = "
    << summaryR.sharedT1Prediction
    << "   kappa = "
    << summaryR.kappa
    << "   median rho = "
    << summaryR.medianCorrelation
    << std::endl;
}

    // ==========================================================
    // Cleanup fits
    // ==========================================================

    for(auto* fit : fitsL)
    {
      if(fit)
        delete fit;
    }

    for(auto* fit : fitsR)
    {
      if(fit)
        delete fit;
    }
  }



// ============================================================
// TEST 2 final quantitative summaries
// ============================================================

SaveMedianSlopeVsThreshold(
  thresholdSummaryL,
  thresholdSummaryR,
  outputDir
);


SaveMedianCorrelationVsThreshold(
  thresholdSummaryL,
  thresholdSummaryR,
  outputDir
);


SaveKappaVsThreshold(
  thresholdSummaryL,
  thresholdSummaryR,
  outputDir
);


  txt.close();


  inFile->Close();
  delete inFile;


  std::cout
    << "\n[INFO] Test 2 completed."
    << "\n[INFO] Results written to:"
    << "\n       "
    << outputDir
    << std::endl;
}
