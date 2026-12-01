#include <TFile.h>
#include <TH2.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TLegend.h>

#include <limits>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <string>


struct SpreadResult
{
  int vth = -1;
  std::string side;

  int nValidBins = 0;

  double minMean = 0.;
  double maxMean = 0.;
  double deltaMean = 0.;

  double meanSigma = 0.;
  double medianSigma = 0.;

  double meanRawRMS = 0.;

  double sigmaOverDeltaMean = 0.;
  double deltaMeanOverSigma = 0.;
};


// ============================================================================

SpreadResult AnalyzeHistogram(
    TH2* h2,
    const int vth,
    const std::string& side,
    const std::string& outputDir,
    const int minEntriesPerEnergyBin = 100,
    const double fitRangeRMS = 1.5
)
{
  SpreadResult result;

  result.vth = vth;
  result.side = side;

  if(!h2)
  {
    std::cerr
      << "[ERROR] Null histogram for th = "
      << vth
      << " side = "
      << side
      << std::endl;

    return result;
  }


  std::vector<double> energies;
  std::vector<double> energyErrors;

  std::vector<double> means;
  std::vector<double> sigmas;
  std::vector<double> rawRMSValues;


  // ============================================================
  // Loop over energy bins
  // ============================================================

  for(int binX = 1; binX <= h2->GetNbinsX(); ++binX)
  {
    const double energy =
      h2->GetXaxis()->GetBinCenter(binX);

    const double energyError =
      0.5*h2->GetXaxis()->GetBinWidth(binX);


    TH1D* hProj =
      h2->ProjectionY(
        Form(
          "hProj_%s_th%02d_%s_bin%03d",
          side.c_str(),
          vth,
          h2->GetName(),
          binX
        ),
        binX,
        binX
      );


    if(!hProj)
      continue;


    if(hProj->GetEntries() < minEntriesPerEnergyBin)
    {
      delete hProj;
      continue;
    }


    const double rawMean =
      hProj->GetMean();

    const double rawRMS =
      hProj->GetRMS();


    if(!std::isfinite(rawMean) ||
       !std::isfinite(rawRMS) ||
       rawRMS <= 0.)
    {
      delete hProj;
      continue;
    }


    // ============================================================
    // First Gaussian fit around raw mean +/- fitRangeRMS * rawRMS
    // ============================================================

    double fitMin =
      std::max(
        hProj->GetXaxis()->GetXmin(),
        rawMean - fitRangeRMS*rawRMS
      );

    double fitMax =
      std::min(
        hProj->GetXaxis()->GetXmax(),
        rawMean + fitRangeRMS*rawRMS
      );


    TF1 fGaus1(
      Form(
        "fGaus1_%s_th%02d_bin%03d",
        side.c_str(),
        vth,
        binX
      ),
      "gaus",
      fitMin,
      fitMax
    );


    const int fitStatus1 =
      hProj->Fit(
        &fGaus1,
        "QNR"
      );


    double meanValue = rawMean;
    double sigmaValue = rawRMS;


    if(fitStatus1 == 0)
    {
      const double mu1 =
        fGaus1.GetParameter(1);

      const double sigma1 =
        std::abs(fGaus1.GetParameter(2));


      // ============================================================
      // Second Gaussian fit around fitted core
      // ============================================================

      if(std::isfinite(mu1) &&
         std::isfinite(sigma1) &&
         sigma1 > 0.)
      {
        fitMin =
          std::max(
            hProj->GetXaxis()->GetXmin(),
            mu1 - fitRangeRMS*sigma1
          );

        fitMax =
          std::min(
            hProj->GetXaxis()->GetXmax(),
            mu1 + fitRangeRMS*sigma1
          );


        TF1 fGaus2(
          Form(
            "fGaus2_%s_th%02d_bin%03d",
            side.c_str(),
            vth,
            binX
          ),
          "gaus",
          fitMin,
          fitMax
        );


        const int fitStatus2 =
          hProj->Fit(
            &fGaus2,
            "QNR"
          );


        if(fitStatus2 == 0)
        {
          const double mu2 =
            fGaus2.GetParameter(1);

          const double sigma2 =
            std::abs(fGaus2.GetParameter(2));


          if(std::isfinite(mu2) &&
             std::isfinite(sigma2) &&
             sigma2 > 0.)
          {
            meanValue = mu2;
            sigmaValue = sigma2;
          }
        }
        else
        {
          meanValue = mu1;
          sigmaValue = sigma1;
        }
      }
    }


    energies.push_back(energy);
    energyErrors.push_back(energyError);

    means.push_back(meanValue);
    sigmas.push_back(sigmaValue);

    rawRMSValues.push_back(rawRMS);


    delete hProj;
  }


  if(means.size() < 2)
  {
    std::cerr
      << "[SKIP] Too few valid energy bins for "
      << h2->GetName()
      << std::endl;

    return result;
  }


  result.nValidBins =
    static_cast<int>(means.size());


  // ============================================================
  // Energy-driven excursion of mean inverse slope
  // ============================================================

  result.minMean =
    *std::min_element(
      means.begin(),
      means.end()
    );

  result.maxMean =
    *std::max_element(
      means.begin(),
      means.end()
    );

  result.deltaMean =
    result.maxMean -
    result.minMean;


  // ============================================================
  // Mean sigma
  // ============================================================

  double sumSigma = 0.;

  for(const double sigma : sigmas)
    sumSigma += sigma;

  result.meanSigma =
    sumSigma / sigmas.size();


  // ============================================================
  // Median sigma
  // ============================================================

  std::vector<double> sortedSigmas =
    sigmas;

  std::sort(
    sortedSigmas.begin(),
    sortedSigmas.end()
  );


  const size_t n =
    sortedSigmas.size();

  if(n % 2 == 0)
  {
    result.medianSigma =
      0.5*(
        sortedSigmas[n/2 - 1] +
        sortedSigmas[n/2]
      );
  }
  else
  {
    result.medianSigma =
      sortedSigmas[n/2];
  }


  // ============================================================
  // Mean raw RMS
  // ============================================================

  double sumRMS = 0.;

  for(const double rms : rawRMSValues)
    sumRMS += rms;

  result.meanRawRMS =
    sumRMS / rawRMSValues.size();


  // ============================================================
  // Ratios
  // ============================================================

  if(result.deltaMean > 0.)
  {
    result.sigmaOverDeltaMean =
      result.medianSigma /
      result.deltaMean;
  }


  if(result.medianSigma > 0.)
  {
    result.deltaMeanOverSigma =
      result.deltaMean /
      result.medianSigma;
  }


  // ============================================================
  // Terminal output
  // ============================================================

  std::cout
    << "\n"
    << "============================================================\n"
    << "th = " << vth
    << " DAC   side = " << side
    << "\n"
    << "histogram              = "
    << h2->GetName()
    << "\n"
    << "valid energy bins      = "
    << result.nValidBins
    << "\n"
    << "min <1/S>              = "
    << result.minMean
    << " ns/uA"
    << "\n"
    << "max <1/S>              = "
    << result.maxMean
    << " ns/uA"
    << "\n"
    << "Delta <1/S>            = "
    << result.deltaMean
    << " ns/uA"
    << "\n"
    << "mean core sigma        = "
    << result.meanSigma
    << " ns/uA"
    << "\n"
    << "median core sigma      = "
    << result.medianSigma
    << " ns/uA"
    << "\n"
    << "mean raw RMS           = "
    << result.meanRawRMS
    << " ns/uA"
    << "\n"
    << "sigma / DeltaMean      = "
    << result.sigmaOverDeltaMean
    << "\n"
    << "DeltaMean / sigma      = "
    << result.deltaMeanOverSigma
    << "\n"
    << "============================================================"
    << std::endl;


  // ============================================================
  // Graph:
  //
  //   mean(1/S) vs energy
  //
  // vertical bars = event-by-event sigma at fixed energy
  // ============================================================

  TGraphErrors* graph =
    new TGraphErrors(
      means.size()
    );


  graph->SetName(
    Form(
      "g_invSlopeMeanSigma_%s_th%02d",
      side.c_str(),
      vth
    )
  );


  graph->SetTitle(
    Form(
      "th_{2} = %d DAC;"
      "Energy [ADC];"
      "#LT1/S#GT [ns/#muA]",
      vth
    )
  );


  for(size_t i = 0; i < means.size(); ++i)
  {
    graph->SetPoint(
      i,
      energies[i],
      means[i]
    );

    graph->SetPointError(
      i,
      energyErrors[i],
      sigmas[i]
    );
  }


  TCanvas* c =
    new TCanvas(
      Form(
        "c_invSlopeMeanSigma_%s_th%02d",
        side.c_str(),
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

  graph->SetMarkerStyle(20);
  graph->SetMarkerSize(0.8);

  graph->Draw("AP");


  graph->GetXaxis()->SetTitleSize(0.05);
  graph->GetYaxis()->SetTitleSize(0.05);

  graph->GetXaxis()->SetLabelSize(0.045);
  graph->GetYaxis()->SetLabelSize(0.045);

  graph->GetYaxis()->SetTitleOffset(1.35);
graph->GetXaxis()->SetTitleOffset(1.10);

  c->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      c->GetName()
    )
  );


  delete graph;
  delete c;


  return result;
}









// ============================================================================
// Summary plot versus threshold for L and R sides
// ============================================================================

enum SummaryQuantity
{
  kDeltaMean = 0,
  kMedianSigma = 1,
  kSigmaOverDeltaMean = 2
};


// ============================================================================

double GetSummaryValue(
    const SpreadResult& result,
    const SummaryQuantity quantity
)
{
  if(quantity == kDeltaMean)
    return result.deltaMean;

  if(quantity == kMedianSigma)
    return result.medianSigma;

  if(quantity == kSigmaOverDeltaMean)
    return result.sigmaOverDeltaMean;

  return 0.;
}


// ============================================================================

void MakeSummaryPlot(
    const std::vector<SpreadResult>& resultsL,
    const std::vector<SpreadResult>& resultsR,
    const SummaryQuantity quantity,
    const std::string& outputDir,
    const std::string& canvasName,
    const std::string& yAxisTitle
)
{
  TGraph* gSummaryL = new TGraph();
  TGraph* gSummaryR = new TGraph();

  gSummaryL->SetName(
    Form("g_%s_L",canvasName.c_str())
  );

  gSummaryR->SetName(
    Form("g_%s_R",canvasName.c_str())
  );


  double globalYMin =
    std::numeric_limits<double>::max();

  double globalYMax =
    -std::numeric_limits<double>::max();


  int pointL = 0;
  int pointR = 0;


  // ============================================================
  // Side L
  // ============================================================

  for(const auto& result : resultsL)
  {
    if(result.nValidBins < 2)
      continue;

    const double value =
      GetSummaryValue(
        result,
        quantity
      );

    if(!std::isfinite(value))
      continue;

    gSummaryL->SetPoint(
      pointL,
      result.vth,
      value
    );

    ++pointL;

    globalYMin =
      std::min(globalYMin,value);

    globalYMax =
      std::max(globalYMax,value);
  }


  // ============================================================
  // Side R
  // ============================================================

  for(const auto& result : resultsR)
  {
    if(result.nValidBins < 2)
      continue;

    const double value =
      GetSummaryValue(
        result,
        quantity
      );

    if(!std::isfinite(value))
      continue;

    gSummaryR->SetPoint(
      pointR,
      result.vth,
      value
    );

    ++pointR;

    globalYMin =
      std::min(globalYMin,value);

    globalYMax =
      std::max(globalYMax,value);
  }


  if(pointL == 0 && pointR == 0)
  {
    std::cerr
      << "[SKIP] No valid points for summary: "
      << canvasName
      << std::endl;

    delete gSummaryL;
    delete gSummaryR;

    return;
  }


  // ============================================================
  // Style
  //
  // L = red
  // R = blue
  // ============================================================

  gSummaryL->SetMarkerStyle(20);
  gSummaryL->SetMarkerSize(1.2);
  gSummaryL->SetMarkerColor(kRed+1);
  gSummaryL->SetLineColor(kRed+1);
  gSummaryL->SetLineWidth(2);


  gSummaryR->SetMarkerStyle(21);
  gSummaryR->SetMarkerSize(1.2);
  gSummaryR->SetMarkerColor(kBlue+1);
  gSummaryR->SetLineColor(kBlue+1);
  gSummaryR->SetLineWidth(2);


  // ============================================================
  // Common automatic Y range
  // ============================================================

  double ySpan =
    globalYMax - globalYMin;

  if(ySpan <= 0.)
  {
    ySpan =
      std::max(
        0.1*std::abs(globalYMax),
        0.1
      );
  }


  const double margin =
    0.15*ySpan;


  const double yMinPlot =
    std::max(
      0.,
      globalYMin - margin
    );

  const double yMaxPlot =
    globalYMax + margin;


  // ============================================================
  // Canvas
  // ============================================================

  TCanvas* c =
    new TCanvas(
      canvasName.c_str(),
      "",
      1000,
      700
    );


  c->SetGridx();
  c->SetGridy();

  c->SetLeftMargin(0.16);
  c->SetBottomMargin(0.13);


  // ============================================================
  // Draw
  //
  // Use L as the axis-generating graph if available.
  // Otherwise use R.
  // ============================================================

  TGraph* gAxis = nullptr;


  if(pointL > 0)
  {
    gAxis = gSummaryL;

    gSummaryL->SetTitle(
      Form(
        ";i_{th2} [DAC];%s",
        yAxisTitle.c_str()
      )
    );

    gSummaryL->Draw("APL");
  }
  else
  {
    gAxis = gSummaryR;

    gSummaryR->SetTitle(
      Form(
        ";i_{th2} [DAC];%s",
        yAxisTitle.c_str()
      )
    );

    gSummaryR->Draw("APL");
  }


  // ------------------------------------------------------------
  // Axis properties
  // ------------------------------------------------------------

  gAxis->GetYaxis()->SetRangeUser(
    yMinPlot,
    yMaxPlot
  );

  gAxis->GetXaxis()->SetTitleSize(0.05);
  gAxis->GetYaxis()->SetTitleSize(0.05);

  gAxis->GetXaxis()->SetLabelSize(0.045);
  gAxis->GetYaxis()->SetLabelSize(0.045);

  gAxis->GetYaxis()->SetTitleOffset(1.35);
  gAxis->GetXaxis()->SetTitleOffset(1.10);


  // ------------------------------------------------------------
  // Draw second graph
  // ------------------------------------------------------------

  if(pointL > 0 && gAxis != gSummaryL)
    gSummaryL->Draw("PL SAME");

  if(pointR > 0 && gAxis != gSummaryR)
    gSummaryR->Draw("PL SAME");


  // ============================================================
  // Legend
  // ============================================================

  TLegend* leg =
    new TLegend(
      0.70,
      0.75,
      0.88,
      0.88
    );

  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.045);


  if(pointL > 0)
    leg->AddEntry(
      gSummaryL,
      "Side L",
      "lp"
    );

  if(pointR > 0)
    leg->AddEntry(
      gSummaryR,
      "Side R",
      "lp"
    );


  leg->Draw();


  c->Modified();
  c->Update();


  c->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasName.c_str()
    )
  );


  delete leg;
  delete c;

  delete gSummaryL;
  delete gSummaryR;
}


// ============================================================================

void invSlopeEnergySpreadTest(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const int barID = 8,
    const double Vov = 3.00,
    const int energyBin = 1
)
{
  gStyle->SetOptStat(0);


  // ============================================================
  // Thresholds to study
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
  // Output directory
  // ============================================================
/*
  const std::string outputDir =
    Form(
      "invSlopeEnergySpread_bar%02d",
      barID
    );


  gSystem->mkdir(
    outputDir.c_str(),
    true
  );
*/
  const std::string baseOutputDir =
  "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/Test_invSlope_EneBin";

const std::string outputDir =
  Form(
    "%s/bar%02d",
    baseOutputDir.c_str(),
    barID
  );

// Create base directory if it does not exist
gSystem->mkdir(
  baseOutputDir.c_str(),
  true
);

// Create bar-specific subdirectory
gSystem->mkdir(
  outputDir.c_str(),
  true
);

std::cout
  << "[INFO] Output directory: "
  << outputDir
  << std::endl;

  // ============================================================
  // Open ROOT file
  // ============================================================

  TFile* inFile =
    TFile::Open(
      inputFileName,
      "READ"
    );


  if(!inFile || inFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open ROOT file:\n"
      << inputFileName
      << std::endl;

    return;
  }


  std::vector<SpreadResult> resultsL;
  std::vector<SpreadResult> resultsR;


  // ============================================================
  // Threshold loop
  // ============================================================

  for(const int vth : thresholds)
  {
    const std::string label =
      Form(
        "bar%02d_Vov%.02f_th%02d_energyBin%02d",
        barID,
        Vov,
        vth,
        energyBin
      );


    const std::string nameL =
      Form(
        "h2_invSlopeL_energyL_%s",
        label.c_str()
      );


    const std::string nameR =
      Form(
        "h2_invSlopeR_energyR_%s",
        label.c_str()
      );


    TH2* h2L =
      dynamic_cast<TH2*>(
        inFile->Get(
          nameL.c_str()
        )
      );


    TH2* h2R =
      dynamic_cast<TH2*>(
        inFile->Get(
          nameR.c_str()
        )
      );


    if(!h2L)
    {
      std::cerr
        << "[WARNING] Missing histogram: "
        << nameL
        << std::endl;
    }
    else
    {
      resultsL.push_back(
        AnalyzeHistogram(
          h2L,
          vth,
          "L",
          outputDir
        )
      );
    }


    if(!h2R)
    {
      std::cerr
        << "[WARNING] Missing histogram: "
        << nameR
        << std::endl;
    }
    else
    {
      resultsR.push_back(
        AnalyzeHistogram(
          h2R,
          vth,
          "R",
          outputDir
        )
      );
    }
  }


// ============================================================
// SUMMARY 1:
// Energy-driven variation of mean inverse slope
// ============================================================

MakeSummaryPlot(
  resultsL,
  resultsR,
  kDeltaMean,
  outputDir,
  "c_deltaMeanInvSlope_vs_vth",
  "#Delta#LT1/S#GT_{E} [ns/#muA]"
);

// ============================================================
// SUMMARY 2:
// Typical event-by-event spread at fixed energy
// ============================================================

MakeSummaryPlot(
  resultsL,
  resultsR,
  kMedianSigma,
  outputDir,
  "c_medianSigmaInvSlope_vs_vth",
  "median(#sigma_{1/S}(E)) [ns/#muA]"
);


// ============================================================
// SUMMARY 3:
// Event-by-event spread relative to the energy lever arm
// ============================================================

MakeSummaryPlot(
  resultsL,
  resultsR,
  kSigmaOverDeltaMean,
  outputDir,
  "c_sigmaOverDeltaMean_vs_vth",
  "#sigma_{1/S}^{median} / #Delta#LT1/S#GT_{E}"
);


  inFile->Close();

}
