#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>
#include <TKey.h>

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <limits>


// ============================================================================
// Result of the Gaussian peak fit
// ============================================================================

struct GaussianFitResult
{
  bool valid = false;

  double mean = 0.;
  double meanError = 0.;

  double sigma = 0.;
  double sigmaError = 0.;

  double chi2 = 0.;
  double ndf = 0.;

  double fitMin = 0.;
  double fitMax = 0.;
};


// ============================================================================
// Find histogram.
//
// The first name should correspond to the naming used in the analysis.
// A few fallback variants are also tried.
// ============================================================================

TH1* GetHistogramWithFallback(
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

    TH1* hist =
      dynamic_cast<TH1*>(obj);

    if(hist)
      return hist;
  }

  return nullptr;
}


// ============================================================================
// Estimate the Gaussian width of the main peak from its FWHM.
// If FWHM determination fails, use the histogram RMS.
// ============================================================================

double EstimatePeakSigma(
    TH1* hist
)
{
  if(!hist)
    return 0.;


  const int peakBin =
    hist->GetMaximumBin();

  const double maximum =
    hist->GetBinContent(peakBin);

  if(maximum <= 0.)
    return hist->GetRMS();


  const double halfMaximum =
    0.5*maximum;


  int leftBin =
    peakBin;

  while(leftBin > 1 &&
        hist->GetBinContent(leftBin) > halfMaximum)
  {
    --leftBin;
  }


  int rightBin =
    peakBin;

  while(rightBin < hist->GetNbinsX() &&
        hist->GetBinContent(rightBin) > halfMaximum)
  {
    ++rightBin;
  }


  const double xLeft =
    hist->GetXaxis()->GetBinCenter(leftBin);

  const double xRight =
    hist->GetXaxis()->GetBinCenter(rightBin);


  const double fwhm =
    xRight - xLeft;


  if(std::isfinite(fwhm) &&
     fwhm > 0.)
  {
    return fwhm / 2.35482;
  }


  return hist->GetRMS();
}


// ============================================================================
// Gaussian fit of the main peak.
//
// Step 1:
//   - locate histogram maximum
//   - estimate sigma from FWHM
//   - fit peak +/- 2 sigma
//
// Step 2:
//   - use fitted mean/sigma
//   - refit within mean +/- 1.5 sigma
// ============================================================================

GaussianFitResult FitGaussianPeak(
    TH1* hist,
    const std::string& fitName
)
{
  GaussianFitResult result;


  if(!hist)
    return result;


  if(hist->GetEntries() < 50)
  {
    std::cerr
      << "[SKIP] Too few entries for "
      << hist->GetName()
      << " : "
      << hist->GetEntries()
      << std::endl;

    return result;
  }


  const int peakBin =
    hist->GetMaximumBin();

  const double peakX =
    hist->GetXaxis()->GetBinCenter(
      peakBin
    );

  const double peakHeight =
    hist->GetBinContent(
      peakBin
    );


  double sigmaSeed =
    EstimatePeakSigma(hist);


  if(!std::isfinite(sigmaSeed) ||
     sigmaSeed <= 0.)
  {
    sigmaSeed =
      hist->GetRMS();
  }


  if(!std::isfinite(sigmaSeed) ||
     sigmaSeed <= 0.)
  {
    return result;
  }


  const double histMin =
    hist->GetXaxis()->GetXmin();

  const double histMax =
    hist->GetXaxis()->GetXmax();


  // ============================================================
  // First fit
  // ============================================================

  double fitMin1 =
    std::max(
      histMin,
      peakX - 2.0*sigmaSeed
    );

  double fitMax1 =
    std::min(
      histMax,
      peakX + 2.0*sigmaSeed
    );


  TF1 fit1(
    Form("%s_first",fitName.c_str()),
    "gaus",
    fitMin1,
    fitMax1
  );


  fit1.SetParameters(
    peakHeight,
    peakX,
    sigmaSeed
  );


  const int status1 =
    hist->Fit(
      &fit1,
      "QNR"
    );


  if(status1 != 0)
  {
    std::cerr
      << "[WARNING] First Gaussian fit failed for "
      << hist->GetName()
      << std::endl;

    return result;
  }


  const double mean1 =
    fit1.GetParameter(1);

  const double sigma1 =
    std::abs(
      fit1.GetParameter(2)
    );


  if(!std::isfinite(mean1) ||
     !std::isfinite(sigma1) ||
     sigma1 <= 0.)
  {
    return result;
  }


  // ============================================================
  // Second fit around Gaussian core
  // ============================================================

  const double fitMin2 =
    std::max(
      histMin,
      mean1 - 1.5*sigma1
    );

  const double fitMax2 =
    std::min(
      histMax,
      mean1 + 1.5*sigma1
    );


  TF1 fit2(
    Form("%s_final",fitName.c_str()),
    "gaus",
    fitMin2,
    fitMax2
  );


  fit2.SetParameters(
    fit1.GetParameter(0),
    mean1,
    sigma1
  );


  const int status2 =
    hist->Fit(
      &fit2,
      "QNR"
    );


  if(status2 != 0)
  {
    std::cerr
      << "[WARNING] Second Gaussian fit failed for "
      << hist->GetName()
      << std::endl;

    return result;
  }


  // ============================================================
  // Store result
  // ============================================================

  result.mean =
    fit2.GetParameter(1);

  result.meanError =
    fit2.GetParError(1);


  result.sigma =
    std::abs(
      fit2.GetParameter(2)
    );

  result.sigmaError =
    fit2.GetParError(2);


  result.chi2 =
    fit2.GetChisquare();

  result.ndf =
    fit2.GetNDF();


  result.fitMin =
    fitMin2;

  result.fitMax =
    fitMax2;


  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.sigma > 0.;


  return result;
}


// ============================================================================
// Automatically determine a common Y range for L and R,
// including error bars.
// ============================================================================

void GetGraphYRange(
    const std::vector<double>& valuesL,
    const std::vector<double>& errorsL,
    const std::vector<double>& valuesR,
    const std::vector<double>& errorsR,
    double& yMin,
    double& yMax
)
{
  double globalMin =
    std::numeric_limits<double>::max();

  double globalMax =
    -std::numeric_limits<double>::max();


  for(size_t i = 0;
      i < valuesL.size();
      ++i)
  {
    globalMin =
      std::min(
        globalMin,
        valuesL[i]-errorsL[i]
      );

    globalMax =
      std::max(
        globalMax,
        valuesL[i]+errorsL[i]
      );
  }


  for(size_t i = 0;
      i < valuesR.size();
      ++i)
  {
    globalMin =
      std::min(
        globalMin,
        valuesR[i]-errorsR[i]
      );

    globalMax =
      std::max(
        globalMax,
        valuesR[i]+errorsR[i]
      );
  }


  if(globalMax < globalMin)
  {
    yMin = 0.;
    yMax = 1.;

    return;
  }


  double span =
    globalMax-globalMin;


  if(span <= 0.)
  {
    span =
      std::max(
        0.1*std::abs(globalMax),
        0.1
      );
  }


  const double margin =
    0.15*span;


  yMin =
    globalMin-margin;

  yMax =
    globalMax+margin;
}


// ============================================================================
// Make one L/R summary plot
// ============================================================================

void MakeSummaryGraph(
    const std::vector<double>& thresholdsL,
    const std::vector<double>& valuesL,
    const std::vector<double>& errorsL,
    const std::vector<double>& thresholdsR,
    const std::vector<double>& valuesR,
    const std::vector<double>& errorsR,
    const std::string& canvasName,
    const std::string& yAxisTitle,
    const std::string& outputDir
)
{
  TGraphErrors* graphL =
    new TGraphErrors();

  TGraphErrors* graphR =
    new TGraphErrors();


  graphL->SetName(
    Form(
      "g_%s_L",
      canvasName.c_str()
    )
  );

  graphR->SetName(
    Form(
      "g_%s_R",
      canvasName.c_str()
    )
  );


  // ============================================================
  // Fill L
  // ============================================================

  for(size_t i = 0;
      i < valuesL.size();
      ++i)
  {
    graphL->SetPoint(
      i,
      thresholdsL[i],
      valuesL[i]
    );

    graphL->SetPointError(
      i,
      0.,
      errorsL[i]
    );
  }


  // ============================================================
  // Fill R
  // ============================================================

  for(size_t i = 0;
      i < valuesR.size();
      ++i)
  {
    graphR->SetPoint(
      i,
      thresholdsR[i],
      valuesR[i]
    );

    graphR->SetPointError(
      i,
      0.,
      errorsR[i]
    );
  }


  // ============================================================
  // Style
  // ============================================================

  graphL->SetMarkerStyle(20);
  graphL->SetMarkerSize(1.2);

  graphL->SetMarkerColor(kRed+1);
  graphL->SetLineColor(kRed+1);

  graphL->SetLineWidth(2);


  graphR->SetMarkerStyle(21);
  graphR->SetMarkerSize(1.2);

  graphR->SetMarkerColor(kBlue+1);
  graphR->SetLineColor(kBlue+1);

  graphR->SetLineWidth(2);


  // ============================================================
  // Common Y range
  // ============================================================

  double yMin = 0.;
  double yMax = 1.;


  GetGraphYRange(
    valuesL,
    errorsL,
    valuesR,
    errorsR,
    yMin,
    yMax
  );


  // ============================================================
  // Canvas
  // ============================================================

  TCanvas* canvas =
    new TCanvas(
      canvasName.c_str(),
      "",
      1000,
      700
    );


  canvas->SetGridx();
  canvas->SetGridy();

  canvas->SetLeftMargin(0.16);
  canvas->SetBottomMargin(0.13);


  // Use L for axes whenever available
  TGraphErrors* graphAxis =
    nullptr;


  if(graphL->GetN() > 0)
  {
    graphAxis =
      graphL;

    graphL->SetTitle(
      Form(
        ";i_{th2} [DAC];%s",
        yAxisTitle.c_str()
      )
    );

    graphL->Draw("APL");
  }
  else
  {
    graphAxis =
      graphR;

    graphR->SetTitle(
      Form(
        ";i_{th2} [DAC];%s",
        yAxisTitle.c_str()
      )
    );

    graphR->Draw("APL");
  }


  // ============================================================
  // Axis style
  // ============================================================

  graphAxis->GetYaxis()->SetRangeUser(
    yMin,
    yMax
  );


  graphAxis->GetXaxis()->SetLimits(
    10.,
    33.
  );


  graphAxis->GetXaxis()->SetTitleSize(0.05);
  graphAxis->GetYaxis()->SetTitleSize(0.05);

  graphAxis->GetXaxis()->SetLabelSize(0.045);
  graphAxis->GetYaxis()->SetLabelSize(0.045);

  graphAxis->GetXaxis()->SetTitleOffset(1.10);
  graphAxis->GetYaxis()->SetTitleOffset(1.35);


  if(graphL->GetN() > 0 &&
     graphAxis != graphL)
  {
    graphL->Draw("PL SAME");
  }


  if(graphR->GetN() > 0 &&
     graphAxis != graphR)
  {
    graphR->Draw("PL SAME");
  }


  // ============================================================
  // Legend
  // ============================================================

  TLegend* legend =
    new TLegend(
      0.70,
      0.75,
      0.88,
      0.88
    );


  legend->SetBorderSize(0);
  legend->SetFillStyle(0);

  legend->SetTextSize(0.045);


  if(graphL->GetN() > 0)
  {
    legend->AddEntry(
      graphL,
      "Side L",
      "lp"
    );
  }


  if(graphR->GetN() > 0)
  {
    legend->AddEntry(
      graphR,
      "Side R",
      "lp"
    );
  }


  legend->Draw();


  canvas->Modified();
  canvas->Update();


  // ============================================================
  // Save PNG + PDF
  // ============================================================

  canvas->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasName.c_str()
    )
  );


  canvas->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasName.c_str()
    )
  );


  delete legend;
  delete canvas;

  delete graphL;
  delete graphR;
}


// ============================================================================
// MAIN
// ============================================================================

void slopeDistributionSummary(
    const int barID = 8,
    const double Vov = 3.00,
    const int energyBin = 1
)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);


  // ============================================================
  // Input file
  // ============================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";


  // ============================================================
  // Output directory
  // ============================================================

  const std::string baseOutputDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/Slope_distribution_summary";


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
  //
  // ith1 = 10 DAC, therefore the slope is defined for ith2 > 10.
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
  // Open ROOT file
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
      << "[ERROR] Cannot open ROOT file:\n"
      << inputFileName
      << std::endl;

    return;
  }


  // ============================================================
  // Vectors for summary graphs
  // ============================================================

  std::vector<double> vthSlopeL;
  std::vector<double> vthSlopeR;

  std::vector<double> slopeMeanL;
  std::vector<double> slopeMeanErrL;

  std::vector<double> slopeMeanR;
  std::vector<double> slopeMeanErrR;

  std::vector<double> slopeSigmaL;
  std::vector<double> slopeSigmaErrL;

  std::vector<double> slopeSigmaR;
  std::vector<double> slopeSigmaErrR;


  std::vector<double> vthInvSlopeL;
  std::vector<double> vthInvSlopeR;

  std::vector<double> invSlopeMeanL;
  std::vector<double> invSlopeMeanErrL;

  std::vector<double> invSlopeMeanR;
  std::vector<double> invSlopeMeanErrR;

  std::vector<double> invSlopeSigmaL;
  std::vector<double> invSlopeSigmaErrL;

  std::vector<double> invSlopeSigmaR;
  std::vector<double> invSlopeSigmaErrR;


  // ============================================================
  // Text summary
  // ============================================================

  const std::string txtFileName =
    Form(
      "%s/gaussianFitSummary_bar%02d.txt",
      outputDir.c_str(),
      barID
    );


  std::ofstream txt(
    txtFileName.c_str()
  );


  txt
    << "# Gaussian peak fits of slope distributions\n"
    << "# bar = " << barID << "\n"
    << "# Vov = " << Vov << "\n"
    << "#\n"
    << "# quantity side ith2 "
    << "mean meanError sigma sigmaError chi2 ndf chi2ndf\n";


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


    // ==========================================================
    // Histogram names
    // ==========================================================

    std::vector<std::string> slopeNamesL =
    {
      Form(
        "h1_Slope_L_%s",
        label.c_str()
      ),

      Form(
        "h1_slope_L_%s",
        label.c_str()
      )
    };


    std::vector<std::string> slopeNamesR =
    {
      Form(
        "h1_Slope_R_%s",
        label.c_str()
      ),

      Form(
        "h1_slope_R_%s",
        label.c_str()
      )
    };


    std::vector<std::string> invSlopeNamesL =
    {
      Form(
        "h1_invSlope_L_%s",
        label.c_str()
      ),

      Form(
        "h1_invSlopeL_%s",
        label.c_str()
      )
    };


    std::vector<std::string> invSlopeNamesR =
    {
      Form(
        "h1_invSlope_R_%s",
        label.c_str()
      ),

      Form(
        "h1_invSlopeR_%s",
        label.c_str()
      )
    };


    // ==========================================================
    // Retrieve histograms
    // ==========================================================

    TH1* hSlopeL =
      GetHistogramWithFallback(
        inFile,
        slopeNamesL
      );


    TH1* hSlopeR =
      GetHistogramWithFallback(
        inFile,
        slopeNamesR
      );


    TH1* hInvSlopeL =
      GetHistogramWithFallback(
        inFile,
        invSlopeNamesL
      );


    TH1* hInvSlopeR =
      GetHistogramWithFallback(
        inFile,
        invSlopeNamesR
      );


    // ==========================================================
    // Fit slope L
    // ==========================================================

    if(hSlopeL)
    {
      GaussianFitResult fit =
        FitGaussianPeak(
          hSlopeL,
          Form(
            "f_slopeL_bar%02d_th%02d",
            barID,
            vth
          )
        );


      if(fit.valid)
      {
        vthSlopeL.push_back(vth);

        slopeMeanL.push_back(
          fit.mean
        );

        slopeMeanErrL.push_back(
          fit.meanError
        );

        slopeSigmaL.push_back(
          fit.sigma
        );

        slopeSigmaErrL.push_back(
          fit.sigmaError
        );


        const double chi2ndf =
          (fit.ndf > 0.) ?
          fit.chi2/fit.ndf :
          0.;


        txt
          << "Slope L "
          << vth << " "
          << fit.mean << " "
          << fit.meanError << " "
          << fit.sigma << " "
          << fit.sigmaError << " "
          << fit.chi2 << " "
          << fit.ndf << " "
          << chi2ndf
          << "\n";


        std::cout
          << "[Slope L] th = "
          << vth
          << "   mean = "
          << fit.mean
          << " +/- "
          << fit.meanError
          << "   sigma = "
          << fit.sigma
          << " +/- "
          << fit.sigmaError
          << std::endl;
      }
    }
    else
    {
      std::cerr
        << "[WARNING] Missing Slope L histogram for th "
        << vth
        << std::endl;
    }


    // ==========================================================
    // Fit slope R
    // ==========================================================

    if(hSlopeR)
    {
      GaussianFitResult fit =
        FitGaussianPeak(
          hSlopeR,
          Form(
            "f_slopeR_bar%02d_th%02d",
            barID,
            vth
          )
        );


      if(fit.valid)
      {
        vthSlopeR.push_back(vth);

        slopeMeanR.push_back(
          fit.mean
        );

        slopeMeanErrR.push_back(
          fit.meanError
        );

        slopeSigmaR.push_back(
          fit.sigma
        );

        slopeSigmaErrR.push_back(
          fit.sigmaError
        );


        const double chi2ndf =
          (fit.ndf > 0.) ?
          fit.chi2/fit.ndf :
          0.;


        txt
          << "Slope R "
          << vth << " "
          << fit.mean << " "
          << fit.meanError << " "
          << fit.sigma << " "
          << fit.sigmaError << " "
          << fit.chi2 << " "
          << fit.ndf << " "
          << chi2ndf
          << "\n";


        std::cout
          << "[Slope R] th = "
          << vth
          << "   mean = "
          << fit.mean
          << " +/- "
          << fit.meanError
          << "   sigma = "
          << fit.sigma
          << " +/- "
          << fit.sigmaError
          << std::endl;
      }
    }
    else
    {
      std::cerr
        << "[WARNING] Missing Slope R histogram for th "
        << vth
        << std::endl;
    }


    // ==========================================================
    // Fit inverse slope L
    // ==========================================================

    if(hInvSlopeL)
    {
      GaussianFitResult fit =
        FitGaussianPeak(
          hInvSlopeL,
          Form(
            "f_invSlopeL_bar%02d_th%02d",
            barID,
            vth
          )
        );


      if(fit.valid)
      {
        vthInvSlopeL.push_back(vth);

        invSlopeMeanL.push_back(
          fit.mean
        );

        invSlopeMeanErrL.push_back(
          fit.meanError
        );

        invSlopeSigmaL.push_back(
          fit.sigma
        );

        invSlopeSigmaErrL.push_back(
          fit.sigmaError
        );


        const double chi2ndf =
          (fit.ndf > 0.) ?
          fit.chi2/fit.ndf :
          0.;


        txt
          << "InvSlope L "
          << vth << " "
          << fit.mean << " "
          << fit.meanError << " "
          << fit.sigma << " "
          << fit.sigmaError << " "
          << fit.chi2 << " "
          << fit.ndf << " "
          << chi2ndf
          << "\n";


        std::cout
          << "[InvSlope L] th = "
          << vth
          << "   mean = "
          << fit.mean
          << " +/- "
          << fit.meanError
          << "   sigma = "
          << fit.sigma
          << " +/- "
          << fit.sigmaError
          << std::endl;
      }
    }
    else
    {
      std::cerr
        << "[WARNING] Missing InvSlope L histogram for th "
        << vth
        << std::endl;
    }


    // ==========================================================
    // Fit inverse slope R
    // ==========================================================

    if(hInvSlopeR)
    {
      GaussianFitResult fit =
        FitGaussianPeak(
          hInvSlopeR,
          Form(
            "f_invSlopeR_bar%02d_th%02d",
            barID,
            vth
          )
        );


      if(fit.valid)
      {
        vthInvSlopeR.push_back(vth);

        invSlopeMeanR.push_back(
          fit.mean
        );

        invSlopeMeanErrR.push_back(
          fit.meanError
        );

        invSlopeSigmaR.push_back(
          fit.sigma
        );

        invSlopeSigmaErrR.push_back(
          fit.sigmaError
        );


        const double chi2ndf =
          (fit.ndf > 0.) ?
          fit.chi2/fit.ndf :
          0.;


        txt
          << "InvSlope R "
          << vth << " "
          << fit.mean << " "
          << fit.meanError << " "
          << fit.sigma << " "
          << fit.sigmaError << " "
          << fit.chi2 << " "
          << fit.ndf << " "
          << chi2ndf
          << "\n";


        std::cout
          << "[InvSlope R] th = "
          << vth
          << "   mean = "
          << fit.mean
          << " +/- "
          << fit.meanError
          << "   sigma = "
          << fit.sigma
          << " +/- "
          << fit.sigmaError
          << std::endl;
      }
    }
    else
    {
      std::cerr
        << "[WARNING] Missing InvSlope R histogram for th "
        << vth
        << std::endl;
    }
  }


  // ============================================================
  // SUMMARY 1:
  // Gaussian mean of slope
  // ============================================================

  MakeSummaryGraph(
    vthSlopeL,
    slopeMeanL,
    slopeMeanErrL,

    vthSlopeR,
    slopeMeanR,
    slopeMeanErrR,

    "c_slopeGaussianMean_vs_ith2",

    "#mu_{S} [#muA/ns]",

    outputDir
  );


  // ============================================================
  // SUMMARY 2:
  // Gaussian sigma of slope
  // ============================================================

  MakeSummaryGraph(
    vthSlopeL,
    slopeSigmaL,
    slopeSigmaErrL,

    vthSlopeR,
    slopeSigmaR,
    slopeSigmaErrR,

    "c_slopeGaussianSigma_vs_ith2",

    "#sigma_{S} [#muA/ns]",

    outputDir
  );


  // ============================================================
  // SUMMARY 3:
  // Gaussian mean of inverse slope
  // ============================================================

  MakeSummaryGraph(
    vthInvSlopeL,
    invSlopeMeanL,
    invSlopeMeanErrL,

    vthInvSlopeR,
    invSlopeMeanR,
    invSlopeMeanErrR,

    "c_invSlopeGaussianMean_vs_ith2",

    "#mu_{1/S} [ns/#muA]",

    outputDir
  );


  // ============================================================
  // SUMMARY 4:
  // Gaussian sigma of inverse slope
  // ============================================================

  MakeSummaryGraph(
    vthInvSlopeL,
    invSlopeSigmaL,
    invSlopeSigmaErrL,

    vthInvSlopeR,
    invSlopeSigmaR,
    invSlopeSigmaErrR,

    "c_invSlopeGaussianSigma_vs_ith2",

    "#sigma_{1/S} [ns/#muA]",

    outputDir
  );


  // ============================================================
  // Cleanup
  // ============================================================

  txt.close();


  inFile->Close();
  delete inFile;


  std::cout
    << "\n[INFO] slopeDistributionSummary completed."
    << "\n[INFO] Output saved in:"
    << "\n       "
    << outputDir
    << std::endl;
}
