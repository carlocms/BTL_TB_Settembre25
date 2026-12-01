// ============================================================================
// plotLookupAWCDistributions_fromStep2.C
//
// Read the AWC coefficients directly from the linear TF1 fits already stored
// in the output ROOT file of moduleCharacterization_withRef_step2.
//
// Stored fit names:
//
//   f_p1_deltaTL_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//   f_p1_deltaTR_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//
// In step2:
//
//   DeltaT_raw [ps] = q0 + q1 * (1/S_LUT) [ns/uA]
//
// therefore:
//
//   AWC [uA] = q1 / 1000.
//
// For every ith2 this macro produces:
//
//   1) AWC distribution for ALL 32 module channels;
//   2) overlaid AWC distributions for Side L and Side R.
//
// Mean and RMS are printed on both plots.
//
// Usage:
//   root -l
//   .L plotLookupAWCDistributions_fromStep2.C+
//   plotLookupAWCDistributions_fromStep2();
//
// ============================================================================

#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>


struct AWCStats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
};


// ============================================================================
// Mean and population RMS of the channel AWC values
// ============================================================================
AWCStats ComputeAWCStats(
    const std::vector<double>& values)
{
  AWCStats result;

  result.n =
    static_cast<int>(values.size());

  if(result.n == 0)
    return result;


  result.mean =
    std::accumulate(
      values.begin(),
      values.end(),
      0.
    ) /
    static_cast<double>(result.n);


  double variance = 0.;

  for(const double value : values)
  {
    variance +=
      (value-result.mean) *
      (value-result.mean);
  }

  variance /=
    static_cast<double>(result.n);


  result.rms =
    std::sqrt(
      std::max(
        0.,
        variance
      )
    );


  return result;
}


// ============================================================================
// Common X range for the ALL and L/R distributions of a given ith2
// ============================================================================
std::pair<double,double> GetAWCRange(
    const std::vector<double>& values)
{
  if(values.empty())
    return {-1.,1.};


  double xmin =
    *std::min_element(
      values.begin(),
      values.end()
    );

  double xmax =
    *std::max_element(
      values.begin(),
      values.end()
    );


  double span =
    xmax-xmin;


  if(span <= 0.)
  {
    span =
      std::max(
        0.20*std::abs(xmax),
        0.10
      );
  }


  xmin -= 0.20*span;
  xmax += 0.20*span;


  return {
    xmin,
    xmax
  };
}


// ============================================================================
// Read AWC from one stored step2 fit
// ============================================================================
bool ReadAWCFromStoredFit(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin,
    double& awc)
{
  if(!inputFile)
    return false;


  const char sideChar =
    side == "L" ? 'L' : 'R';


  const std::string fitName =
    Form(
      "f_p1_deltaT%c_tAveRefCor_vs_invSlopeLookup_"
      "bar%02d_Vov%.02f_th%02d_energyBin%02d",
      sideChar,
      barID,
      Vov,
      ith2,
      energyBin
    );


  TF1* fit =
    dynamic_cast<TF1*>(
      inputFile->Get(
        fitName.c_str()
      )
    );


  if(!fit)
  {
    std::cerr
      << "[WARNING] Missing fit: "
      << fitName
      << std::endl;

    return false;
  }


  if(fit->GetNpar() < 2)
  {
    std::cerr
      << "[WARNING] Invalid fit: "
      << fitName
      << std::endl;

    return false;
  }


  const double q1 =
    fit->GetParameter(1);


  if(!std::isfinite(q1))
  {
    std::cerr
      << "[WARNING] Non-finite q1: "
      << fitName
      << std::endl;

    return false;
  }


  // q1 has units ps*uA/ns.
  // Divide by 1000 because DeltaT is stored in ps.
  awc =
    q1/1000.;


  return true;
}


// ============================================================================
// Plot 1: distribution of AWC values for all module channels
// ============================================================================
void MakeAllChannelPlot(
    const std::vector<double>& valuesAll,
    const int ith2,
    const double Vov,
    const int energyBin,
    const std::string& outputDir,
    const std::pair<double,double>& xRange)
{
  if(valuesAll.empty())
    return;


  const AWCStats stats =
    ComputeAWCStats(
      valuesAll
    );


  const int nBins = 20;


  TH1D* histAll =
    new TH1D(
      Form(
        "h_AWC_allChannels_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        Vov,
        energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xRange.first,
      xRange.second
    );


  for(const double value : valuesAll)
    histAll->Fill(value);


  histAll->SetStats(0);

  histAll->SetLineColor(kBlack);
  histAll->SetLineWidth(2);


  TCanvas* canvas =
    new TCanvas(
      Form(
        "c_AWC_allChannels_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        Vov,
        energyBin
      ),
      "",
      900,
      700
    );


  canvas->SetLeftMargin(0.14);
  canvas->SetBottomMargin(0.13);


  histAll->SetMaximum(
    1.30*histAll->GetMaximum()
  );


  histAll->GetXaxis()->SetTitleSize(0.05);
  histAll->GetYaxis()->SetTitleSize(0.05);

  histAll->GetXaxis()->SetLabelSize(0.045);
  histAll->GetYaxis()->SetLabelSize(0.045);

  histAll->GetXaxis()->SetTitleOffset(1.05);
  histAll->GetYaxis()->SetTitleOffset(1.20);


  histAll->Draw("HIST");


  TLegend* legend =
    new TLegend(
      0.58,
      0.69,
      0.88,
      0.88
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.040);


  legend->AddEntry(
    histAll,
    "All channels",
    "l"
  );

  legend->AddEntry(
    (TObject*)0,
    Form(
      "Mean = %.3f #muA",
      stats.mean
    ),
    ""
  );

  legend->AddEntry(
    (TObject*)0,
    Form(
      "RMS = %.3f #muA",
      stats.rms
    ),
    ""
  );


  legend->Draw();


  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.043);

  latex.DrawLatex(
    0.16,
    0.92,
    Form(
      "i_{th2} = %d DAC",
      ith2
    )
  );


  canvas->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvas->GetName()
    )
  );

  canvas->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvas->GetName()
    )
  );


  delete legend;
  delete canvas;
  delete histAll;
}


// ============================================================================
// Plot 2: overlaid AWC distributions for Side L and Side R
// ============================================================================
void MakeLROverlayPlot(
    const std::vector<double>& valuesL,
    const std::vector<double>& valuesR,
    const int ith2,
    const double Vov,
    const int energyBin,
    const std::string& outputDir,
    const std::pair<double,double>& xRange)
{
  if(valuesL.empty() && valuesR.empty())
    return;


  const AWCStats statsL =
    ComputeAWCStats(
      valuesL
    );

  const AWCStats statsR =
    ComputeAWCStats(
      valuesR
    );


  const int nBins = 20;


  TH1D* histL =
    new TH1D(
      Form(
        "h_AWC_sideL_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        Vov,
        energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xRange.first,
      xRange.second
    );


  TH1D* histR =
    new TH1D(
      Form(
        "h_AWC_sideR_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        Vov,
        energyBin
      ),
      ";AWC [#muA];Entries",
      nBins,
      xRange.first,
      xRange.second
    );


  for(const double value : valuesL)
    histL->Fill(value);

  for(const double value : valuesR)
    histR->Fill(value);


  histL->SetStats(0);
  histR->SetStats(0);


  // Requested convention:
  //   L = red
  //   R = blue
  histL->SetLineColor(kRed+1);
  histR->SetLineColor(kBlue+1);

  histL->SetLineWidth(2);
  histR->SetLineWidth(2);


  const double yMax =
    std::max(
      histL->GetMaximum(),
      histR->GetMaximum()
    );


  TCanvas* canvas =
    new TCanvas(
      Form(
        "c_AWC_LRoverlay_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        Vov,
        energyBin
      ),
      "",
      900,
      700
    );


  canvas->SetLeftMargin(0.14);
  canvas->SetBottomMargin(0.13);


  histL->SetMaximum(
    1.35*yMax
  );


  histL->GetXaxis()->SetTitleSize(0.05);
  histL->GetYaxis()->SetTitleSize(0.05);

  histL->GetXaxis()->SetLabelSize(0.045);
  histL->GetYaxis()->SetLabelSize(0.045);

  histL->GetXaxis()->SetTitleOffset(1.05);
  histL->GetYaxis()->SetTitleOffset(1.20);


  histL->Draw("HIST");
  histR->Draw("HIST SAME");


  TLegend* legend =new TLegend(0.28,0.68,0.7,0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.036);

  legend->AddEntry(histL,Form("Side L: Mean = %.3f #muA, RMS = %.3f #muA",statsL.mean,statsL.rms),"l");
  legend->AddEntry(histR,Form("Side R: Mean = %.3f #muA, RMS = %.3f #muA",statsR.mean,statsR.rms),"l");
  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.043);

  latex.DrawLatex(
    0.16,
    0.92,
    Form(
      "i_{th2} = %d DAC",
      ith2
    )
  );


  canvas->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvas->GetName()
    )
  );

  canvas->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvas->GetName()
    )
  );


  delete legend;
  delete canvas;

  delete histL;
  delete histR;
}


// ============================================================================
// MAIN
// ============================================================================
void plotLookupAWCDistributions_fromStep2(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const char* outputBaseDir =
      "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_distributions",
    const double Vov = 3.00,
    const int energyBin = 1
)
{
  gStyle->SetOptStat(0);


  // LUT is available only for ith2 > ith1 = 10 DAC.
  const std::vector<int> thresholds =
  {
    11,
    12,
    13,
    18,
    25,
    32
  };


  const std::string outputDir =
    outputBaseDir;


  gSystem->mkdir(
    outputDir.c_str(),
    true
  );


  TFile* inputFile =
    TFile::Open(
      inputFileName,
      "READ"
    );


  if(!inputFile || inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open ROOT file:\n"
      << inputFileName
      << std::endl;

    return;
  }


  // ==========================================================================
  // Threshold loop
  // ==========================================================================
  for(const int ith2 : thresholds)
  {
    std::vector<double> valuesL;
    std::vector<double> valuesR;
    std::vector<double> valuesAll;


    // ========================================================================
    // All 16 bars -> 32 channels
    // ========================================================================
    for(int barID = 3; barID < 13; ++barID)
    {
      double awcL = 0.;
      double awcR = 0.;


      if(ReadAWCFromStoredFit(
           inputFile,
           barID,
           "L",
           Vov,
           ith2,
           energyBin,
           awcL
         ))
      {
        valuesL.push_back(awcL);
        valuesAll.push_back(awcL);
      }


      if(ReadAWCFromStoredFit(
           inputFile,
           barID,
           "R",
           Vov,
           ith2,
           energyBin,
           awcR
         ))
      {
        valuesR.push_back(awcR);
        valuesAll.push_back(awcR);
      }
    }


    if(valuesAll.empty())
    {
      std::cerr
        << "[SKIP] No AWC values found for ith2 = "
        << ith2
        << std::endl;

      continue;
    }


    // ========================================================================
    // Print numerical summary
    // ========================================================================
    const AWCStats statsAll =
      ComputeAWCStats(
        valuesAll
      );

    const AWCStats statsL =
      ComputeAWCStats(
        valuesL
      );

    const AWCStats statsR =
      ComputeAWCStats(
        valuesR
      );


    std::cout
      << "\n"
      << "============================================================\n"
      << "ith2 = "
      << ith2
      << " DAC"
      << "\n"
      << "All channels : N = "
      << statsAll.n
      << "   Mean = "
      << statsAll.mean
      << " uA   RMS = "
      << statsAll.rms
      << " uA"
      << "\n"
      << "Side L       : N = "
      << statsL.n
      << "   Mean = "
      << statsL.mean
      << " uA   RMS = "
      << statsL.rms
      << " uA"
      << "\n"
      << "Side R       : N = "
      << statsR.n
      << "   Mean = "
      << statsR.mean
      << " uA   RMS = "
      << statsR.rms
      << " uA"
      << "\n"
      << "============================================================"
      << std::endl;


    // Same x-range in the two plots for direct visual comparison.
    const auto xRange =
      GetAWCRange(
        valuesAll
      );


    // Plot 1: full module
    MakeAllChannelPlot(
      valuesAll,
      ith2,
      Vov,
      energyBin,
      outputDir,
      xRange
    );


    // Plot 2: Side L vs Side R
    MakeLROverlayPlot(
      valuesL,
      valuesR,
      ith2,
      Vov,
      energyBin,
      outputDir,
      xRange
    );
  }


  inputFile->Close();
  delete inputFile;


  std::cout
    << "\n[INFO] Plots saved in:\n"
    << outputDir
    << std::endl;
}
