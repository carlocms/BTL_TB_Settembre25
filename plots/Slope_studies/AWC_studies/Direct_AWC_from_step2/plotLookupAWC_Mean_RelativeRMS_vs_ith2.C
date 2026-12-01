// ============================================================================
// plotLookupAWCSummaryVsIth2.C
//
// Summary of the LUT-based AWC coefficients as a function of ith2.
//
// The macro reads the linear fits already stored in the output ROOT file
// produced by moduleCharacterization_withRef_step2:
//
//   f_p1_deltaTL_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//   f_p1_deltaTR_tAveRefCor_vs_invSlopeLookup_barXX_VovY.YY_thZZ_energyBinNN
//
// The fit is:
//
//   DeltaT_raw [ps] = q0 + q1 * (1/S_LUT) [ns/uA]
//
// therefore:
//
//   AWC [uA] = q1 / 1000.
//
// For each ith2 the macro computes, separately for:
//
//   - All channels (32)
//   - Side L (16)
//   - Side R (16)
//
// the mean AWC and the channel-to-channel RMS.
//
// It produces ONLY two summary plots:
//
//   1) Mean AWC vs ith2
//      - y = mean AWC
//      - y error bar = channel-to-channel RMS
//
//   2) Relative RMS vs ith2
//
//        Relative RMS = RMS(AWC) / |Mean(AWC)| * 100 [%]
//
//      for All, L and R.
//
// Usage:
//   root -l
//   .L plotLookupAWCSummaryVsIth2.C+
//   plotLookupAWCSummaryVsIth2();
//
// ============================================================================

#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TLatex.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>


struct AWCStats
{
  int ith2 = -1;

  int n = 0;

  double mean = 0.;
  double rms = 0.;
  double relativeRMS = 0.;
};


// ============================================================================
// Compute mean, population RMS, and relative RMS
// ============================================================================
AWCStats ComputeStats(
    const std::vector<double>& values,
    const int ith2)
{
  AWCStats result;

  result.ith2 = ith2;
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


  if(std::abs(result.mean) > 1.e-12)
  {
    result.relativeRMS =
      100. *
      result.rms /
      std::abs(result.mean);
  }
  else
  {
    result.relativeRMS =
      std::numeric_limits<double>::quiet_NaN();
  }


  return result;
}


// ============================================================================
// Read one AWC coefficient from the stored step2 fit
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


  // q1 is in ps*uA/ns -> divide by 1000 to obtain AWC in uA.
  awc =
    q1/1000.;


  return true;
}


// ============================================================================
// Common graph style
// ============================================================================
void SetGraphStyle(
    TGraph* graph,
    const int markerStyle,
    const int color,
    const int lineStyle = 1)
{
  if(!graph)
    return;


  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.15);

  graph->SetMarkerColor(color);
  graph->SetLineColor(color);

  graph->SetLineWidth(2);
  graph->SetLineStyle(lineStyle);
}


// ============================================================================
// Determine Y range for the mean-AWC plot, including RMS error bars
// ============================================================================
std::pair<double,double> GetMeanPlotRange(
    const std::vector<AWCStats>& allStats,
    const std::vector<AWCStats>& lStats,
    const std::vector<AWCStats>& rStats)
{
  double ymin =
    std::numeric_limits<double>::max();

  double ymax =
    -std::numeric_limits<double>::max();


  const std::vector<const std::vector<AWCStats>*> groups =
  {
    &allStats,
    &lStats,
    &rStats
  };


  for(const auto* group : groups)
  {
    for(const auto& result : *group)
    {
      if(result.n == 0)
        continue;

      ymin =
        std::min(
          ymin,
          result.mean-result.rms
        );

      ymax =
        std::max(
          ymax,
          result.mean+result.rms
        );
    }
  }


  if(!(ymax > ymin))
    return {-1.,1.};


  double span =
    ymax-ymin;


  if(span <= 0.)
    span = 1.;


  return {
    ymin-0.15*span,
    ymax+0.15*span
  };
}


// ============================================================================
// Plot 1:
// Mean AWC vs ith2 with RMS as vertical error bar
// ============================================================================
void MakeMeanAWCPlot(
    const std::vector<AWCStats>& allStats,
    const std::vector<AWCStats>& lStats,
    const std::vector<AWCStats>& rStats,
    const std::string& outputDir)
{
  TGraphErrors* gAll =
    new TGraphErrors();

  TGraphErrors* gL =
    new TGraphErrors();

  TGraphErrors* gR =
    new TGraphErrors();


  gAll->SetName(
    "g_meanAWC_vs_ith2_all"
  );

  gL->SetName(
    "g_meanAWC_vs_ith2_L"
  );

  gR->SetName(
    "g_meanAWC_vs_ith2_R"
  );


  int pAll = 0;
  int pL = 0;
  int pR = 0;


  for(const auto& result : allStats)
  {
    if(result.n == 0)
      continue;

    gAll->SetPoint(
      pAll,
      result.ith2,
      result.mean
    );

    gAll->SetPointError(
      pAll,
      0.,
      result.rms
    );

    ++pAll;
  }


  for(const auto& result : lStats)
  {
    if(result.n == 0)
      continue;

    gL->SetPoint(
      pL,
      result.ith2,
      result.mean
    );

    gL->SetPointError(
      pL,
      0.,
      result.rms
    );

    ++pL;
  }


  for(const auto& result : rStats)
  {
    if(result.n == 0)
      continue;

    gR->SetPoint(
      pR,
      result.ith2,
      result.mean
    );

    gR->SetPointError(
      pR,
      0.,
      result.rms
    );

    ++pR;
  }


  SetGraphStyle(
    gAll,
    20,
    kBlack,
    2
  );

  SetGraphStyle(
    gL,
    21,
    kRed+1,
    1
  );

  SetGraphStyle(
    gR,
    22,
    kBlue+1,
    1
  );


  const auto yRange =
    GetMeanPlotRange(
      allStats,
      lStats,
      rStats
    );


  TCanvas* canvas =
    new TCanvas(
      "c_meanAWC_vs_ith2",
      "",
      1000,
      700
    );


  canvas->SetLeftMargin(0.15);
  canvas->SetBottomMargin(0.13);
  canvas->SetGridy();
  

  gAll->SetTitle(
    ";i_{th2} [DAC];Mean AWC [#muA]"
  );


  gAll->Draw("APL");


  gAll->GetXaxis()->SetLimits(
    10.,
    33.
  );

  gAll->GetYaxis()->SetRangeUser(
    yRange.first,
    yRange.second);


  gAll->GetXaxis()->SetTitleSize(0.05);
  gAll->GetYaxis()->SetTitleSize(0.05);

  gAll->GetXaxis()->SetLabelSize(0.045);
  gAll->GetYaxis()->SetLabelSize(0.045);

  gAll->GetXaxis()->SetTitleOffset(1.05);
  gAll->GetYaxis()->SetTitleOffset(1.25);


  gL->Draw("PL SAME");
  gR->Draw("PL SAME");


  TLegend* legend =
    new TLegend(
      0.66,
      0.70,
      0.88,
      0.88
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.040);


  legend->AddEntry(
    gAll,
    "All channels",
    "lp"
  );

  legend->AddEntry(
    gL,
    "Side L",
    "lp"
  );

  legend->AddEntry(
    gR,
    "Side R",
    "lp"
  );


  legend->Draw();


  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.035);

  latex.DrawLatex(
    0.17,
    0.92,
    "Error bars = channel-to-channel RMS"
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

  delete gAll;
  delete gL;
  delete gR;
}


// ============================================================================
// Plot 2:
// Relative channel-to-channel RMS vs ith2
// ============================================================================
void MakeRelativeRMSPlot(
    const std::vector<AWCStats>& allStats,
    const std::vector<AWCStats>& lStats,
    const std::vector<AWCStats>& rStats,
    const std::string& outputDir)
{
  TGraph* gAll =
    new TGraph();

  TGraph* gL =
    new TGraph();

  TGraph* gR =
    new TGraph();


  gAll->SetName(
    "g_relativeRMS_AWC_vs_ith2_all"
  );

  gL->SetName(
    "g_relativeRMS_AWC_vs_ith2_L"
  );

  gR->SetName(
    "g_relativeRMS_AWC_vs_ith2_R"
  );


  int pAll = 0;
  int pL = 0;
  int pR = 0;


  double ymax = 0.;


  for(const auto& result : allStats)
  {
    if(result.n == 0 ||
       !std::isfinite(result.relativeRMS))
    {
      continue;
    }


    gAll->SetPoint(
      pAll,
      result.ith2,
      result.relativeRMS
    );

    ymax =
      std::max(
        ymax,
        result.relativeRMS
      );

    ++pAll;
  }


  for(const auto& result : lStats)
  {
    if(result.n == 0 ||
       !std::isfinite(result.relativeRMS))
    {
      continue;
    }


    gL->SetPoint(
      pL,
      result.ith2,
      result.relativeRMS
    );

    ymax =
      std::max(
        ymax,
        result.relativeRMS
      );

    ++pL;
  }


  for(const auto& result : rStats)
  {
    if(result.n == 0 ||
       !std::isfinite(result.relativeRMS))
    {
      continue;
    }


    gR->SetPoint(
      pR,
      result.ith2,
      result.relativeRMS
    );

    ymax =
      std::max(
        ymax,
        result.relativeRMS
      );

    ++pR;
  }


  SetGraphStyle(
    gAll,
    20,
    kBlack,
    2
  );

  SetGraphStyle(
    gL,
    21,
    kRed+1,
    1
  );

  SetGraphStyle(
    gR,
    22,
    kBlue+1,
    1
  );


  TCanvas* canvas =
    new TCanvas(
      "c_relativeRMS_AWC_vs_ith2",
      "",
      1000,
      700
    );


  canvas->SetLeftMargin(0.15);
  canvas->SetBottomMargin(0.13);
  canvas->SetGridy();
  canvas->SetLogy();

  gAll->SetTitle(
    ";i_{th2} [DAC];RMS(AWC) / |Mean(AWC)| [%]"
  );


  gAll->Draw("APL");


  gAll->GetXaxis()->SetLimits(
    10.,
    33.
  );


  gAll->GetYaxis()->SetRangeUser(
    1.,
    2.20*ymax
  );


  gAll->GetXaxis()->SetTitleSize(0.05);
  gAll->GetYaxis()->SetTitleSize(0.05);

  gAll->GetXaxis()->SetLabelSize(0.045);
  gAll->GetYaxis()->SetLabelSize(0.045);

  gAll->GetXaxis()->SetTitleOffset(1.05);
  gAll->GetYaxis()->SetTitleOffset(1.25);


  gL->Draw("PL SAME");
  gR->Draw("PL SAME");


  TLegend* legend =
    new TLegend(
      0.66,
      0.70,
      0.88,
      0.88
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.040);


  legend->AddEntry(
    gAll,
    "All channels",
    "lp"
  );

  legend->AddEntry(
    gL,
    "Side L",
    "lp"
  );

  legend->AddEntry(
    gR,
    "Side R",
    "lp"
  );


  legend->Draw();


  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.033);

  latex.DrawLatex(
    0.17,
    0.92,
    "Relative spread = RMS(AWC) / |Mean(AWC)|"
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

  delete gAll;
  delete gL;
  delete gR;
}


// ============================================================================
// MAIN
// ============================================================================
void plotLookupAWCSummaryVsIth2(
    const char* inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const char* outputDir =
      "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_summary",
    const double Vov = 3.00,
    const int energyBin = 1
)
{
  gStyle->SetOptStat(0);


  const std::vector<int> thresholds =
  {
    11,
    12,
    13,
    18,
    25,
    32
  };


  gSystem->mkdir(
    outputDir,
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


  std::vector<AWCStats> statsAll;
  std::vector<AWCStats> statsL;
  std::vector<AWCStats> statsR;


  // ==========================================================================
  // Threshold loop
  // ==========================================================================
  for(const int ith2 : thresholds)
  {
    std::vector<double> valuesAll;
    std::vector<double> valuesL;
    std::vector<double> valuesR;


    for(int barID = 0; barID < 16; ++barID)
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
        valuesL.push_back(
          awcL
        );

        valuesAll.push_back(
          awcL
        );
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
        valuesR.push_back(
          awcR
        );

        valuesAll.push_back(
          awcR
        );
      }
    }


    const AWCStats currentAll =
      ComputeStats(
        valuesAll,
        ith2
      );

    const AWCStats currentL =
      ComputeStats(
        valuesL,
        ith2
      );

    const AWCStats currentR =
      ComputeStats(
        valuesR,
        ith2
      );


    statsAll.push_back(
      currentAll
    );

    statsL.push_back(
      currentL
    );

    statsR.push_back(
      currentR
    );


    // ------------------------------------------------------------------------
    // Terminal summary
    // ------------------------------------------------------------------------
    std::cout
      << "\n"
      << "============================================================\n"
      << "ith2 = "
      << ith2
      << " DAC"
      << "\n"
      << "All: N = "
      << currentAll.n
      << "   mean = "
      << currentAll.mean
      << " uA   RMS = "
      << currentAll.rms
      << " uA   rel.RMS = "
      << currentAll.relativeRMS
      << " %"
      << "\n"
      << "L  : N = "
      << currentL.n
      << "   mean = "
      << currentL.mean
      << " uA   RMS = "
      << currentL.rms
      << " uA   rel.RMS = "
      << currentL.relativeRMS
      << " %"
      << "\n"
      << "R  : N = "
      << currentR.n
      << "   mean = "
      << currentR.mean
      << " uA   RMS = "
      << currentR.rms
      << " uA   rel.RMS = "
      << currentR.relativeRMS
      << " %"
      << "\n"
      << "============================================================"
      << std::endl;
  }


  // ==========================================================================
  // Plot 1:
  // Mean AWC vs ith2, error bar = channel-to-channel RMS
  // ==========================================================================
  MakeMeanAWCPlot(
    statsAll,
    statsL,
    statsR,
    outputDir
  );


  // ==========================================================================
  // Plot 2:
  // Relative RMS vs ith2
  // ==========================================================================
  MakeRelativeRMSPlot(
    statsAll,
    statsL,
    statsR,
    outputDir
  );


  inputFile->Close();
  delete inputFile;


  std::cout
    << "\n[INFO] Summary plots saved in:\n"
    << outputDir
    << std::endl;
}

