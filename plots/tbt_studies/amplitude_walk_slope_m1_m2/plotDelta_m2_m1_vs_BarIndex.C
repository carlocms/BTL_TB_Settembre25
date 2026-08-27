#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TGaxis.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>


// ==========================================================
// Result extracted from one pol1 fit
// ==========================================================

struct SlopeResult
{
  double value = 0.;
  double error = 0.;
  bool valid = false;
};


// ==========================================================
// Retrieve one TF1 and extract parameter p1
// ==========================================================

SlopeResult GetSlopeResult(
    TFile* inputFile,
    const std::string& functionPrefix,
    const int bar,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  SlopeResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
    return result;

  const std::string functionName =
    Form(
      "%sbar%02d_Vov%.2f_th%02d_energyBin%02d",
      functionPrefix.c_str(),
      bar,
      Vov,
      ith2,
      energyBin
    );

  /*
   * When no cycle is specified, TFile::Get returns the
   * most recent ROOT cycle.
   */
  TF1* fit =
    dynamic_cast<TF1*>(
      inputFile->Get(functionName.c_str())
    );

  if(fit == nullptr)
  {
    std::cerr
      << "[WARNING] Function not found: "
      << functionName
      << std::endl;

    return result;
  }

  if(fit->GetNpar() < 2)
  {
    std::cerr
      << "[WARNING] Function has fewer than two parameters: "
      << functionName
      << std::endl;

    return result;
  }

  result.value = fit->GetParameter(1);
  result.error = fit->GetParError(1);

  result.valid =
    std::isfinite(result.value) &&
    std::isfinite(result.error) &&
    result.error >= 0.;

  return result;
}


// ==========================================================
// Style one graph corresponding to one ith2 value
// ==========================================================

void StyleDeltaMGraph(
    TGraphErrors* graph,
    const std::size_t graphIndex)
{
  if(graph == nullptr)
    return;

  static const std::vector<int> colors =
  {
    kBlack,
    kRed+1,
    kBlue+1,
    kGreen+2,
    kMagenta+1,
    kOrange+7,
    kCyan+2,
    kViolet+1,
    kAzure+2,
    kPink+1
  };

  static const std::vector<int> markerStyles =
  {
    20,
    21,
    22,
    23,
    24,
    25,
    26,
    27,
    28,
    30
  };

  const std::size_t styleIndex =
    graphIndex % colors.size();

  graph->SetLineColor(
    colors.at(styleIndex)
  );

  graph->SetMarkerColor(
    colors.at(styleIndex)
  );

  graph->SetMarkerStyle(
    markerStyles.at(styleIndex)
  );

  graph->SetMarkerSize(0.9);
  graph->SetLineWidth(2);
}


// ==========================================================
// Find the first non-empty graph
// ==========================================================

TGraphErrors* GetFirstNonEmptyGraph(
    const std::vector<TGraphErrors*>& graphs)
{
  for(TGraphErrors* graph : graphs)
  {
    if(graph != nullptr && graph->GetN() > 0)
      return graph;
  }

  return nullptr;
}


// ==========================================================
// Automatic common Y range for all ith2 graphs
// ==========================================================

bool SetAutomaticDeltaMYRange(
    TGraphErrors* axisGraph,
    const std::vector<TGraphErrors*>& graphs,
    const double lowerMarginFraction = 0.10,
    const double upperMarginFraction = 0.35,
    const double minimumHalfWidth = 0.02,
    const bool includeZero = true)
{
  if(axisGraph == nullptr)
    return false;

  double globalMinimum =
    std::numeric_limits<double>::max();

  double globalMaximum =
    -std::numeric_limits<double>::max();

  int validPoints = 0;

  for(const TGraphErrors* graph : graphs)
  {
    if(graph == nullptr)
      continue;

    for(int point = 0;
        point < graph->GetN();
        ++point)
    {
      double x = 0.;
      double y = 0.;

      graph->GetPoint(
        point,
        x,
        y
      );

      const double errorY =
        std::abs(
          graph->GetErrorY(point)
        );

      if(!std::isfinite(y) ||
         !std::isfinite(errorY))
      {
        continue;
      }

      globalMinimum =
        std::min(
          globalMinimum,
          y-errorY
        );

      globalMaximum =
        std::max(
          globalMaximum,
          y+errorY
        );

      ++validPoints;
    }
  }

  if(validPoints == 0)
    return false;

  if(includeZero)
  {
    globalMinimum =
      std::min(
        globalMinimum,
        0.
      );

    globalMaximum =
      std::max(
        globalMaximum,
        0.
      );
  }

  double ySpan =
    globalMaximum-globalMinimum;

  ySpan =
    std::max(
      ySpan,
      2.*minimumHalfWidth
    );

  axisGraph->GetYaxis()->SetRangeUser(
    globalMinimum-lowerMarginFraction*ySpan,
    globalMaximum+upperMarginFraction*ySpan
  );

  return true;
}


// ==========================================================
// Draw the graphs for one detector side
// ==========================================================

void DrawDeltaMGraphs(
    const std::vector<TGraphErrors*>& graphs,
    const std::vector<int>& thresholds,
    const std::string& side,
    const double selectedVov,
    const int selectedEnergyBin,
    const std::string& outputFileName)
{
  TGraphErrors* firstGraph =
    GetFirstNonEmptyGraph(graphs);

  if(firstGraph == nullptr)
  {
    std::cerr
      << "[WARNING] No valid graphs for side "
      << side
      << std::endl;

    return;
  }

  TCanvas* canvas =
    new TCanvas(
      Form(
        "c_deltaM_vs_barIndex_side%s",
        side.c_str()
      ),
      "",
      1000,
      750
    );

  canvas->SetGridx();
  canvas->SetGridy();

  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);
  //canvas->SetTopMargin(0.08);

  bool firstGraphDrawn = false;

  for(TGraphErrors* graph : graphs)
  {
    if(graph == nullptr || graph->GetN() == 0)
      continue;

    if(!firstGraphDrawn)
    {
      graph->SetTitle(
        ";DUT bar index;"
        "m_{2}-m_{1} [ps/ADC]"
      );

      graph->Draw("APL");

      graph->GetXaxis()->SetLimits(
        -0.5,
        15.5
      );

      graph->GetXaxis()->SetNdivisions(16);

      graph->GetXaxis()->CenterTitle();
      graph->GetYaxis()->CenterTitle();

      graph->GetXaxis()->SetTitleOffset(1.10);
      graph->GetYaxis()->SetTitleOffset(1.40);

      SetAutomaticDeltaMYRange(
        graph,
        graphs,
        0.10,
        0.35,
        0.02,
        true
      );

      firstGraphDrawn = true;
    }
    else
    {
      graph->Draw("PL SAME");
    }
  }

  canvas->Modified();
  canvas->Update();

  // ========================================================
  // Zero line
  // ========================================================

  TLine* zeroLine =
    new TLine(
      -0.5,
      0.,
      15.5,
      0.
    );

  zeroLine->SetLineColor(kGray+2);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("SAME");

  // ========================================================
  // Legend
  // ========================================================

  TLegend* legend =
    new TLegend(
      0.15,
      0.67,
      0.52,
      0.87
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.030);
  legend->SetNColumns(2);

  for(std::size_t index = 0;
      index < graphs.size();
      ++index)
  {
    if(graphs.at(index) == nullptr ||
       graphs.at(index)->GetN() == 0)
    {
      continue;
    }

    legend->AddEntry(
      graphs.at(index),
      Form(
        "i_{th2} = %d DAC",
        thresholds.at(index)
      ),
      "pl"
    );
  }

  legend->Draw();

  // ========================================================
  // Header labels
  // ========================================================

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.05);
  latex.DrawLatex(
    0.13,
    0.91,
    "CMS"
  );

  latex.SetTextFont(52);
  latex.SetTextSize(0.038);
  latex.DrawLatex(
    0.22,
    0.91,
    "Private work"
  );

  latex.SetTextFont(42);
  latex.SetTextSize(0.038);
  latex.DrawLatex(
    0.77,
    0.91,
    "BTL Test Beam"
  );

  latex.SetTextSize(0.034);
  latex.DrawLatex(
    0.62,
    0.84,
    Form(
      "DUT side %s",
      side.c_str()
    )
  );

  latex.DrawLatex(
    0.62,
    0.79,
    Form(
      "V_{ov} = %.2f V",
      selectedVov
    )
  );

  canvas->Modified();
  canvas->Update();

  canvas->SaveAs(
    outputFileName.c_str()
  );

  delete legend;
  delete zeroLine;
  delete canvas;
}


// ==========================================================
// Main function
// ==========================================================

void plotDeltaMSlopeVsBarIndex(
    const std::string& inputFileName =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
      "Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/"
      "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1,
    const std::string& outputDirectory = ".")
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  TGaxis::SetMaxDigits(6);

  TFile* inputFile =
    TFile::Open(
      inputFileName.c_str(),
      "READ"
    );

  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input file: "
      << inputFileName
      << std::endl;

    return;
  }

  if(gSystem->AccessPathName(
       outputDirectory.c_str()))
  {
    const int returnCode =
      gSystem->mkdir(
        outputDirectory.c_str(),
        true
      );

    if(returnCode != 0)
    {
      std::cerr
        << "[ERROR] Cannot create output directory: "
        << outputDirectory
        << std::endl;

      inputFile->Close();
      delete inputFile;

      return;
    }
  }

  const std::vector<int> thresholds =
  {
    7,
    8,
    9,
    10,
    11,
    12,
    13,
    18,
    25,
    32
  };

  const int firstBar = 0;
  const int lastBar  = 15;

  // ========================================================
  // Fit prefixes
  // ========================================================

  const std::string time1PrefixL =
    "f_p1_deltaT_tL_tAveRefCor_vs_eL_";

  const std::string time1PrefixR =
    "f_p1_deltaT_tR_tAveRefCor_vs_eR_";

  const std::string time2PrefixL =
    "f_p1_DeltaTime2_vs_energy_L_";

  const std::string time2PrefixR =
    "f_p1_DeltaTime2_vs_energy_R_";

  std::vector<TGraphErrors*> graphsLeft;
  std::vector<TGraphErrors*> graphsRight;

  graphsLeft.reserve(
    thresholds.size()
  );

  graphsRight.reserve(
    thresholds.size()
  );

  // ========================================================
  // One TGraphErrors for each ith2
  // ========================================================

  for(std::size_t thresholdIndex = 0;
      thresholdIndex < thresholds.size();
      ++thresholdIndex)
  {
    const int ith2 =
      thresholds.at(thresholdIndex);

    TGraphErrors* graphLeft =
      new TGraphErrors();

    TGraphErrors* graphRight =
      new TGraphErrors();

    graphLeft->SetName(
      Form(
        "g_deltaM_L_vs_barIndex_th%02d",
        ith2
      )
    );

    graphRight->SetName(
      Form(
        "g_deltaM_R_vs_barIndex_th%02d",
        ith2
      )
    );

    StyleDeltaMGraph(
      graphLeft,
      thresholdIndex
    );

    StyleDeltaMGraph(
      graphRight,
      thresholdIndex
    );

    // ======================================================
    // Loop over DUT bars
    // ======================================================

    for(int bar = firstBar;
        bar <= lastBar;
        ++bar)
    {
      const SlopeResult m1Left =
        GetSlopeResult(
          inputFile,
          time1PrefixL,
          bar,
          selectedVov,
          ith2,
          selectedEnergyBin
        );

      const SlopeResult m2Left =
        GetSlopeResult(
          inputFile,
          time2PrefixL,
          bar,
          selectedVov,
          ith2,
          selectedEnergyBin
        );

      const SlopeResult m1Right =
        GetSlopeResult(
          inputFile,
          time1PrefixR,
          bar,
          selectedVov,
          ith2,
          selectedEnergyBin
        );

      const SlopeResult m2Right =
        GetSlopeResult(
          inputFile,
          time2PrefixR,
          bar,
          selectedVov,
          ith2,
          selectedEnergyBin
        );

      // ----------------------------------------------------
      // Left side
      // ----------------------------------------------------

      if(m1Left.valid && m2Left.valid)
      {
        const double deltaM =
          m2Left.value-m1Left.value;

        /*
         * The covariance is unavailable. Errors are propagated
         * assuming m1 and m2 to be uncorrelated.
         */
        const double deltaMError =
          std::sqrt(
            m1Left.error*m1Left.error +
            m2Left.error*m2Left.error
          );

        const int point =
          graphLeft->GetN();

        graphLeft->SetPoint(
          point,
          bar,
          deltaM
        );

        graphLeft->SetPointError(
          point,
          0.,
          deltaMError
        );
      }

      // ----------------------------------------------------
      // Right side
      // ----------------------------------------------------

      if(m1Right.valid && m2Right.valid)
      {
        const double deltaM =
          m2Right.value-m1Right.value;

        const double deltaMError =
          std::sqrt(
            m1Right.error*m1Right.error +
            m2Right.error*m2Right.error
          );

        const int point =
          graphRight->GetN();

        graphRight->SetPoint(
          point,
          bar,
          deltaM
        );

        graphRight->SetPointError(
          point,
          0.,
          deltaMError
        );
      }
    }

    graphsLeft.push_back(
      graphLeft
    );

    graphsRight.push_back(
      graphRight
    );
  }

  // ========================================================
  // Output names
  // ========================================================

  const std::string outputLeft =
    Form(
      "%s/deltaM_L_vs_barIndex_"
      "Vov%.2f_energyBin%02d.pdf",
      outputDirectory.c_str(),
      selectedVov,
      selectedEnergyBin
    );

  const std::string outputRight =
    Form(
      "%s/deltaM_R_vs_barIndex_"
      "Vov%.2f_energyBin%02d.pdf",
      outputDirectory.c_str(),
      selectedVov,
      selectedEnergyBin
    );

  // ========================================================
  // Draw
  // ========================================================

  DrawDeltaMGraphs(
    graphsLeft,
    thresholds,
    "L",
    selectedVov,
    selectedEnergyBin,
    outputLeft
  );

  DrawDeltaMGraphs(
    graphsRight,
    thresholds,
    "R",
    selectedVov,
    selectedEnergyBin,
    outputRight
  );

  // ========================================================
  // Cleanup
  // ========================================================

  for(TGraphErrors* graph : graphsLeft)
    delete graph;

  for(TGraphErrors* graph : graphsRight)
    delete graph;

  inputFile->Close();
  delete inputFile;

  std::cout
    << "\nPlots saved:\n"
    << "  " << outputLeft << "\n"
    << "  " << outputRight
    << std::endl;
}
