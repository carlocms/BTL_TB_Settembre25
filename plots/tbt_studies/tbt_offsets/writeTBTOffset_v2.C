#include <TFile.h>
#include <TF1.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>

#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>


struct GaussianResult
{
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  bool valid = false;
};


// ==========================================================
// Extract Gaussian parameters
// ==========================================================

GaussianResult GetGaussianResult(TF1* fit)
{
  GaussianResult result;

  if(fit == nullptr)
    return result;

  if(fit->GetNpar() < 3)
  {
    std::cerr
      << "[GetGaussianResult] Function "
      << fit->GetName()
      << " has fewer than 3 parameters"
      << std::endl;

    return result;
  }

  result.mean =
    fit->GetParameter(1);

  result.meanError =
    fit->GetParError(1);

  result.sigma =
    std::abs(
      fit->GetParameter(2)
    );

  result.sigmaError =
    std::abs(
      fit->GetParError(2)
    );

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.meanError >= 0. &&
    result.sigmaError >= 0.;

  return result;
}


// ==========================================================
// Retrieve the Gaussian fit for one channel
// ==========================================================

GaussianResult GetTBTGaussianResult(
    TFile* inputFile,
    const int barID,
    const std::string& side,
    const double Vov,
    const int ith2,
    const int energyBin)
{
  GaussianResult result;

  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    return result;
  }

  const std::string functionName =
    Form(
      "f_h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
      side.c_str(),
      barID,
      Vov,
      ith2,
      energyBin
    );

  /*
   * No cycle specified:
   * ROOT retrieves the latest/current cycle.
   */
  TF1* fit =
    dynamic_cast<TF1*>(
      inputFile->Get(
        functionName.c_str()
      )
    );

  if(fit == nullptr)
  {
    std::cerr
      << "[WARNING] Gaussian fit not found: "
      << functionName
      << std::endl;

    return result;
  }

  result =
    GetGaussianResult(fit);

  if(!result.valid)
  {
    std::cerr
      << "[WARNING] Invalid Gaussian parameters: "
      << functionName
      << std::endl;
  }

  return result;
}


// ==========================================================
// Style TGraphErrors
// ==========================================================

void StyleOffsetGraph(
    TGraphErrors* graph,
    const int color,
    const int markerStyle)
{
  if(graph == nullptr)
    return;

  graph->SetMarkerColor(color);
  graph->SetLineColor(color);

  graph->SetMarkerStyle(markerStyle);
  graph->SetMarkerSize(1.0);

  graph->SetLineWidth(2);
}


// ==========================================================
// Automatic common Y range for L and R
//
// The range includes:
//   - central values;
//   - vertical error bars;
//   - an additional fractional margin.
// ==========================================================

bool SetAutomaticOffsetYRange(
    TGraphErrors* axisGraph,
    const TGraphErrors* secondGraph,
    const double lowerMarginFraction = 0.12,
    const double upperMarginFraction = 0.25,
    const double minimumHalfWidth = 0.02)
{
  if(axisGraph == nullptr)
    return false;

  double globalMinimum =
    std::numeric_limits<double>::max();

  double globalMaximum =
    -std::numeric_limits<double>::max();

  int validPoints = 0;

  auto updateRange =
    [&](const TGraphErrors* graph)
    {
      if(graph == nullptr)
        return;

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
    };

  updateRange(axisGraph);
  updateRange(secondGraph);

  if(validPoints == 0)
    return false;

  double ySpan =
    globalMaximum-globalMinimum;

  /*
   * Prevent an excessively narrow range.
   */
  ySpan =
    std::max(
      ySpan,
      2.*minimumHalfWidth
    );

  const double yMinimum =
    globalMinimum-lowerMarginFraction*ySpan;

  const double yMaximum =
    globalMaximum+upperMarginFraction*ySpan;

  axisGraph->GetYaxis()->SetRangeUser(
    yMinimum,
    yMaximum
  );

  return true;
}


// ==========================================================
// Main function
// ==========================================================

void writeTBTOffsets()
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // ========================================================
  // Hardcoded configuration: edit only this block
  // ========================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
    "Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/"
    "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

  const std::string outputDirectory =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
    "Lab5015Analysis/plots/tbt_studies/tbt_offsets";

  const int selectedIth2 = 12;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

  const int firstBar = 0;
  const int lastBar = 15;

  // ========================================================
  // Open input ROOT file
  // ========================================================

  TFile* inputFile =
    TFile::Open(
      inputFileName.c_str(),
      "READ"
    );

  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;

    if(inputFile != nullptr)
      delete inputFile;

    return;
  }

  // ========================================================
  // Create output directory
  // ========================================================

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
        << "[ERROR] Cannot create output directory:\n"
        << outputDirectory
        << std::endl;

      inputFile->Close();
      delete inputFile;

      return;
    }
  }

  // ========================================================
  // Output text file
  // ========================================================

  const std::string outputFileName =
    Form(
      "%s/tbt_offsets_Vov%.2f_ith2_%02d_energyBin%02d.txt",
      outputDirectory.c_str(),
      selectedVov,
      selectedIth2,
      selectedEnergyBin
    );

  std::ofstream outputFile(
    outputFileName
  );

  if(!outputFile.is_open())
  {
    std::cerr
      << "[ERROR] Cannot create output text file:\n"
      << outputFileName
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }

  outputFile
    << "# TBT channel-centering offsets from Gaussian fits\n"
    << "# selected ith2 = "
    << selectedIth2
    << " DAC\n"
    << "# selected Vov = "
    << selectedVov
    << " V\n"
    << "# selected energy bin = "
    << selectedEnergyBin
    << "\n"
    << "# Units: mean, meanError, sigma, sigmaError are in ns\n"
    << "# barID side ith2 Vov energyBin "
       "mean meanError sigma sigmaError\n";

  outputFile
    << std::fixed
    << std::setprecision(9);

  // ========================================================
  // TGraphErrors for the control plot
  // ========================================================

  TGraphErrors* graphLeft =
    new TGraphErrors();

  TGraphErrors* graphRight =
    new TGraphErrors();

  graphLeft->SetName(
    Form(
      "g_tbtOffset_L_vs_barIndex_Vov%.2f_ith2_%02d_energyBin%02d",
      selectedVov,
      selectedIth2,
      selectedEnergyBin
    )
  );

  graphRight->SetName(
    Form(
      "g_tbtOffset_R_vs_barIndex_Vov%.2f_ith2_%02d_energyBin%02d",
      selectedVov,
      selectedIth2,
      selectedEnergyBin
    )
  );

  StyleOffsetGraph(
    graphLeft,
    kRed+1,
    20
  );

  StyleOffsetGraph(
    graphRight,
    kBlue+1,
    21
  );

  int writtenChannels = 0;
  int missingChannels = 0;

  // ========================================================
  // Loop over bars and sides
  // ========================================================

  for(int barID = firstBar;
      barID <= lastBar;
      ++barID)
  {
    for(const std::string side : {"L","R"})
    {
      const GaussianResult result =
        GetTBTGaussianResult(
          inputFile,
          barID,
          side,
          selectedVov,
          selectedIth2,
          selectedEnergyBin
        );

      if(!result.valid)
      {
        ++missingChannels;

        std::cerr
          << "[WARNING] Missing/invalid result for bar "
          << barID
          << ", side "
          << side
          << std::endl;

        continue;
      }

      // ----------------------------------------------------
      // Write text file
      // ----------------------------------------------------

      outputFile
        << std::setw(2)
        << barID
        << " "
        << side
        << " "
        << selectedIth2
        << " "
        << selectedVov
        << " "
        << selectedEnergyBin
        << " "
        << result.mean
        << " "
        << result.meanError
        << " "
        << result.sigma
        << " "
        << result.sigmaError
        << "\n";

      // ----------------------------------------------------
      // Fill control TGraphErrors
      //
      // y-value: Gaussian mean
      // y-error: uncertainty on the Gaussian mean
      // ----------------------------------------------------

      if(side == "L")
      {
        const int point =
          graphLeft->GetN();

        graphLeft->SetPoint(
          point,
          barID,
          result.mean
        );

        graphLeft->SetPointError(
          point,
          0.,
          result.meanError
        );
      }
      else
      {
        const int point =
          graphRight->GetN();

        graphRight->SetPoint(
          point,
          barID,
          result.mean
        );

        graphRight->SetPointError(
          point,
          0.,
          result.meanError
        );
      }

      ++writtenChannels;

      std::cout
        << "Bar "
        << std::setw(2)
        << barID
        << " side "
        << side
        << ": mean = "
        << result.mean
        << " +/- "
        << result.meanError
        << " ns, sigma = "
        << result.sigma
        << " +/- "
        << result.sigmaError
        << " ns"
        << std::endl;
    }
  }

  outputFile.close();

  // ========================================================
  // Control plot: TBT offset vs DUT bar index
  // ========================================================

  const std::string outputPlotName =
    Form(
      "%s/tbt_offsets_vs_barIndex_Vov%.2f_ith2_%02d_energyBin%02d.pdf",
      outputDirectory.c_str(),
      selectedVov,
      selectedIth2,
      selectedEnergyBin
    );

  if(graphLeft->GetN() > 0 ||
     graphRight->GetN() > 0)
  {
    TCanvas* canvas =
      new TCanvas(
        Form(
          "c_tbtOffsets_vs_barIndex_Vov%.2f_ith2_%02d_energyBin%02d",
          selectedVov,
          selectedIth2,
          selectedEnergyBin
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

    if(graphLeft->GetN() > 0)
    {
      graphLeft->SetTitle(
        ";DUT bar index;"
        "TBT channel-centering offset [ns]"
      );

      graphLeft->Draw("APL");

      graphLeft->GetXaxis()->SetLimits(
        firstBar-0.5,
        lastBar+0.5
      );

      graphLeft->GetXaxis()->SetNdivisions(
        lastBar-firstBar+1
      );

      graphLeft->GetXaxis()->CenterTitle();
      graphLeft->GetYaxis()->CenterTitle();

      graphLeft->GetXaxis()->SetTitleOffset(1.10);
      graphLeft->GetYaxis()->SetTitleOffset(1.40);

      SetAutomaticOffsetYRange(
        graphLeft,
        graphRight,
        0.12,
        0.30,
        0.02
      );

      firstGraphDrawn = true;
    }

    if(graphRight->GetN() > 0)
    {
      if(firstGraphDrawn)
      {
        graphRight->Draw("PL SAME");
      }
      else
      {
        graphRight->SetTitle(
          ";DUT bar index;"
          "TBT channel-centering offset [ns]"
        );

        graphRight->Draw("APL");

        graphRight->GetXaxis()->SetLimits(
          firstBar-0.5,
          lastBar+0.5
        );

        graphRight->GetXaxis()->SetNdivisions(
          lastBar-firstBar+1
        );

        graphRight->GetXaxis()->CenterTitle();
        graphRight->GetYaxis()->CenterTitle();

        graphRight->GetXaxis()->SetTitleOffset(1.10);
        graphRight->GetYaxis()->SetTitleOffset(1.40);

        SetAutomaticOffsetYRange(
          graphRight,
          graphLeft,
          0.12,
          0.30,
          0.02
        );
      }
    }

    // ======================================================
    // Legend
    // ======================================================

    TLegend* legend =
      new TLegend(
        0.17,
        0.72,
        0.40,
        0.86
      );

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.038);

    if(graphLeft->GetN() > 0)
    {
      legend->AddEntry(
        graphLeft,
        "Channels side L",
        "pl"
      );
    }

    if(graphRight->GetN() > 0)
    {
      legend->AddEntry(
        graphRight,
        "Channels side R",
        "pl"
      );
    }

    legend->Draw();

    // ======================================================
    // Header labels
    // ======================================================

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
      0.58,
      0.84,
      Form(
        "i_{th2} = %d DAC",
        selectedIth2
      )
    );

    latex.DrawLatex(
      0.58,
      0.79,
      Form(
        "V_{ov} = %.2f V",
        selectedVov
      )
    );

    canvas->Modified();
    canvas->Update();

    canvas->SaveAs(
      outputPlotName.c_str()
    );

    delete legend;
    delete canvas;
  }
  else
  {
    std::cerr
      << "[WARNING] No valid points available for the control plot"
      << std::endl;
  }

  // ========================================================
  // Cleanup
  // ========================================================

  delete graphLeft;
  delete graphRight;

  inputFile->Close();
  delete inputFile;

  // ========================================================
  // Final summary
  // ========================================================

  std::cout
    << "\n==============================================\n"
    << "TBT offset file written:\n"
    << outputFileName
    << "\n\nControl plot written:\n"
    << outputPlotName
    << "\n\nValid channels  : "
    << writtenChannels
    << " / 32"
    << "\nMissing channels: "
    << missingChannels
    << "\n==============================================\n"
    << std::endl;
}
