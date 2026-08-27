#include <TFile.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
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
#include <map>
#include <string>
#include <vector>


// ==========================================================
// Information associated with one selected energy bin
// ==========================================================

struct SelectedEnergyBin
{
  int bin = -1;

  double lowEdge = 0.;
  double highEdge = 0.;
  double center = 0.;
};


// ==========================================================
// Style one graph corresponding to one energy bin
// ==========================================================

void StyleRisingEdgeGraph(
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
// Retrieve one DeltaT2-vs-energy TProfile
// ==========================================================

TProfile* GetDeltaT2Profile(
    TFile* inputFile,
    const int selectedBar,
    const std::string& side,
    const double selectedVov,
    const int ith2,
    const int selectedEnergyBin)
{
  if(inputFile == nullptr ||
     inputFile->IsZombie())
  {
    return nullptr;
  }

  const std::string profileName =
    Form(
      "p1_DeltaTime2_vs_energy_%s_"
      "bar%02d_Vov%.2f_th%02d_energyBin%02d",
      side.c_str(),
      selectedBar,
      selectedVov,
      ith2,
      selectedEnergyBin
    );

  TProfile* profile =
    dynamic_cast<TProfile*>(
      inputFile->Get(
        profileName.c_str()
      )
    );

  if(profile == nullptr)
  {
    std::cerr
      << "[WARNING] Profile not found: "
      << profileName
      << std::endl;
  }

  return profile;
}


// ==========================================================
// Check whether one profile bin is valid
// ==========================================================

bool IsValidProfileBin(
    const TProfile* profile,
    const int bin,
    const bool applyPointErrorSelection,
    const double maximumAbsoluteError,
    const double maximumRelativeError,
    const double minimumBinEntries)
{
  if(profile == nullptr)
    return false;

  if(bin < 1 ||
     bin > profile->GetNbinsX())
  {
    return false;
  }

  const double entries =
    profile->GetBinEntries(bin);

  const double value =
    profile->GetBinContent(bin);

  const double error =
    profile->GetBinError(bin);

  if(entries < minimumBinEntries)
    return false;

  if(!std::isfinite(value) ||
     !std::isfinite(error))
  {
    return false;
  }

  if(error < 0.)
    return false;

  if(!applyPointErrorSelection)
    return true;

  // --------------------------------------------------------
  // Absolute-error requirement
  //
  // A negative maximumAbsoluteError disables this cut.
  // --------------------------------------------------------

  if(maximumAbsoluteError >= 0. &&
     error > maximumAbsoluteError)
  {
    return false;
  }

  // --------------------------------------------------------
  // Relative-error requirement
  //
  // A negative maximumRelativeError disables this cut.
  // --------------------------------------------------------

  if(maximumRelativeError >= 0.)
  {
    if(std::abs(value) <= 0.)
      return false;

    const double relativeError =
      error/std::abs(value);

    if(relativeError >
       maximumRelativeError)
    {
      return false;
    }
  }

  return true;
}


// ==========================================================
// Find the first N energy bins valid for all ith2 values
// ==========================================================

std::vector<SelectedEnergyBin>
FindCommonValidEnergyBins(
    const std::map<int,TProfile*>& profiles,
    const std::vector<int>& thresholds,
    const int numberOfEnergyBins,
    const bool applyPointErrorSelection,
    const double maximumAbsoluteError,
    const double maximumRelativeError,
    const double minimumBinEntries)
{
  std::vector<SelectedEnergyBin> selectedBins;

  if(profiles.empty() ||
     thresholds.empty() ||
     numberOfEnergyBins <= 0)
  {
    return selectedBins;
  }

  TProfile* referenceProfile = nullptr;

  for(const int ith2 : thresholds)
  {
    const auto profileIterator =
      profiles.find(ith2);

    if(profileIterator != profiles.end() &&
       profileIterator->second != nullptr)
    {
      referenceProfile =
        profileIterator->second;

      break;
    }
  }

  if(referenceProfile == nullptr)
    return selectedBins;

  const int numberOfProfileBins =
    referenceProfile->GetNbinsX();

  for(int bin = 1;
      bin <= numberOfProfileBins;
      ++bin)
  {
    bool validForAllThresholds = true;

    for(const int ith2 : thresholds)
    {
      const auto profileIterator =
        profiles.find(ith2);

      if(profileIterator == profiles.end() ||
         profileIterator->second == nullptr)
      {
        validForAllThresholds = false;
        break;
      }

      const bool valid =
        IsValidProfileBin(
          profileIterator->second,
          bin,
          applyPointErrorSelection,
          maximumAbsoluteError,
          maximumRelativeError,
          minimumBinEntries
        );

      if(!valid)
      {
        validForAllThresholds = false;
        break;
      }
    }

    if(!validForAllThresholds)
      continue;

    SelectedEnergyBin selectedBin;

    selectedBin.bin =
      bin;

    selectedBin.lowEdge =
      referenceProfile
        ->GetXaxis()
        ->GetBinLowEdge(bin);

    selectedBin.highEdge =
      referenceProfile
        ->GetXaxis()
        ->GetBinUpEdge(bin);

    selectedBin.center =
      referenceProfile
        ->GetXaxis()
        ->GetBinCenter(bin);

    selectedBins.push_back(
      selectedBin
    );

    if(static_cast<int>(
         selectedBins.size()) >=
       numberOfEnergyBins)
    {
      break;
    }
  }

  return selectedBins;
}


// ==========================================================
// Automatic common X range
//
// The plotted time variable is on the X axis.
// The range includes horizontal error bars.
// ==========================================================

bool SetAutomaticTimeRange(
    TGraphErrors* axisGraph,
    const std::vector<TGraphErrors*>& graphs,
    const double lowerMarginFraction = 0.10,
    const double upperMarginFraction = 0.20,
    const double minimumHalfWidth = 50.)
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

      const double errorX =
        std::abs(
          graph->GetErrorX(point)
        );

      if(!std::isfinite(x) ||
         !std::isfinite(errorX))
      {
        continue;
      }

      globalMinimum =
        std::min(
          globalMinimum,
          x-errorX
        );

      globalMaximum =
        std::max(
          globalMaximum,
          x+errorX
        );

      ++validPoints;
    }
  }

  if(validPoints == 0)
    return false;

  double span =
    globalMaximum-globalMinimum;

  span =
    std::max(
      span,
      2.*minimumHalfWidth
    );

  const double xMinimum =
    globalMinimum-lowerMarginFraction*span;

  const double xMaximum =
    globalMaximum+upperMarginFraction*span;

  axisGraph->GetXaxis()->SetLimits(
    xMinimum,
    xMaximum
  );

  return true;
}


// ==========================================================
// Build and draw the graphs for one side
// ==========================================================

void DrawRisingEdgeProfiles(
    TFile* inputFile,
    const std::vector<int>& thresholds,
    const int selectedBar,
    const std::string& side,
    const double selectedVov,
    const int selectedEnergyBin,
    const int numberOfEnergyBins,
    const bool applyPointErrorSelection,
    const double maximumAbsoluteError,
    const double maximumRelativeError,
    const double minimumBinEntries,
    const std::string& outputDirectory)
{
  // ========================================================
  // Load all TProfiles for this detector side
  // ========================================================

  std::map<int,TProfile*> profiles;

  for(const int ith2 : thresholds)
  {
    profiles[ith2] =
      GetDeltaT2Profile(
        inputFile,
        selectedBar,
        side,
        selectedVov,
        ith2,
        selectedEnergyBin
      );
  }

  // ========================================================
  // Select first N common valid energy bins
  // ========================================================

  const std::vector<SelectedEnergyBin> selectedBins =
    FindCommonValidEnergyBins(
      profiles,
      thresholds,
      numberOfEnergyBins,
      applyPointErrorSelection,
      maximumAbsoluteError,
      maximumRelativeError,
      minimumBinEntries
    );

  if(selectedBins.empty())
  {
    std::cerr
      << "[WARNING] No common valid energy bins found "
      << "for side "
      << side
      << std::endl;

    return;
  }

  std::cout
    << "\n==================================================\n"
    << "Selected energy bins for side "
    << side
    << "\n=================================================="
    << std::endl;

  for(const SelectedEnergyBin& selectedBin :
      selectedBins)
  {
    std::cout
      << "ROOT bin "
      << selectedBin.bin
      << ": ["
      << selectedBin.lowEdge
      << ", "
      << selectedBin.highEdge
      << ") ADC"
      << std::endl;
  }

  // ========================================================
  // One graph for each selected energy bin
  // ========================================================

  std::vector<TGraphErrors*> graphs;

  graphs.reserve(
    selectedBins.size()
  );

  for(std::size_t energyIndex = 0;
      energyIndex < selectedBins.size();
      ++energyIndex)
  {
    const SelectedEnergyBin& selectedBin =
      selectedBins.at(energyIndex);

    TGraphErrors* graph =
      new TGraphErrors();

    graph->SetName(
      Form(
        "g_risingEdge_side%s_bar%02d_"
        "energy%.0f_%.0f",
        side.c_str(),
        selectedBar,
        selectedBin.lowEdge,
        selectedBin.highEdge
      )
    );

    StyleRisingEdgeGraph(
      graph,
      energyIndex
    );

    // ------------------------------------------------------
    // Fill one point for every ith2 value
    // ------------------------------------------------------

    for(const int ith2 : thresholds)
    {
      TProfile* profile =
        profiles.at(ith2);

      if(profile == nullptr)
        continue;

      const double meanDeltaT2 =
        profile->GetBinContent(
          selectedBin.bin
        );

      const double meanDeltaT2Error =
        profile->GetBinError(
          selectedBin.bin
        );

      const int point =
        graph->GetN();

      graph->SetPoint(
        point,
        meanDeltaT2,
        static_cast<double>(ith2)
      );

      graph->SetPointError(
        point,
        meanDeltaT2Error,
        0.
      );
    }

    /*
     * The bin was selected only if all ith2 values were valid.
     * This additional check protects against unexpected issues.
     */
    if(graph->GetN() !=
       static_cast<int>(thresholds.size()))
    {
      std::cerr
        << "[WARNING] Energy bin ["
        << selectedBin.lowEdge
        << ", "
        << selectedBin.highEdge
        << ") ADC has only "
        << graph->GetN()
        << " points instead of "
        << thresholds.size()
        << std::endl;
    }

    graphs.push_back(
      graph
    );
  }

  // ========================================================
  // Draw
  // ========================================================

  TCanvas* canvas =
    new TCanvas(
      Form(
        "c_risingEdgeFromProfiles_bar%02d_side%s",
        selectedBar,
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
  canvas->SetTopMargin(0.08);

  bool firstGraphDrawn = false;
  TGraphErrors* axisGraph = nullptr;

  for(TGraphErrors* graph : graphs)
  {
    if(graph == nullptr ||
       graph->GetN() == 0)
    {
      continue;
    }

    if(!firstGraphDrawn)
    {
      graph->SetTitle(
        ";#LT#Delta t_{2}#GT [ps];i_{th2} [DAC]"
      );

      graph->Draw("APL");

      graph->GetXaxis()->CenterTitle();
      graph->GetYaxis()->CenterTitle();

      graph->GetXaxis()->SetTitleOffset(1.10);
      graph->GetYaxis()->SetTitleOffset(1.30);

      graph->GetYaxis()->SetRangeUser(
        5.,
        34.
      );

      graph->GetYaxis()->SetNdivisions(
        510
      );

      axisGraph =
        graph;

      SetAutomaticTimeRange(
        axisGraph,
        graphs,
        0.10,
        0.25,
        50.
      );

      firstGraphDrawn = true;
    }
    else
    {
      graph->Draw("PL SAME");
    }
  }

  if(!firstGraphDrawn)
  {
    std::cerr
      << "[WARNING] No graph available for side "
      << side
      << std::endl;

    delete canvas;

    for(TGraphErrors* graph : graphs)
      delete graph;

    return;
  }

  // ========================================================
  // Legend
  // ========================================================

  TLegend* legend =
    new TLegend(
      0.15,
      0.59,
      0.55,
      0.86
    );

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.028);
  legend->SetNColumns(2);

  for(std::size_t energyIndex = 0;
      energyIndex < graphs.size();
      ++energyIndex)
  {
    if(graphs.at(energyIndex) == nullptr)
      continue;

    const SelectedEnergyBin& selectedBin =
      selectedBins.at(energyIndex);

    legend->AddEntry(
      graphs.at(energyIndex),
      Form(
        "%.0f #leq E < %.0f ADC",
        selectedBin.lowEdge,
        selectedBin.highEdge
      ),
      "pl"
    );
  }

  legend->Draw();

  // ========================================================
  // Header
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

  latex.SetTextSize(0.033);
  latex.DrawLatex(
    0.62,
    0.84,
    Form(
      "DUT bar %d, side %s",
      selectedBar,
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

  // ========================================================
  // Save
  // ========================================================

  const std::string outputFileName =
    Form(
      "%s/risingEdgeFromProfiles_"
      "bar%02d_side%s_Vov%.2f_energyBin%02d.pdf",
      outputDirectory.c_str(),
      selectedBar,
      side.c_str(),
      selectedVov,
      selectedEnergyBin
    );

  canvas->SaveAs(
    outputFileName.c_str()
  );

  std::cout
    << "[INFO] Plot saved: "
    << outputFileName
    << std::endl;

  // ========================================================
  // Cleanup
  // ========================================================

  delete legend;
  delete canvas;

  for(TGraphErrors* graph : graphs)
    delete graph;
}


// ==========================================================
// Main function
// ==========================================================

void plotRisingEdgeFromProfiles()
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  TGaxis::SetMaxDigits(6);

  // ========================================================
  // Hardcoded configuration
  // ========================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
    "Lab5015Analysis/plots/PKU_AA_83/"
    "refCharacterization/test/"
    "moduleCharacterization_step2_"
    "PKU_AA_config83_Vov3.00_T18C.root";

  const std::string outputDirectory =
    ".";

  const int selectedBar = 7;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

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

  /*
   * Number of consecutive valid energy bins to plot,
   * starting from the first bin valid for every ith2 value.
   */
  const int numberOfEnergyBins = 10;

  // ========================================================
  // Point-quality selection
  // ========================================================

  /*
   * false:
   *   accept all bins satisfying the entry requirement.
   *
   * true:
   *   additionally apply the absolute and/or relative
   *   uncertainty selections below.
   */
  const bool applyPointErrorSelection = false;

  /*
   * Maximum allowed absolute error on <Delta t2>, in ps.
   *
   * Use a negative value to disable this requirement.
   */
  const double maximumAbsoluteError = 20.;

  /*
   * Maximum allowed relative uncertainty:
   *
   *   sigma_<Delta t2> / |<Delta t2>|
   *
   * Example:
   *   0.05 means 5%.
   *
   * Use a negative value to disable this requirement.
   */
  const double maximumRelativeError = -1.;

  /*
   * Minimum number of profile entries required in the
   * selected energy bin for every ith2 value.
   */
  const double minimumBinEntries = 20.;

  // ========================================================
  // Open ROOT file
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
      << "[ERROR] Cannot open ROOT file:\n"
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
        << "[ERROR] Cannot create output directory: "
        << outputDirectory
        << std::endl;

      inputFile->Close();
      delete inputFile;

      return;
    }
  }

  // ========================================================
  // Side L
  // ========================================================

  DrawRisingEdgeProfiles(
    inputFile,
    thresholds,
    selectedBar,
    "L",
    selectedVov,
    selectedEnergyBin,
    numberOfEnergyBins,
    applyPointErrorSelection,
    maximumAbsoluteError,
    maximumRelativeError,
    minimumBinEntries,
    outputDirectory
  );

  // ========================================================
  // Side R
  // ========================================================

  DrawRisingEdgeProfiles(
    inputFile,
    thresholds,
    selectedBar,
    "R",
    selectedVov,
    selectedEnergyBin,
    numberOfEnergyBins,
    applyPointErrorSelection,
    maximumAbsoluteError,
    maximumRelativeError,
    minimumBinEntries,
    outputDirectory
  );

  inputFile->Close();
  delete inputFile;

  std::cout
    << "\nRising-edge plots completed."
    << std::endl;
}
