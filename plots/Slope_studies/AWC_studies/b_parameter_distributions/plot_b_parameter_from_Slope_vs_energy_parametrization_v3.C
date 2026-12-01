// ============================================================================
// plot_b_parameter_from_Slope_vs_energy_parametrization.C
//
// Channel-to-channel distributions of b and 1/b, where
//
//      S(E) = a + b E
//
// This version is designed to work directly with the Step-2 ROOT file.
//
// IMPORTANT:
// The current Step-2 ROOT file does not contain objects named
//   f_slopeLookup_barXX_...
// because those LUT parameters are loaded from the external calibration file.
// Step 2 DOES contain the profiles
//
//   p1_slopeL_energyL_barXX_VovY.YY_thZZ_energyBinNN
//   p1_slopeR_energyR_barXX_VovY.YY_thZZ_energyBinNN
//
// Therefore this macro:
//   1) first looks for stored f_slopeLookup_* TF1 objects;
//   2) if they are absent, it extracts b by fitting the Step-2 slope-vs-energy
//      TProfiles with a linear function.
//
// For every selected channel:
//   b    = parameter 1 of S(E) = p0 + p1 E
//   1/b  = reciprocal of b
//
// Output:
//   - b distributions: ALL, L, R
//   - 1/b distributions: ALL, L, R
//   - TSV with the per-channel values and fit QA
//
// Usage:
//
//   root -l
//   .L plot_b_parameter_from_Slope_vs_energy_parametrization.C+
//
//   plotBParameterDistributions(
//     "/path/to/moduleCharacterization_step2_....root"
//   );
//
// ============================================================================

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1F.h>
#include <TKey.h>
#include <TLatex.h>
#include <TPad.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <regex>
#include <set>
#include <string>
#include <utility>
#include <vector>


// ============================================================================
// One channel
// ============================================================================

struct BChannelPoint
{
  int bar = -1;
  std::string side;

  double Vov = 0.;
  int ith2 = -1;
  int energyBin = -1;

  double p0 = 0.;
  double p0Err = 0.;

  double b = 0.;
  double bErr = 0.;

  double invB = 0.;
  double invBErr = 0.;

  double fitEmin = 0.;
  double fitEmax = 0.;

  double chi2 = 0.;
  int ndf = 0.;
  double chi2ndf = 0.;

  std::string source;
  std::string objectName;
};


// ============================================================================
// Population statistics
// ============================================================================

struct PopulationStats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
  double relRMS = 0.;
};


PopulationStats ComputeStats(
    const std::vector<double>& values)
{
  PopulationStats stats;

  std::vector<double> validValues;

  for(const double value : values)
  {
    if(std::isfinite(value))
      validValues.push_back(value);
  }

  stats.n =
    static_cast<int>(
      validValues.size()
    );

  if(stats.n == 0)
    return stats;

  stats.mean =
    std::accumulate(
      validValues.begin(),
      validValues.end(),
      0.
    ) /
    static_cast<double>(
      stats.n
    );

  double variance = 0.;

  for(const double value : validValues)
  {
    variance +=
      (value-stats.mean) *
      (value-stats.mean);
  }

  variance /=
    static_cast<double>(
      stats.n
    );

  stats.rms =
    std::sqrt(
      std::max(
        0.,
        variance
      )
    );

  if(std::abs(stats.mean) > 1.e-15)
  {
    stats.relRMS =
      100. *
      stats.rms /
      std::abs(stats.mean);
  }

  return stats;
}


// ============================================================================
// Parse stored LUT-fit name:
//
//   f_slopeLookup_bar08_L_Vov3.00_th32_energyBin01
//
// ============================================================================

bool ParseStoredSlopeFitName(
    const std::string& name,
    BChannelPoint& point)
{
  static const std::regex re(
    R"(^f_slopeLookup_bar([0-9]+)_([LR])_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)"
  );

  std::smatch match;

  if(!std::regex_match(
       name,
       match,
       re))
  {
    return false;
  }

  point.bar =
    std::stoi(
      match[1].str()
    );

  point.side =
    match[2].str();

  point.Vov =
    std::stod(
      match[3].str()
    );

  point.ith2 =
    std::stoi(
      match[4].str()
    );

  point.energyBin =
    std::stoi(
      match[5].str()
    );

  point.objectName =
    name;

  return true;
}


// ============================================================================
// Parse Step-2 profile names:
//
//   p1_slopeL_energyL_bar08_Vov3.00_th32_energyBin01
//   p1_slopeR_energyR_bar08_Vov3.00_th32_energyBin01
//
// ============================================================================

bool ParseSlopeProfileName(
    const std::string& name,
    BChannelPoint& point)
{
  static const std::regex re(
    R"(^p1_slope([LR])_energy([LR])_bar([0-9]+)_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)"
  );

  std::smatch match;

  if(!std::regex_match(
       name,
       match,
       re))
  {
    return false;
  }

  // Require the same side in "slopeL_energyL" / "slopeR_energyR".
  if(match[1].str() != match[2].str())
    return false;

  point.side =
    match[1].str();

  point.bar =
    std::stoi(
      match[3].str()
    );

  point.Vov =
    std::stod(
      match[4].str()
    );

  point.ith2 =
    std::stoi(
      match[5].str()
    );

  point.energyBin =
    std::stoi(
      match[6].str()
    );

  point.objectName =
    name;

  return true;
}


// ============================================================================
// Selection
// ============================================================================

bool PassRequestedSelection(
    const BChannelPoint& point,
    const int firstBar,
    const int lastBar,
    const double selectedVov,
    const int selectedIth2,
    const int selectedEnergyBin)
{
  if(point.bar < firstBar ||
     point.bar > lastBar)
  {
    return false;
  }

  if(std::abs(
       point.Vov-selectedVov
     ) > 1.e-6)
  {
    return false;
  }

  if(point.ith2 != selectedIth2)
    return false;

  if(point.energyBin != selectedEnergyBin)
    return false;

  return true;
}


// ============================================================================
// Determine a sensible linear-fit interval from populated profile bins.
//
// The default is deliberately simple:
//   - consider bins with at least minEntriesPerBin entries;
//   - take the first and last such bin.
//
// This reproduces the actual populated S(E) region without hard-coding a
// detector-dependent energy interval.
//
// ============================================================================

bool GetProfileFitRange(
    const TProfile* profile,
    const double minEntriesPerBin,
    double& fitEmin,
    double& fitEmax,
    int& nGoodBins)
{
  if(!profile)
    return false;

  int firstGoodBin = -1;
  int lastGoodBin = -1;

  nGoodBins = 0;

  for(int bin = 1;
      bin <= profile->GetNbinsX();
      ++bin)
  {
    const double entries =
      profile->GetBinEntries(
        bin
      );

    const double y =
      profile->GetBinContent(
        bin
      );

    if(entries < minEntriesPerBin)
      continue;

    if(!std::isfinite(y))
      continue;

    if(firstGoodBin < 0)
      firstGoodBin = bin;

    lastGoodBin = bin;
    ++nGoodBins;
  }

  if(firstGoodBin < 0 ||
     lastGoodBin < 0 ||
     nGoodBins < 4)
  {
    return false;
  }

  // Use bin centers to avoid fitting outside the populated interval.
  fitEmin =
    profile->GetXaxis()
      ->GetBinCenter(
        firstGoodBin
      );

  fitEmax =
    profile->GetXaxis()
      ->GetBinCenter(
        lastGoodBin
      );

  return
    std::isfinite(fitEmin) &&
    std::isfinite(fitEmax) &&
    fitEmax > fitEmin;
}


// ============================================================================
// Try reading pre-existing f_slopeLookup_* objects.
//
// This is useful if the macro is run on the dedicated slope-LUT calibration
// ROOT file rather than on Step 2.
//
// ============================================================================

std::vector<BChannelPoint> ReadStoredSlopeFits(
    TFile* inputFile,
    const int firstBar,
    const int lastBar,
    const double selectedVov,
    const int selectedIth2,
    const int selectedEnergyBin)
{
  std::vector<BChannelPoint> points;

  if(!inputFile)
    return points;

  std::set<std::string> seenNames;

  TIter next(
    inputFile->GetListOfKeys()
  );

  TObject* object = nullptr;

  while((object = next()))
  {
    const std::string name =
      object->GetName();

    if(!seenNames.insert(name).second)
      continue;

    BChannelPoint point;

    if(!ParseStoredSlopeFitName(
         name,
         point))
    {
      continue;
    }

    if(!PassRequestedSelection(
         point,
         firstBar,
         lastBar,
         selectedVov,
         selectedIth2,
         selectedEnergyBin))
    {
      continue;
    }

    TF1* fit =
      dynamic_cast<TF1*>(
        inputFile->Get(
          name.c_str()
        )
      );

    if(!fit ||
       fit->GetNpar() < 2)
    {
      continue;
    }

    const double p0 =
      fit->GetParameter(0);

    const double p0Err =
      std::abs(
        fit->GetParError(0)
      );

    const double b =
      fit->GetParameter(1);

    const double bErr =
      std::abs(
        fit->GetParError(1)
      );

    if(!std::isfinite(p0) ||
       !std::isfinite(p0Err) ||
       !std::isfinite(b) ||
       !std::isfinite(bErr) ||
       std::abs(b) < 1.e-12)
    {
      continue;
    }

    point.p0 = p0;
    point.p0Err = p0Err;

    point.b = b;
    point.bErr = bErr;

    point.invB =
      1./b;

    point.invBErr =
      bErr/(b*b);

    point.fitEmin =
      fit->GetXmin();

    point.fitEmax =
      fit->GetXmax();

    point.chi2 =
      fit->GetChisquare();

    point.ndf =
      fit->GetNDF();

    point.chi2ndf =
      point.ndf > 0 ?
      point.chi2 /
      static_cast<double>(
        point.ndf
      ) :
      0.;

    point.source =
      "stored_f_slopeLookup";

    points.push_back(
      point
    );
  }

  std::sort(
    points.begin(),
    points.end(),
    [](const BChannelPoint& a,
       const BChannelPoint& b)
    {
      if(a.bar != b.bar)
        return a.bar < b.bar;

      return a.side < b.side;
    }
  );

  return points;
}


// ============================================================================
// Extract b directly from Step-2 slope-vs-energy TProfiles.
//
// ============================================================================

std::vector<BChannelPoint> FitSlopeProfiles(
    TFile* inputFile,
    const int firstBar,
    const int lastBar,
    const double selectedVov,
    const int selectedIth2,
    const int selectedEnergyBin,
    const double minEntriesPerBin)
{
  std::vector<BChannelPoint> points;

  if(!inputFile)
    return points;

  std::set<std::string> seenNames;

  TIter next(
    inputFile->GetListOfKeys()
  );

  TObject* object = nullptr;

  while((object = next()))
  {
    const std::string name =
      object->GetName();

    if(!seenNames.insert(name).second)
      continue;

    BChannelPoint point;

    if(!ParseSlopeProfileName(
         name,
         point))
    {
      continue;
    }

    if(!PassRequestedSelection(
         point,
         firstBar,
         lastBar,
         selectedVov,
         selectedIth2,
         selectedEnergyBin))
    {
      continue;
    }

    TProfile* profile =
      dynamic_cast<TProfile*>(
        inputFile->Get(
          name.c_str()
        )
      );

    if(!profile)
      continue;

    double fitEmin = 0.;
    double fitEmax = 0.;
    int nGoodBins = 0;

    const bool validRange =
      GetProfileFitRange(
        profile,
        minEntriesPerBin,
        fitEmin,
        fitEmax,
        nGoodBins
      );

    if(!validRange)
    {
      std::cerr
        << "[SKIP] Cannot determine a valid fit range for "
        << name
        << std::endl;

      continue;
    }

    TF1 fit(
      Form(
        "f_tmp_b_bar%02d_%s",
        point.bar,
        point.side.c_str()
      ),
      "pol1",
      fitEmin,
      fitEmax
    );

    TFitResultPtr fitResult =
      profile->Fit(
        &fit,
        "QRS0"
      );

    const int fitStatus =
      static_cast<int>(
        fitResult
      );

    if(fitStatus != 0)
    {
      std::cerr
        << "[SKIP] Linear fit failed for "
        << name
        << "  status = "
        << fitStatus
        << std::endl;

      continue;
    }

    const double p0 =
      fit.GetParameter(0);

    const double p0Err =
      std::abs(
        fit.GetParError(0)
      );

    const double b =
      fit.GetParameter(1);

    const double bErr =
      std::abs(
        fit.GetParError(1)
      );

    if(!std::isfinite(p0) ||
       !std::isfinite(p0Err) ||
       !std::isfinite(b) ||
       !std::isfinite(bErr) ||
       std::abs(b) < 1.e-12)
    {
      std::cerr
        << "[SKIP] Invalid fitted b for "
        << name
        << std::endl;

      continue;
    }

    point.p0 = p0;
    point.p0Err = p0Err;

    point.b = b;
    point.bErr = bErr;

    point.invB =
      1./b;

    point.invBErr =
      bErr/(b*b);

    point.fitEmin =
      fitEmin;

    point.fitEmax =
      fitEmax;

    point.chi2 =
      fit.GetChisquare();

    point.ndf =
      fit.GetNDF();

    point.chi2ndf =
      point.ndf > 0 ?
      point.chi2 /
      static_cast<double>(
        point.ndf
      ) :
      0.;

    point.source =
      "Step2_profile_pol1_refit";

    points.push_back(
      point
    );

    std::cout
      << "[FIT] bar "
      << std::setw(2)
      << std::setfill('0')
      << point.bar
      << std::setfill(' ')
      << " "
      << point.side
      << " : b = "
      << point.b
      << " +/- "
      << point.bErr
      << "   fit range = ["
      << point.fitEmin
      << ", "
      << point.fitEmax
      << "] ADC"
      << "   chi2/ndf = "
      << point.chi2ndf
      << std::endl;
  }

  std::sort(
    points.begin(),
    points.end(),
    [](const BChannelPoint& a,
       const BChannelPoint& b)
    {
      if(a.bar != b.bar)
        return a.bar < b.bar;

      return a.side < b.side;
    }
  );

  return points;
}


// ============================================================================
// Population selection
// ============================================================================

std::vector<BChannelPoint> SelectPoints(
    const std::vector<BChannelPoint>& points,
    const std::string& side)
{
  std::vector<BChannelPoint> selected;

  for(const auto& point : points)
  {
    if(side == "ALL" ||
       point.side == side)
    {
      selected.push_back(
        point
      );
    }
  }

  return selected;
}


// ============================================================================
// Extract b / 1b values
// ============================================================================

std::vector<double> GetValues(
    const std::vector<BChannelPoint>& points,
    const bool useInverse)
{
  std::vector<double> values;

  for(const auto& point : points)
  {
    values.push_back(
      useInverse ?
      point.invB :
      point.b
    );
  }

  return values;
}


// ============================================================================
// Automatic histogram range
// ============================================================================

std::pair<double,double> GetHistogramRange(
    const std::vector<double>& values)
{
  if(values.empty())
    return {0.,1.};

  const auto minmax =
    std::minmax_element(
      values.begin(),
      values.end()
    );

  double xmin =
    *minmax.first;

  double xmax =
    *minmax.second;

  if(!(xmax > xmin))
  {
    const double scale =
      std::max(
        1.e-6,
        0.10*std::abs(xmin)
      );

    xmin -= scale;
    xmax += scale;

    return {
      xmin,
      xmax
    };
  }

  const double width =
    xmax-xmin;

  xmin -=
    0.20*width;

  xmax +=
    0.20*width;

  return {
    xmin,
    xmax
  };
}


// ============================================================================
// Histogram builder
// ============================================================================

TH1F* BuildDistribution(
    const std::vector<BChannelPoint>& points,
    const std::string& name,
    const std::string& xTitle,
    const bool useInverse,
    const int nBins)
{
  const std::vector<double> values =
    GetValues(
      points,
      useInverse
    );

  const auto range =
    GetHistogramRange(
      values
    );

  TH1F* histogram =
    new TH1F(
      name.c_str(),
      Form(
        ";%s;Entries",
        xTitle.c_str()
      ),
      nBins,
      range.first,
      range.second
    );

  histogram->SetStats(
    0
  );

  histogram->SetLineWidth(
    2
  );

  for(const double value : values)
  {
    histogram->Fill(
      value
    );
  }

  return histogram;
}


// ============================================================================
// Draw one distribution
// ============================================================================

void DrawDistributionPad(
    TPad* pad,
    TH1F* histogram,
    const std::vector<BChannelPoint>& points,
    const std::string& populationLabel,
    const bool useInverse,
    const int ith2,
    const double Vov)
{
  if(!pad ||
     !histogram)
  {
    return;
  }

  pad->cd();

  pad->SetLeftMargin(
    0.14
  );

  pad->SetRightMargin(
    0.05
  );

  pad->SetBottomMargin(
    0.14
  );

  pad->SetTopMargin(
    0.13
  );

  if(populationLabel == "L")
  {
    histogram->SetLineColor(
      kBlue+1
    );

    histogram->SetFillColorAlpha(
      kBlue-9,
      0.35
    );
  }
  else if(populationLabel == "R")
  {
    histogram->SetLineColor(
      kRed+1
    );

    histogram->SetFillColorAlpha(
      kRed-9,
      0.35
    );
  }
  else
  {
    histogram->SetLineColor(
      kBlack
    );

    histogram->SetFillColorAlpha(
      kGray+1,
      0.30
    );
  }

  histogram->Draw(
    "HIST"
  );

  const PopulationStats stats =
    ComputeStats(
      GetValues(
        points,
        useInverse
      )
    );

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(
    62
  );

  latex.SetTextSize(
    0.050
  );

  latex.DrawLatex(
    0.15,
    0.93,
    populationLabel == "ALL" ?
      "All channels" :
      Form(
        "Side %s",
        populationLabel.c_str()
      )
  );

  latex.SetTextFont(
    42
  );

  latex.SetTextSize(
    0.037
  );

  latex.DrawLatex(
    0.15,
    0.84,
    Form(
      "i_{th2} = %d DAC   |   V_{ov} = %.2f V",
      ith2,
      Vov
    )
  );

  //latex.DrawLatex(0.58,0.84,);

  const char* unitLabel =
    useInverse ?
      "ns #upoint ADC/#muA" :
      "#muA/(ns #upoint ADC)";

  latex.DrawLatex(
    0.52,
    0.77,
    Form(
      "#LT%s#GT = %.4g %s",
      useInverse ?
        "1/b" :
        "b",
      stats.mean,
      unitLabel
    )
  );

  latex.DrawLatex(
    0.52,
    0.70,
    Form(
      "RMS = %.4g %s",
      stats.rms,
      unitLabel
    )
  );

  latex.DrawLatex(
    0.58,
    0.63,
    Form(
      "RMS/#LT%s#GT = %.1f%%",
      useInverse ?
        "1/b" :
        "b",
      stats.relRMS
    )
  );
}


// ============================================================================
// Per-channel table
// ============================================================================

void WriteDetailTable(
    const std::vector<BChannelPoint>& points,
    const std::string& outputDir,
    const int ith2)
{
  const std::string fileName =
    outputDir +
    Form(
      "/bParameter_values_th%02d.tsv",
      ith2
    );

  std::ofstream output(
    fileName.c_str()
  );

  output
    << std::setprecision(12)
    << "bar\tside\tith2\tVov\tenergyBin\t"
    << "p0\tp0Err\t"
    << "b\tbErr\tinvB\tinvBErr\t"
    << "fitEmin\tfitEmax\tchi2\tndf\tchi2ndf\t"
    << "source\tobjectName\n";

  for(const auto& point : points)
  {
    output
      << point.bar << '\t'
      << point.side << '\t'
      << point.ith2 << '\t'
      << point.Vov << '\t'
      << point.energyBin << '\t'
      << point.p0 << '\t'
      << point.p0Err << '\t'
      << point.b << '\t'
      << point.bErr << '\t'
      << point.invB << '\t'
      << point.invBErr << '\t'
      << point.fitEmin << '\t'
      << point.fitEmax << '\t'
      << point.chi2 << '\t'
      << point.ndf << '\t'
      << point.chi2ndf << '\t'
      << point.source << '\t'
      << point.objectName
      << '\n';
  }

  output.close();
}


// ============================================================================
// MAIN
// ============================================================================

void plotBParameterDistributions(
    const char* inputFileName)
{
  gROOT->SetBatch(
    kTRUE
  );

  gStyle->SetOptStat(
    0
  );

  gStyle->SetOptFit(
    0
  );

  // ==========================================================================
  // Hard-coded analysis selection
  // ==========================================================================
  const int selectedIth2 = 32;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

  const int firstBar = 3;
  const int lastBar = 12;

  // Minimum profile statistics required to define a populated bin for the
  // automatic fit interval.
  //
  // With the current TB statistics 20 entries/bin is very loose and simply
  // removes empty/sparsely populated tails.
  const double minEntriesPerProfileBin = 20.;

  // ==========================================================================
  // Output
  // ==========================================================================
  const std::string outputDir =
    "/eos/user/c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/"
    "Slope_studies/b_parameter_distributions";

  gSystem->mkdir(
    outputDir.c_str(),
    true
  );

  // ==========================================================================
  // Open input ROOT file
  // ==========================================================================
  TFile* inputFile =
    TFile::Open(
      inputFileName,
      "READ"
    );

  if(!inputFile ||
     inputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot open input ROOT file:\n"
      << inputFileName
      << std::endl;

    return;
  }

  // ==========================================================================
  // First choice: read pre-existing f_slopeLookup TF1s.
  //
  // Step-2 output normally does NOT have these, so the expected behavior for
  // the file passed by the user is to enter the profile-refit fallback below.
  // ==========================================================================
  std::vector<BChannelPoint> points =
    ReadStoredSlopeFits(
      inputFile,
      firstBar,
      lastBar,
      selectedVov,
      selectedIth2,
      selectedEnergyBin
    );

  if(!points.empty())
  {
    std::cout
      << "[INFO] Found "
      << points.size()
      << " stored f_slopeLookup functions. "
      << "Using their p1 parameter directly."
      << std::endl;
  }
  else
  {
    std::cout
      << "[INFO] No f_slopeLookup functions found in the input ROOT file.\n"
      << "       Falling back to Step-2 slope-vs-energy profiles:\n"
      << "       p1_slopeL_energyL_* and p1_slopeR_energyR_*\n"
      << "       Each profile will be fitted with S(E) = p0 + b E."
      << std::endl;

    points =
      FitSlopeProfiles(
        inputFile,
        firstBar,
        lastBar,
        selectedVov,
        selectedIth2,
        selectedEnergyBin,
        minEntriesPerProfileBin
      );
  }

  if(points.empty())
  {
    std::cerr
      << "[ERROR] No usable slope-vs-energy parametrizations were found.\n"
      << "For the Step-2 ROOT file I expected objects such as:\n"
      << "  p1_slopeL_energyL_bar08_Vov3.00_th32_energyBin01\n"
      << "  p1_slopeR_energyR_bar08_Vov3.00_th32_energyBin01"
      << std::endl;

    inputFile->Close();
    delete inputFile;

    return;
  }

  // ==========================================================================
  // Populations
  // ==========================================================================
  const auto pointsAll =
    SelectPoints(
      points,
      "ALL"
    );

  const auto pointsL =
    SelectPoints(
      points,
      "L"
    );

  const auto pointsR =
    SelectPoints(
      points,
      "R"
    );

  std::cout
    << "\n============================================================\n"
    << "b-parameter distributions\n"
    << "  ith2      = "
    << selectedIth2
    << " DAC\n"
    << "  Vov       = "
    << selectedVov
    << " V\n"
    << "  energyBin = "
    << selectedEnergyBin
    << "\n"
    << "  bars      = ["
    << firstBar
    << ","
    << lastBar
    << "]\n"
    << "  N all     = "
    << pointsAll.size()
    << "\n"
    << "  N L       = "
    << pointsL.size()
    << "\n"
    << "  N R       = "
    << pointsR.size()
    << "\n"
    << "============================================================\n"
    << std::endl;

  // Slightly finer binning while keeping the 10-channel side distributions readable.
  const int nBinsSide = 10;
  const int nBinsAll = 16;

  // ==========================================================================
  // Histograms
  //
  // S(E) [uA/ns] = a + b * E[ADC]
  //
  // [b]   = uA / (ns ADC)
  // [1/b] = ns ADC / uA
  // ==========================================================================
  TH1F* hBAll =
    BuildDistribution(
      pointsAll,
      "h_b_all",
      "b [#muA/(ns #upoint ADC)]",
      false,
      nBinsAll
    );

  TH1F* hBL =
    BuildDistribution(
      pointsL,
      "h_b_L",
      "b [#muA/(ns #upoint ADC)]",
      false,
      nBinsSide
    );

  TH1F* hBR =
    BuildDistribution(
      pointsR,
      "h_b_R",
      "b [#muA/(ns #upoint ADC)]",
      false,
      nBinsSide
    );

  TH1F* hInvBAll =
    BuildDistribution(
      pointsAll,
      "h_invB_all",
      "1/b [ns #upoint ADC/#muA]",
      true,
      nBinsAll
    );

  TH1F* hInvBL =
    BuildDistribution(
      pointsL,
      "h_invB_L",
      "1/b [ns #upoint ADC/#muA]",
      true,
      nBinsSide
    );

  TH1F* hInvBR =
    BuildDistribution(
      pointsR,
      "h_invB_R",
      "1/b [ns #upoint ADC/#muA]",
      true,
      nBinsSide
    );

  // ==========================================================================
  // Independent canvases: b
  // ==========================================================================
  TCanvas* canvasBAll =
    new TCanvas(
      Form(
        "c_bParameter_ALL_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasBAll,
    hBAll,
    pointsAll,
    "ALL",
    false,
    selectedIth2,
    selectedVov
  );

  canvasBAll->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasBAll->GetName()
    )
  );

  canvasBAll->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasBAll->GetName()
    )
  );


  TCanvas* canvasBL =
    new TCanvas(
      Form(
        "c_bParameter_L_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasBL,
    hBL,
    pointsL,
    "L",
    false,
    selectedIth2,
    selectedVov
  );

  canvasBL->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasBL->GetName()
    )
  );

  canvasBL->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasBL->GetName()
    )
  );


  TCanvas* canvasBR =
    new TCanvas(
      Form(
        "c_bParameter_R_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasBR,
    hBR,
    pointsR,
    "R",
    false,
    selectedIth2,
    selectedVov
  );

  canvasBR->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasBR->GetName()
    )
  );

  canvasBR->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasBR->GetName()
    )
  );


  // ==========================================================================
  // Independent canvases: 1/b
  // ==========================================================================
  TCanvas* canvasInvBAll =
    new TCanvas(
      Form(
        "c_invBParameter_ALL_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasInvBAll,
    hInvBAll,
    pointsAll,
    "ALL",
    true,
    selectedIth2,
    selectedVov
  );

  canvasInvBAll->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasInvBAll->GetName()
    )
  );

  canvasInvBAll->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasInvBAll->GetName()
    )
  );


  TCanvas* canvasInvBL =
    new TCanvas(
      Form(
        "c_invBParameter_L_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasInvBL,
    hInvBL,
    pointsL,
    "L",
    true,
    selectedIth2,
    selectedVov
  );

  canvasInvBL->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasInvBL->GetName()
    )
  );

  canvasInvBL->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasInvBL->GetName()
    )
  );


  TCanvas* canvasInvBR =
    new TCanvas(
      Form(
        "c_invBParameter_R_th%02d_Vov%.2f_energyBin%02d",
        selectedIth2,
        selectedVov,
        selectedEnergyBin
      ),
      "",
      700,
      600
    );

  DrawDistributionPad(
    canvasInvBR,
    hInvBR,
    pointsR,
    "R",
    true,
    selectedIth2,
    selectedVov
  );

  canvasInvBR->SaveAs(
    Form(
      "%s/%s.png",
      outputDir.c_str(),
      canvasInvBR->GetName()
    )
  );

  canvasInvBR->SaveAs(
    Form(
      "%s/%s.pdf",
      outputDir.c_str(),
      canvasInvBR->GetName()
    )
  );


  // ==========================================================================
  // Numerical table
  // ==========================================================================
  WriteDetailTable(
    points,
    outputDir,
    selectedIth2
  );

  // ==========================================================================
  // Terminal summary
  // ==========================================================================
  for(const std::string side : {"ALL","L","R"})
  {
    const auto selected =
      SelectPoints(
        points,
        side
      );

    const PopulationStats statsB =
      ComputeStats(
        GetValues(
          selected,
          false
        )
      );

    const PopulationStats statsInvB =
      ComputeStats(
        GetValues(
          selected,
          true
        )
      );

    std::cout
      << "\n---------------- "
      << side
      << " ----------------\n"
      << std::setprecision(6)
      << "b   : mean = "
      << statsB.mean
      << ", RMS = "
      << statsB.rms
      << " ("
      << statsB.relRMS
      << "%)\n"
      << "1/b : mean = "
      << statsInvB.mean
      << ", RMS = "
      << statsInvB.rms
      << " ("
      << statsInvB.relRMS
      << "%)\n";
  }

  std::cout
    << "\n============================================================\n"
    << "Plots saved in:\n"
    << outputDir
    << "\n============================================================\n"
    << std::endl;

  // ==========================================================================
  // Cleanup
  // ==========================================================================
  delete canvasBAll;
  delete canvasBL;
  delete canvasBR;

  delete canvasInvBAll;
  delete canvasInvBL;
  delete canvasInvBR;

  delete hBAll;
  delete hBL;
  delete hBR;

  delete hInvBAll;
  delete hInvBL;
  delete hInvBR;

  inputFile->Close();
  delete inputFile;
}

