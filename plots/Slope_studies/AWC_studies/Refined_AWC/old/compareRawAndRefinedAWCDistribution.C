#include <TCanvas.h>
#include <TFile.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

// ============================================================================
// Compare raw AWC distributions with White-Boletti refined AWC distributions.
//
// Input payloads are those produced by the AWC-refinement macro:
//   AWC_refined_allChannels.tsv
//   AWC_refined_separatedSides.tsv
//
// For each ith2:
//   - All-channels refinement: Raw vs Refined
//   - Separated-sides refinement: Raw vs Refined
//
// Default selection: central bars 03--12.
//
// Style:
//   Raw     : dark gray solid line
//   Refined : black solid line
// ============================================================================

struct AWCEntry
{
  int bar = -1;
  std::string side;
  int ith2 = -1;
  double Vov = 0.;
  int energyBin = -1;
  double refinedAWC = 0.;
  double rawAWC = 0.;
  double rawAWCErr = 0.;
};

struct Stats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
  double relRMS = 0.;
};

Stats ComputeStats(const std::vector<double>& values)
{
  Stats s;
  s.n = static_cast<int>(values.size());

  if(values.empty())
    return s;

  s.mean = std::accumulate(values.begin(),values.end(),0.) /
           static_cast<double>(values.size());

  double variance = 0.;

  for(const double value : values)
    variance += (value-s.mean)*(value-s.mean);

  variance /= static_cast<double>(values.size());

  s.rms = std::sqrt(std::max(0.,variance));

  if(std::abs(s.mean) > 1.e-12)
    s.relRMS = 100.*s.rms/std::abs(s.mean);

  return s;
}

bool ReadPayload(const std::string& fileName,std::vector<AWCEntry>& entries)
{
  entries.clear();

  std::ifstream input(fileName);

  if(!input.is_open())
  {
    std::cerr << "[ERROR] Cannot open payload: " << fileName << std::endl;
    return false;
  }

  std::string line;

  while(std::getline(input,line))
  {
    if(line.empty())
      continue;

    if(line[0] == '#')
      continue;

    if(line.rfind("bar\t",0) == 0)
      continue;

    std::stringstream ss(line);

    AWCEntry entry;

    if(!(ss >> entry.bar
            >> entry.side
            >> entry.ith2
            >> entry.Vov
            >> entry.energyBin
            >> entry.refinedAWC
            >> entry.rawAWC
            >> entry.rawAWCErr))
    {
      std::cerr << "[WARNING] Cannot parse line:\n" << line << std::endl;
      continue;
    }

    if(!std::isfinite(entry.refinedAWC) ||
       !std::isfinite(entry.rawAWC))
      continue;

    entries.push_back(entry);
  }

  std::cout
    << "[INFO] Read "
    << entries.size()
    << " entries from "
    << fileName
    << std::endl;

  return !entries.empty();
}

std::pair<double,double> GetCommonRange(
  const std::vector<double>& rawValues,
  const std::vector<double>& refinedValues)
{
  std::vector<double> values = rawValues;
  values.insert(values.end(),refinedValues.begin(),refinedValues.end());

  if(values.empty())
    return {0.,1.};

  const auto minmax = std::minmax_element(values.begin(),values.end());

  double xmin = *minmax.first;
  double xmax = *minmax.second;

  if(!(xmax > xmin))
  {
    const double scale = std::max(1.,std::abs(xmin));
    return {xmin-0.2*scale,xmax+0.2*scale};
  }

  const double width = xmax-xmin;

  return {xmin-0.15*width,xmax+0.15*width};
}

void DrawComparison(
  const int ith2,
  const double Vov,
  const int energyBin,
  const int firstBar,
  const int lastBar,
  const std::vector<double>& rawValues,
  const std::vector<double>& refinedValues,
  const std::string& methodLabel,
  const std::string& tag,
  const std::string& plotDir,
  TFile* outputFile)
{
  if(rawValues.empty() || refinedValues.empty())
    return;

  const Stats rawStats = ComputeStats(rawValues);
  const Stats refinedStats = ComputeStats(refinedValues);

  const auto range = GetCommonRange(rawValues,refinedValues);

  // 20 central channels by default -> 12 bins gives a readable presentation.
  const int nBins = 12;

  TH1F* hRaw = new TH1F(
    Form("h1_rawAWC_%s_th%02d_Vov%.2f_energyBin%02d",
         tag.c_str(),ith2,Vov,energyBin),
    ";AWC [#muA];Channels",
    nBins,range.first,range.second);

  TH1F* hRefined = new TH1F(
    Form("h1_refinedAWC_%s_th%02d_Vov%.2f_energyBin%02d",
         tag.c_str(),ith2,Vov,energyBin),
    ";AWC [#muA];Channels",
    nBins,range.first,range.second);

  for(const double value : rawValues)
    hRaw->Fill(value);

  for(const double value : refinedValues)
    hRefined->Fill(value);

  hRaw->SetStats(0);
  hRefined->SetStats(0);

  // Raw: dark gray. Refined: black.
  // Both solid: clearer than a dashed outline for low-statistics histograms.
  hRaw->SetLineColor(kGray+2);
  hRaw->SetLineWidth(3);
  hRaw->SetLineStyle(1);

  hRefined->SetLineColor(kBlack);
  hRefined->SetLineWidth(3);
  hRefined->SetLineStyle(1);

  const double ymax = std::max(hRaw->GetMaximum(),hRefined->GetMaximum());
  hRaw->SetMaximum(1.45*ymax);

  TCanvas* canvas = new TCanvas(
    Form("c_rawVsRefined_%s_th%02d_Vov%.2f_energyBin%02d",
         tag.c_str(),ith2,Vov,energyBin),
    "",850,680);

  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.12);
  canvas->SetTopMargin(0.10);

  hRaw->Draw("HIST");
  hRefined->Draw("HIST SAME");

  TLegend* legend = new TLegend(0.45,0.68,0.90,0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.031);

  legend->AddEntry(
    hRaw,
    Form("Raw: mean=%.2f #muA, RMS=%.1f%%",
         rawStats.mean,rawStats.relRMS),
    "l");

  legend->AddEntry(
    hRefined,
    Form("Refined: mean=%.2f #muA, RMS=%.1f%%",
         refinedStats.mean,refinedStats.relRMS),
    "l");

  legend->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.050);
  latex.DrawLatex(0.14,0.93,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.036);
  latex.DrawLatex(0.25,0.93,"Private work");

  latex.SetTextFont(42);
  latex.SetTextSize(0.033);

  latex.DrawLatex(
    0.15,0.84,
    Form("i_{th2}=%d DAC, V_{ov}=%.2f V",ith2,Vov));

  latex.DrawLatex(
    0.15,0.79,
    Form("DUT bars [%d,%d]",firstBar,lastBar));

  latex.DrawLatex(
    0.15,0.74,
    methodLabel.c_str());

  canvas->RedrawAxis();

  canvas->SaveAs(
    Form("%s/%s.png",plotDir.c_str(),canvas->GetName()));

  canvas->SaveAs(
    Form("%s/%s.pdf",plotDir.c_str(),canvas->GetName()));

  if(outputFile)
  {
    outputFile->cd();
    hRaw->Write();
    hRefined->Write();
    canvas->Write();
  }

  std::cout
    << "[" << tag << "] ith2=" << ith2
    << "  raw RMS=" << rawStats.relRMS << "%"
    << "  refined RMS=" << refinedStats.relRMS << "%"
    << std::endl;

  delete legend;
  delete canvas;
  delete hRaw;
  delete hRefined;
}

void compareRawAndRefinedAWCDistributions(
  const char* refinedAllPayload =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/AWC_refined_allChannels.tsv",
  const char* refinedSidesPayload =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/AWC_refined_separatedSides.tsv",
  const char* outputBaseDir =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/distributions",
  const char* plotBaseDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_refinement/distributions",
  const double selectedVov = 3.00,
  const int selectedEnergyBin = 1,
  const int firstBar = 3,
  const int lastBar = 12)
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);

  if(firstBar < 0 || lastBar > 15 || firstBar > lastBar)
  {
    std::cerr
      << "[ERROR] Invalid bar range: "
      << firstBar << " -> " << lastBar
      << std::endl;
    return;
  }

  gSystem->mkdir(outputBaseDir,true);
  gSystem->mkdir(plotBaseDir,true);

  std::vector<AWCEntry> allEntries;
  std::vector<AWCEntry> sideEntries;

  if(!ReadPayload(refinedAllPayload,allEntries))
    return;

  if(!ReadPayload(refinedSidesPayload,sideEntries))
    return;

  std::map<int,std::vector<double>> rawAll;
  std::map<int,std::vector<double>> refinedAll;

  std::map<int,std::vector<double>> rawSides;
  std::map<int,std::vector<double>> refinedSides;

  for(const auto& entry : allEntries)
  {
    if(entry.bar < firstBar || entry.bar > lastBar)
      continue;

    if(std::abs(entry.Vov-selectedVov) > 1.e-6)
      continue;

    if(entry.energyBin != selectedEnergyBin)
      continue;

    rawAll[entry.ith2].push_back(entry.rawAWC);
    refinedAll[entry.ith2].push_back(entry.refinedAWC);
  }

  for(const auto& entry : sideEntries)
  {
    if(entry.bar < firstBar || entry.bar > lastBar)
      continue;

    if(std::abs(entry.Vov-selectedVov) > 1.e-6)
      continue;

    if(entry.energyBin != selectedEnergyBin)
      continue;

    rawSides[entry.ith2].push_back(entry.rawAWC);
    refinedSides[entry.ith2].push_back(entry.refinedAWC);
  }

  const std::string rootOutputName =
    std::string(outputBaseDir) +
    "/raw_vs_refined_AWC_distributions.root";

  TFile* outputFile =
    TFile::Open(rootOutputName.c_str(),"RECREATE");

  if(!outputFile || outputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot create output ROOT file: "
      << rootOutputName
      << std::endl;
    return;
  }

  const int expectedChannels =
    2*(lastBar-firstBar+1);

  for(const auto& item : rawAll)
  {
    const int ith2 = item.first;

    if(refinedAll.count(ith2) == 0 ||
       rawSides.count(ith2) == 0 ||
       refinedSides.count(ith2) == 0)
    {
      std::cerr
        << "[WARNING] Missing payload branch for ith2="
        << ith2
        << std::endl;
      continue;
    }

    if(static_cast<int>(rawAll[ith2].size()) != expectedChannels)
    {
      std::cout
        << "[WARNING] All-channel payload: expected "
        << expectedChannels
        << " entries, found "
        << rawAll[ith2].size()
        << " for ith2=" << ith2
        << std::endl;
    }

    if(static_cast<int>(rawSides[ith2].size()) != expectedChannels)
    {
      std::cout
        << "[WARNING] Separated-side payload: expected "
        << expectedChannels
        << " entries, found "
        << rawSides[ith2].size()
        << " for ith2=" << ith2
        << std::endl;
    }

    DrawComparison(
      ith2,
      selectedVov,
      selectedEnergyBin,
      firstBar,
      lastBar,
      rawAll[ith2],
      refinedAll[ith2],
      "All-channels refinement",
      "allChannels",
      plotBaseDir,
      outputFile);

    DrawComparison(
      ith2,
      selectedVov,
      selectedEnergyBin,
      firstBar,
      lastBar,
      rawSides[ith2],
      refinedSides[ith2],
      "Separated-side refinement",
      "separatedSides",
      plotBaseDir,
      outputFile);
  }

  outputFile->Write();
  outputFile->Close();

  delete outputFile;

  std::cout
    << "\n============================================================\n"
    << "Raw vs refined AWC distributions completed\n"
    << "ROOT output : " << rootOutputName << "\n"
    << "Plots       : " << plotBaseDir << "\n"
    << "Bar range   : " << firstBar << " -> " << lastBar << "\n"
    << "============================================================"
    << std::endl;
}

