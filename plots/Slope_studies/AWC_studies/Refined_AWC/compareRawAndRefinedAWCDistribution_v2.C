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
// Compare raw and refined AWC distributions.
//
// Two outputs are produced for each ith2:
//   1) All-channels comparison:
//        raw AWC vs refined AWC (all-channels refinement)
//   2) Separated-sides comparison:
//        L raw vs L refined vs R raw vs R refined
//
// Default bar range: 03--12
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

// ----------------------------------------------------------------------------

Stats ComputeStats(const std::vector<double>& values)
{
  Stats s;
  s.n = static_cast<int>(values.size());

  if(values.empty())
    return s;

  s.mean = std::accumulate(values.begin(),values.end(),0.) / static_cast<double>(values.size());
 
  double variance = 0.;
  for(const double value : values)
    variance += (value-s.mean)*(value-s.mean);

  variance /= static_cast<double>(values.size());

  s.rms = std::sqrt(std::max(0.,variance));

  if(std::abs(s.mean) > 1.e-12)
    s.relRMS = 100.*s.rms/std::abs(s.mean);

  return s;
}

// ----------------------------------------------------------------------------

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
    if(line.empty()) continue;
    if(line[0] == '#') continue;
    if(line.rfind("bar\t",0) == 0) continue;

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

    if(!std::isfinite(entry.refinedAWC) || !std::isfinite(entry.rawAWC))
      continue;

    entries.push_back(entry);
  }

  std::cout
    << "[INFO] Read " << entries.size()
    << " entries from " << fileName
    << std::endl;

  return !entries.empty();
}

// ----------------------------------------------------------------------------

std::pair<double,double> GetCommonRange(const std::vector<double>& values)
{
  if(values.empty())
    return {0.,1.};

  const auto minmax = std::minmax_element(values.begin(),values.end());

  double xmin = *minmax.first;
  double xmax = *minmax.second;

  if(!(xmax > xmin))
  {
    const double scale = std::max(1.,std::abs(xmin));
    return {xmin-0.2*scale, xmax+0.2*scale};
  }

  const double width = xmax - xmin;
  return {xmin - 0.15*width, xmax + 0.15*width};
}

// ----------------------------------------------------------------------------

void FillHistogram(TH1F* histo,const std::vector<double>& values)
{
  if(!histo) return;
  for(const double value : values)
    histo->Fill(value);
}

// ----------------------------------------------------------------------------
// ALL-CHANNELS COMPARISON
// ----------------------------------------------------------------------------

void DrawAllChannelsComparison(
  const int ith2,
  const double Vov,
  const int energyBin,
  const int firstBar,
  const int lastBar,
  const std::vector<double>& rawValues,
  const std::vector<double>& refinedValues,
  const std::string& plotDir,
  TFile* outputFile)
{
  if(rawValues.empty() || refinedValues.empty())
    return;

  Stats rawStats = ComputeStats(rawValues);
  Stats refinedStats = ComputeStats(refinedValues);

  std::vector<double> allValues = rawValues;
  allValues.insert(allValues.end(),refinedValues.begin(),refinedValues.end());
  const auto range = GetCommonRange(allValues);

  const int nBins = 12;

  TH1F* hRaw = new TH1F(Form("h1_rawAWC_allChannels_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
 
  TH1F* hRefined = new TH1F(Form("h1_refinedAWC_allChannels_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
    
  FillHistogram(hRaw,rawValues);
  FillHistogram(hRefined,refinedValues);

  hRaw->SetStats(0);
  hRefined->SetStats(0);

  // --- Style: transparent fills
  hRaw->SetLineColor(kGray+1);
  hRaw->SetLineWidth(3);
  hRaw->SetFillColorAlpha(kGray,0.35);
  hRaw->GetXaxis()->SetTitleSize(0.05);
  hRaw->GetYaxis()->SetTitleSize(0.05);

  hRefined->SetLineColor(kBlack);
  hRefined->SetLineWidth(3);
  hRefined->SetFillColorAlpha(kBlack,0.3);

  const double ymax = std::max(hRaw->GetMaximum(),hRefined->GetMaximum());

  hRaw->SetMaximum(1.55*ymax);
  hRaw->SetMinimum(0.);

  TCanvas* c = new TCanvas(Form("c_rawVsRefined_allChannels_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),"",900,700);
   
  c->SetLeftMargin(0.12);
  c->SetRightMargin(0.04);
  c->SetBottomMargin(0.12);
  c->SetTopMargin(0.10);

  hRaw->Draw("HIST");
  hRefined->Draw("HIST SAME");

  TLegend* leg = new TLegend(0.43,0.68,0.80,0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.030);

  leg->AddEntry(hRaw,Form("Raw: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",rawStats.mean,rawStats.rms,rawStats.relRMS),"lf");
  leg->AddEntry(hRefined,Form("Trimmed: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",refinedStats.mean,refinedStats.rms,refinedStats.relRMS),"lf");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.050);
  latex.DrawLatex(0.13,0.93,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.036);
  latex.DrawLatex(0.24,0.93,"Private work");

  latex.SetTextFont(42);
  latex.SetTextSize(0.032);
  latex.DrawLatex(0.14,0.84,Form("i_{th2}=%d DAC, V_{ov}=%.2f V",ith2,Vov));
  latex.DrawLatex(0.14,0.79,Form("DUT bars [%d,%d]",firstBar,lastBar));
  latex.DrawLatex(0.14,0.74,"All-channels trim");

  c->RedrawAxis();

  c->SaveAs(Form("%s/%s.png",plotDir.c_str(),c->GetName()));
  c->SaveAs(Form("%s/%s.pdf",plotDir.c_str(),c->GetName()));

  if(outputFile)
  {
    outputFile->cd();
    hRaw->Write();
    hRefined->Write();
    c->Write();
  }

  delete leg;
  delete c;
  delete hRaw;
  delete hRefined;
}

// ----------------------------------------------------------------------------
// SEPARATED-SIDES COMPARISON
// ----------------------------------------------------------------------------

// ----------------------------------------------------------------------------
// SEPARATED-SIDES COMPARISON
//
// Two independent plots are produced:
//
//   1) L channels: Raw AWC vs Refined AWC
//   2) R channels: Raw AWC vs Refined AWC
//
// The statistics are therefore computed independently for the two sides.
// ----------------------------------------------------------------------------

void DrawSeparatedSidesComparison(
  const int ith2,
  const double Vov,
  const int energyBin,
  const int firstBar,
  const int lastBar,
  const std::vector<double>& rawL,
  const std::vector<double>& refinedL,
  const std::vector<double>& rawR,
  const std::vector<double>& refinedR,
  const std::string& plotDir,
  TFile* outputFile)

{

  if(rawL.empty() || refinedL.empty() || rawR.empty() || refinedR.empty())
    return;
 
  // ==========================================================================
  // Statistics
  // ==========================================================================

  Stats statsRawL     = ComputeStats(rawL);
  Stats statsRefinedL = ComputeStats(refinedL);
  Stats statsRawR     = ComputeStats(rawR);
  Stats statsRefinedR = ComputeStats(refinedR);


  // ==========================================================================
  // LEFT SIDE
  // ==========================================================================

  std::vector<double> allValuesL = rawL;
  allValuesL.insert(allValuesL.end(), refinedL.begin(),refinedL.end());
  const auto rangeL =GetCommonRange(allValuesL);
  const int nBins = 12;

  TH1F* hRawL = new TH1F(Form("h1_rawAWC_L_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,rangeL.first,rangeL.second);
          
  TH1F* hRefinedL = new TH1F(Form("h1_refinedAWC_L_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,rangeL.first,rangeL.second);
            
  FillHistogram(hRawL,rawL);
  FillHistogram(hRefinedL,refinedL);
  
  hRawL->SetStats(0);
  hRefinedL->SetStats(0);

  // --------------------------------------------------------------------------
  // L-side style
  //
  // Raw     -> lighter red
  // Refined -> darker red
  // --------------------------------------------------------------------------

  hRawL->SetLineColor(kRed-4);
  hRawL->SetLineWidth(3);
  hRawL->SetFillColorAlpha(kRed-10,0.65);


  hRefinedL->SetLineColor(kMagenta+3);
  hRefinedL->SetLineWidth(3);
  hRefinedL->SetFillColorAlpha(kMagenta,0.2);

  const double ymaxL =std::max(hRawL->GetMaximum(),hRefinedL->GetMaximum());
  hRawL->SetMaximum(1.55*ymaxL);
  hRawL->SetMinimum(0.);

  // --------------------------------------------------------------------------
  // L canvas
  // --------------------------------------------------------------------------

  TCanvas* cL = new TCanvas(Form("c_rawVsRefined_separatedSides_L_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),"",900,700);
      
  cL->SetLeftMargin(0.12);
  cL->SetRightMargin(0.04);
  cL->SetBottomMargin(0.12);
  cL->SetTopMargin(0.10);

  hRawL->Draw("HIST");
  hRefinedL->Draw("HIST SAME"); 
 
  // --------------------------------------------------------------------------
  // L legend
  // --------------------------------------------------------------------------

  TLegend* legL = new TLegend(0.44,0.67,0.85,0.88);
 
  legL->SetBorderSize(0);
  legL->SetFillStyle(0);
  legL->SetTextFont(42);
  legL->SetTextSize(0.029);

  legL->AddEntry(hRawL,Form("L raw: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRawL.mean,statsRawL.rms,statsRawL.relRMS),"lf");
  legL->AddEntry(hRefinedL,Form("L trimmed: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRefinedL.mean,statsRefinedL.rms,statsRefinedL.relRMS),"lf");
        
  legL->Draw();

  // --------------------------------------------------------------------------
  // L labels
  // --------------------------------------------------------------------------

  TLatex latexL;

  latexL.SetNDC();


  latexL.SetTextFont(61);
  latexL.SetTextSize(0.050);

  latexL.DrawLatex(0.13,0.93,"CMS");
  latexL.SetTextFont(52);
  latexL.SetTextSize(0.036);
  latexL.DrawLatex(0.24,0.93,"Private work");
  latexL.SetTextFont(42);
  latexL.SetTextSize(0.031);
  latexL.DrawLatex(0.14,0.84,Form("i_{th2}=%d DAC, V_{ov}=%.2f V",ith2,Vov));
  latexL.DrawLatex(0.14,0.79,Form("DUT bars [%d,%d]",firstBar,lastBar));
  latexL.DrawLatex(0.14,0.74,"Separated-sides trim: L channels");
   
  cL->RedrawAxis();
  cL->SaveAs(Form("%s/%s.png",plotDir.c_str(),cL->GetName()));
  cL->SaveAs(Form("%s/%s.pdf",plotDir.c_str(),cL->GetName()));
    

  // ==========================================================================
  // RIGHT SIDE
  // ==========================================================================

  std::vector<double> allValuesR = rawR;
  allValuesR.insert(allValuesR.end(),refinedR.begin(),refinedR.end());
  const auto rangeR = GetCommonRange(allValuesR);
  
  TH1F* hRawR = new TH1F(Form("h1_rawAWC_R_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,rangeR.first,rangeR.second);
          
  TH1F* hRefinedR = new TH1F( Form("h1_refinedAWC_R_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,rangeR.first,rangeR.second);
           
  FillHistogram(hRawR,rawR);
  FillHistogram(hRefinedR,refinedR);
  
  hRawR->SetStats(0);
  hRefinedR->SetStats(0);

  // --------------------------------------------------------------------------
  // R-side style
  //
  // Raw     -> lighter blue
  // Refined -> darker blue
  // --------------------------------------------------------------------------
 hRawR->SetLineColor(kAzure+7);
 hRawR->SetLineWidth(3);
 hRawR->SetFillColorAlpha(kAzure-3,0.25);

 hRefinedR->SetLineColor(kBlue+2);
 hRefinedR->SetLineWidth(3);
 hRefinedR->SetFillColorAlpha(kBlue+1,0.4); 
  
 const double ymaxR = std::max(hRawR->GetMaximum(),hRefinedR->GetMaximum());  
  hRawR->SetMaximum(1.55*ymaxR);
  hRawR->SetMinimum(0.);
 
  // --------------------------------------------------------------------------
  // R canvas
  // --------------------------------------------------------------------------

  TCanvas* cR =new TCanvas(Form("c_rawVsRefined_separatedSides_R_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),"",900,700);

  cR->SetLeftMargin(0.12);
  cR->SetRightMargin(0.04);
  cR->SetBottomMargin(0.12);
  cR->SetTopMargin(0.10);

  hRawR->Draw("HIST");
  hRefinedR->Draw("HIST SAME");
 
  // --------------------------------------------------------------------------
  // R legend
  // --------------------------------------------------------------------------

  TLegend* legR = new TLegend(0.44,0.67,0.85,0.88);
 
  legR->SetBorderSize(0);
  legR->SetFillStyle(0);
  legR->SetTextFont(42);
  legR->SetTextSize(0.029);

  legR->AddEntry(hRawR,Form("R raw: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRawR.mean,statsRawR.rms,statsRawR.relRMS),"lf");
  legR->AddEntry(hRefinedR,Form("R trimmed: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRefinedR.mean,statsRefinedR.rms,statsRefinedR.relRMS),"lf");
      
  legR->Draw();

  // --------------------------------------------------------------------------
  // R labels
  // --------------------------------------------------------------------------

  TLatex latexR;

  latexR.SetNDC();


  latexR.SetTextFont(61);
  latexR.SetTextSize(0.050);

  latexR.DrawLatex(
    0.13,
    0.93,
    "CMS"
  );


  latexR.SetTextFont(52);
  latexR.SetTextSize(0.036);

  latexR.DrawLatex(
    0.24,
    0.93,
    "Private work"
  );


  latexR.SetTextFont(42);
  latexR.SetTextSize(0.031);


  latexR.DrawLatex(
    0.14,
    0.84,
    Form(
      "i_{th2}=%d DAC, V_{ov}=%.2f V",
      ith2,
      Vov
    )
  );


  latexR.DrawLatex(
    0.14,
    0.79,
    Form(
      "DUT bars [%d,%d]",
      firstBar,
      lastBar
    )
  );


  latexR.DrawLatex(
    0.14,
    0.74,
    "Separated-sides trim: R channels"
  );


  cR->RedrawAxis();


  cR->SaveAs(
    Form(
      "%s/%s.png",
      plotDir.c_str(),
      cR->GetName()
    )
  );


  cR->SaveAs(
    Form(
      "%s/%s.pdf",
      plotDir.c_str(),
      cR->GetName()
    )
  );


  // ==========================================================================
  // ROOT output
  // ==========================================================================

  if(outputFile)
  {
    outputFile->cd();

    hRawL->Write();
    hRefinedL->Write();

    hRawR->Write();
    hRefinedR->Write();

    cL->Write();
    cR->Write();
  }


  // ==========================================================================
  // Terminal summary
  // ==========================================================================

  std::cout
    << "[Separated sides, ith2=" << ith2 << "]\n"
    << "  L raw     : mean=" << statsRawL.mean
    << " uA  RMS=" << statsRawL.rms
    << " uA (" << statsRawL.relRMS << "%)\n"
    << "  L refined : mean=" << statsRefinedL.mean
    << " uA  RMS=" << statsRefinedL.rms
    << " uA (" << statsRefinedL.relRMS << "%)\n"
    << "  R raw     : mean=" << statsRawR.mean
    << " uA  RMS=" << statsRawR.rms
    << " uA (" << statsRawR.relRMS << "%)\n"
    << "  R refined : mean=" << statsRefinedR.mean
    << " uA  RMS=" << statsRefinedR.rms
    << " uA (" << statsRefinedR.relRMS << "%)"
    << std::endl;


  // ==========================================================================
  // Cleanup
  // ==========================================================================

  delete legL;
  delete legR;

  delete cL;
  delete cR;

  delete hRawL;
  delete hRefinedL;

  delete hRawR;
  delete hRefinedR;
}



/*
void DrawSeparatedSidesComparison(
  const int ith2,
  const double Vov,
  const int energyBin,
  const int firstBar,
  const int lastBar,
  const std::vector<double>& rawL,
  const std::vector<double>& refinedL,
  const std::vector<double>& rawR,
  const std::vector<double>& refinedR,
  const std::string& plotDir,
  TFile* outputFile)
{
  if(rawL.empty() || refinedL.empty() || rawR.empty() || refinedR.empty())
    return;

  Stats statsRawL     = ComputeStats(rawL);
  Stats statsRefinedL = ComputeStats(refinedL);
  Stats statsRawR     = ComputeStats(rawR);
  Stats statsRefinedR = ComputeStats(refinedR);

  std::vector<double> allValues;
  allValues.insert(allValues.end(),rawL.begin(),rawL.end());
  allValues.insert(allValues.end(),refinedL.begin(),refinedL.end());
  allValues.insert(allValues.end(),rawR.begin(),rawR.end());
  allValues.insert(allValues.end(),refinedR.begin(),refinedR.end());

  const auto range = GetCommonRange(allValues);

  const int nBins = 12;

  TH1F* hRawL = new TH1F(Form("h1_rawAWC_L_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
 
  TH1F* hRefinedL = new TH1F(Form("h1_refinedAWC_L_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
    
  TH1F* hRawR = new TH1F(Form("h1_rawAWC_R_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
     
  TH1F* hRefinedR = new TH1F(Form("h1_refinedAWC_R_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";AWC [#muA];Entries",nBins,range.first,range.second);
    
  FillHistogram(hRawL,rawL);
  FillHistogram(hRefinedL,refinedL);
  FillHistogram(hRawR,rawR);
  FillHistogram(hRefinedR,refinedR);

  hRawL->SetStats(0);
  hRefinedL->SetStats(0);
  hRawR->SetStats(0);
  hRefinedR->SetStats(0);

  // --- L side: red shades
  hRawL->SetLineColor(kRed-4);
  hRawL->SetLineWidth(3);
  hRawL->SetFillColorAlpha(kRed-9,0.35);

  hRefinedL->SetLineColor(kRed+1);
  hRefinedL->SetLineWidth(3);
  hRefinedL->SetFillColorAlpha(kRed+1,0.18);

  // --- R side: blue shades
  hRawR->SetLineColor(kBlue-4);
  hRawR->SetLineWidth(3);
  hRawR->SetFillColorAlpha(kBlue-9,0.35);

  hRefinedR->SetLineColor(kBlue+1);
  hRefinedR->SetLineWidth(3);
  hRefinedR->SetFillColorAlpha(kBlue+1,0.18);

  const double ymax = std::max(std::max(hRawL->GetMaximum(),hRefinedL->GetMaximum()),std::max(hRawR->GetMaximum(),hRefinedR->GetMaximum())); 
    
  hRawL->SetMaximum(2.10*ymax);
  hRawL->SetMinimum(0.);

  TCanvas* c = new TCanvas(Form("c_rawVsRefined_separatedSides_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),"",980,760);
   
  c->SetLeftMargin(0.12);
  c->SetRightMargin(0.04);
  c->SetBottomMargin(0.12);
  c->SetTopMargin(0.10);

  hRawL->Draw("HIST");
  hRefinedL->Draw("HIST SAME");
  hRawR->Draw("HIST SAME");
  hRefinedR->Draw("HIST SAME");

  TLegend* leg = new TLegend(0.57,0.70,0.92,0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.028);

  leg->AddEntry(hRawL,     "L raw",     "lf");
  leg->AddEntry(hRefinedL, "L refined", "lf");
  leg->AddEntry(hRawR,     "R raw",     "lf");
  leg->AddEntry(hRefinedR, "R refined", "lf");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.050);
  latex.DrawLatex(0.13,0.93,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.036);
  latex.DrawLatex(0.24,0.93,"Private work");

  latex.SetTextFont(42);
  latex.SetTextSize(0.031);
  latex.DrawLatex(0.14,0.84,Form("i_{th2}=%d DAC, V_{ov}=%.2f V",ith2,Vov));
  latex.DrawLatex(0.14,0.79,Form("DUT bars [%d,%d]",firstBar,lastBar));
  latex.DrawLatex(0.14,0.74,"Separated-sides refinement");

  // --- Statistics block: L side
  latex.SetTextSize(0.027);
  latex.SetTextColor(kRed+1);
  latex.DrawLatex(0.14,0.66,Form("L raw:     mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRawL.mean,statsRawL.rms,statsRawL.relRMS));
  latex.DrawLatex(0.14,0.62,Form("L refined: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRefinedL.mean,statsRefinedL.rms,statsRefinedL.relRMS));
   
  // --- Statistics block: R side
  latex.SetTextColor(kBlue+1);
  latex.DrawLatex(0.14,0.55,Form("R raw:     mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRawR.mean,statsRawR.rms,statsRawR.relRMS));
  latex.DrawLatex(0.14,0.51,Form("R refined: mean=%.2f #muA, RMS=%.2f #muA (%.1f%%)",statsRefinedR.mean,statsRefinedR.rms,statsRefinedR.relRMS));
    
  latex.SetTextColor(kBlack);

  c->RedrawAxis();

  c->SaveAs(Form("%s/%s.png",plotDir.c_str(),c->GetName()));
  c->SaveAs(Form("%s/%s.pdf",plotDir.c_str(),c->GetName()));

  if(outputFile)
  {
    outputFile->cd();
    hRawL->Write();
    hRefinedL->Write();
    hRawR->Write();
    hRefinedR->Write();
    c->Write();
  }

  delete leg;
  delete c;
  delete hRawL;
  delete hRefinedL;
  delete hRawR;
  delete hRefinedR;
}
*/
// ----------------------------------------------------------------------------
// MAIN MACRO
// ----------------------------------------------------------------------------

void compareRawAndRefinedAWCDistributions_v2(
  const char* refinedAllPayload =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/AWC_refined_allChannels.tsv",
  const char* refinedSidesPayload =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/AWC_refined_separatedSides.tsv",
  const char* outputBaseDir =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement/distributions_v2",
  const char* plotBaseDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_refinement/distributions_v2",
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

  // Containers
  std::map<int,std::vector<double>> rawAllByIth2;
  std::map<int,std::vector<double>> refinedAllByIth2;

  std::map<int,std::vector<double>> rawLByIth2;
  std::map<int,std::vector<double>> refinedLByIth2;
  std::map<int,std::vector<double>> rawRByIth2;
  std::map<int,std::vector<double>> refinedRByIth2;

  // --- All-channels payload
  for(const auto& entry : allEntries)
  {
    if(entry.bar < firstBar || entry.bar > lastBar) continue;
    if(std::abs(entry.Vov-selectedVov) > 1.e-6) continue;
    if(entry.energyBin != selectedEnergyBin) continue;

    rawAllByIth2[entry.ith2].push_back(entry.rawAWC);
    refinedAllByIth2[entry.ith2].push_back(entry.refinedAWC);
  }

  // --- Separated-sides payload
  for(const auto& entry : sideEntries)
  {
    if(entry.bar < firstBar || entry.bar > lastBar) continue;
    if(std::abs(entry.Vov-selectedVov) > 1.e-6) continue;
    if(entry.energyBin != selectedEnergyBin) continue;

    if(entry.side == "L")
    {
      rawLByIth2[entry.ith2].push_back(entry.rawAWC);
      refinedLByIth2[entry.ith2].push_back(entry.refinedAWC);
    }
    else if(entry.side == "R")
    {
      rawRByIth2[entry.ith2].push_back(entry.rawAWC);
      refinedRByIth2[entry.ith2].push_back(entry.refinedAWC);
    }
  }

  const std::string rootOutputName =
    std::string(outputBaseDir) +
    "/raw_vs_refined_AWC_distributions_v2.root";

  TFile* outputFile = TFile::Open(rootOutputName.c_str(),"RECREATE");

  if(!outputFile || outputFile->IsZombie())
  {
    std::cerr
      << "[ERROR] Cannot create output ROOT file: "
      << rootOutputName
      << std::endl;
    return;
  }

  for(const auto& item : rawAllByIth2)
  {
    const int ith2 = item.first;

    if(refinedAllByIth2.count(ith2) == 0) continue;
    if(rawLByIth2.count(ith2) == 0 || refinedLByIth2.count(ith2) == 0) continue;
    if(rawRByIth2.count(ith2) == 0 || refinedRByIth2.count(ith2) == 0) continue;

    DrawAllChannelsComparison(
      ith2,
      selectedVov,
      selectedEnergyBin,
      firstBar,
      lastBar,
      rawAllByIth2[ith2],
      refinedAllByIth2[ith2],
      plotBaseDir,
      outputFile);

    DrawSeparatedSidesComparison(
      ith2,
      selectedVov,
      selectedEnergyBin,
      firstBar,
      lastBar,
      rawLByIth2[ith2],
      refinedLByIth2[ith2],
      rawRByIth2[ith2],
      refinedRByIth2[ith2],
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
