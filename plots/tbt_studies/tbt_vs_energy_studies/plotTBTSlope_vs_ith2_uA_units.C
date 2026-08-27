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
// Fit result
// ==========================================================

struct LinearSlopeResult
{
  double slope = 0.;
  double slopeError = 0.;
  bool valid = false;
};


// ==========================================================
// Retrieve p1 from a pol1 fit
// ==========================================================

LinearSlopeResult GetTBTSlopeResult(
    TFile* inputFile,
    const int bar,
    const std::string& side,
    const int ith2,
    const double Vov,
    const int energyBin)
{
  LinearSlopeResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
    return result;

  const std::string functionName = Form("f_p1_tbt_vs_energy_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d",side.c_str(),bar,Vov,ith2,energyBin);

  /*
   * Without specifying a ROOT cycle, Get() retrieves
   * the current/highest cycle.
   */
  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));

  if(fit == nullptr)
  {
    std::cerr << "[WARNING] Fit not found: " << functionName << std::endl;
    return result;
  }

  if(fit->GetNpar() < 2)
  {
    std::cerr
      << "[WARNING] Function has fewer than two parameters: "  << functionName << std::endl;

    return result;
  }

  result.slope = fit->GetParameter(1);
  result.slopeError = fit->GetParError(1);
  result.valid = std::isfinite(result.slope) && std::isfinite(result.slopeError) && result.slopeError >= 0.;
 
  return result;
}


// ==========================================================
// Automatic common y range for two overlaid graphs
// ==========================================================

bool SetAutomaticYRangeForOverlay(
    TGraphErrors* axisGraph,
    const TGraphErrors* secondGraph,
    const double lowerMarginFraction = 0.15,
    const double upperMarginFraction = 0.30,
    const double minimumHalfWidth = 0.02)
{
  if(axisGraph == nullptr)
    return false;

  double globalMinimum = std::numeric_limits<double>::max();
  double globalMaximum =-std::numeric_limits<double>::max();
 
  int validPoints = 0;

  auto updateRange = [&](const TGraphErrors* graph)
    {
      if(graph == nullptr)
        return;

      for(int point = 0; point < graph->GetN();++point) 
      { 
        double x = 0.;
        double y = 0.;

        graph->GetPoint(point,x,y);
        const double errorY = std::abs(graph->GetErrorY(point));
 
        if(!std::isfinite(y) || !std::isfinite(errorY)) 
        { 
          continue;
        }

        globalMinimum =std::min(globalMinimum,y-errorY);
        globalMaximum = std::max(globalMaximum,y+errorY);
 
        ++validPoints;
      }
    };

  updateRange(axisGraph);
  updateRange(secondGraph);

  if(validPoints == 0)
    return false;

  double ySpan = globalMaximum-globalMinimum;
  ySpan = std::max(ySpan,2.*minimumHalfWidth);
  axisGraph->GetYaxis()->SetRangeUser(globalMinimum-lowerMarginFraction*ySpan,globalMaximum+upperMarginFraction*ySpan); 

  return true;
}


// ==========================================================
// Graph style
// ==========================================================

void StyleSlopeGraph( TGraphErrors* graph, const int color,const int markerStyle)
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
// Main macro
// ==========================================================

void plotTBTSlopeVsIth2(
    const char* inputFileName = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    const int selectedBar = 7,
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1)
{
  gROOT->SetBatch(kTRUE);

  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  TGaxis::SetMaxDigits(7);

  // ========================================================
  // Input file
  // ========================================================
  TFile* inputFile = TFile::Open(inputFileName,"READ");

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr<< "[ERROR] Cannot open input file:\n" << inputFileName << std::endl;
  
    return;
  }

  const double DAC_uA_conversion = 0.313;
  const std::vector<int> thresholds_DAC = {7, 8, 9, 10, 11, 12, 13, 18, 25, 32};
  std::vector<double> thresholds;
  for (const int ith2 : thresholds_DAC)
  {
	  double thr_uA = ith2*DAC_uA_conversion;
	  thresholds.push_back(thr_uA);
  }

  TGraphErrors* graphLeft = new TGraphErrors();
  TGraphErrors* graphRight = new TGraphErrors();

  graphLeft->SetName(Form("g_tbtSlope_vs_ith2_bar%02d_Vov%.2f_energyBin%02d_L",selectedBar,selectedVov,selectedEnergyBin));
  graphRight->SetName(Form("g_tbtSlope_vs_ith2_bar%02d_Vov%.2f_energyBin%02d_R",selectedBar,selectedVov,selectedEnergyBin));
  
  // Requested color convention
  StyleSlopeGraph(graphLeft, kRed+1,20);
  StyleSlopeGraph(graphRight, kBlue+1,21);

  // ========================================================
  // Read fits and fill graphs
  // ========================================================

  std::cout
    << "\n==============================================\n"
    << "TBT-vs-energy slope scan\n"
    << "DUT bar   = " << selectedBar << "\n"
    << "Vov       = " << selectedVov << " V\n"
    << "energyBin = " << selectedEnergyBin << "\n"
    << "==============================================\n";

  for(const int ith2 : thresholds)
  {
    const LinearSlopeResult resultLeft =GetTBTSlopeResult(inputFile,selectedBar,"L",ith2,selectedVov,selectedEnergyBin);
    const LinearSlopeResult resultRight = GetTBTSlopeResult(inputFile,selectedBar,"R",ith2,selectedVov,selectedEnergyBin);

    std::cout << "\nith2 = " << ith2<< " DAC"<< std::endl;

    if(resultLeft.valid)
    {
      const int point = graphLeft->GetN();
      graphLeft->SetPoint(point,ith2*DAC_uA_conversion,(resultLeft.slope)/DAC_uA_conversion);
      graphLeft->SetPointError(point,0.,resultLeft.slopeError);

      std::cout
        << "  L: p1 = "
        << resultLeft.slope
        << " +/- "
        << resultLeft.slopeError
        << " ns/#mu A"
        << std::endl;
    }
    else
    {
      std::cout << "  L: invalid or missing fit" << std::endl;
    }

    if(resultRight.valid)
    {
      const int point = graphRight->GetN();
      graphRight->SetPoint(point,ith2*DAC_uA_conversion,(resultRight.slope)/DAC_uA_conversion);
      graphRight->SetPointError(point,0.,resultRight.slopeError);

      std::cout
        << "  R: p1 = "
        << resultRight.slope
        << " +/- "
        << resultRight.slopeError
        << " ns/#mu A"
        << std::endl;
    }
    else
    {
      std::cout<< "  R: invalid or missing fit"<< std::endl;
    }  
  }

  if(graphLeft->GetN() == 0 && graphRight->GetN() == 0)
  { 
    std::cerr<< "[ERROR] No valid slope points found"<< std::endl;
    delete graphLeft;
    delete graphRight;

    inputFile->Close();
    delete inputFile;

    return;
  }

  // ========================================================
  // X range
  // ========================================================
  const double xMinimum =static_cast<double>(*std::min_element(thresholds.begin(),thresholds.end() ))-1.;
  const double xMaximum =static_cast<double>( *std::max_element(thresholds.begin(),thresholds.end()))+1.;

  // ========================================================
  // Canvas
  // ========================================================
  TCanvas* canvas=new TCanvas( Form("c_tbtSlope_vs_ith2_bar%02d_Vov%.2f_energyBin%02d",selectedBar,selectedVov,selectedEnergyBin),"",900,700);

  canvas->SetGridx();
  canvas->SetGridy();

  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);
  //canvas->SetTopMargin(0.08);

  bool leftDrawnFirst = false;

  if(graphLeft->GetN() > 0)
  {
    graphLeft->SetTitle(";ith2 [#mu A];""TBT vs energy slope p_{1} [ns/#mu A]");
    graphLeft->Draw("APL");
    graphLeft->GetXaxis()->SetLimits(xMinimum,xMaximum);
    graphLeft->GetXaxis()->SetTitleOffset(1.30);
    graphLeft->GetYaxis()->SetTitleOffset(2.00);
    graphLeft->GetXaxis()->CenterTitle();
    graphLeft->GetYaxis()->CenterTitle();
    SetAutomaticYRangeForOverlay(graphLeft,graphRight, 0.02,0.06, 0.001);

    leftDrawnFirst = true;
  }

  if(graphRight->GetN() > 0)
  {
    if(leftDrawnFirst)
    {
      graphRight->Draw("PL SAME");
    }
    else
    {
      graphRight->SetTitle(";i_{th2} [#mu A];""TBT vs energy slope p_{1} [ns/#mu A]");
      graphRight->Draw("APL");
      graphRight->GetXaxis()->SetLimits(xMinimum,xMaximum);
      graphRight->GetXaxis()->SetTitleOffset(1.10);
      graphRight->GetYaxis()->SetTitleOffset(1.40);
      graphRight->GetXaxis()->CenterTitle();
      graphRight->GetYaxis()->CenterTitle();
      SetAutomaticYRangeForOverlay(graphRight,graphLeft,0.15,0.30,0.02);
    }
  }

  canvas->Modified();
  canvas->Update();

  // ========================================================
  // Horizontal line at p1 = 0
  // ========================================================

  TLine* zeroLine =new TLine(xMinimum,0., xMaximum,0.);
  zeroLine->SetLineStyle(2);
  zeroLine->SetLineWidth(2);
  zeroLine->Draw("SAME");

  // ========================================================
  // Legend
  // ========================================================

  TLegend* legend =new TLegend(0.17,0.68,0.38,0.83);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.04);

  if(graphLeft->GetN() > 0)
  {
    legend->AddEntry(graphLeft,"Left side","pl");
  }

  if(graphRight->GetN() > 0)
  {
    legend->AddEntry(graphRight,"Right side","pl");
  }

  legend->Draw();

  // ========================================================
  // Header
  // ========================================================

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(61);
  latex.SetTextSize(0.05);
  latex.DrawLatex(0.13,0.91,"CMS");

  latex.SetTextFont(52);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.22,0.91,"Private work");
 
  latex.SetTextFont(42);
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.76,0.91,"BTL Test Beam");
 
  latex.SetTextSize(0.034);
  latex.DrawLatex(0.17,0.85,Form("DUT Bar %02d - ith2 scan: {7,8,9,10,11,12,13,18,25,32} DAC",selectedBar));
  
  canvas->Modified();
  canvas->Update();

  // ========================================================
  // Save PDF in current working directory
  // ========================================================

  const std::string outputFileName=Form("tbtSlope_vs_ith2_bar%02d_Vov%.2f_energyBin%02d_uA_converted.pdf",selectedBar,selectedVov,selectedEnergyBin);
  canvas->SaveAs(outputFileName.c_str());

  std::cout
    << "\nPDF saved in:\n"
    << gSystem->WorkingDirectory()
    << "/"
    << outputFileName
    << std::endl;

  // ========================================================
  // Cleanup
  // ========================================================

  delete legend;
  delete zeroLine;
  delete canvas;

  delete graphLeft;
  delete graphRight;

  inputFile->Close();
  delete inputFile;
}
