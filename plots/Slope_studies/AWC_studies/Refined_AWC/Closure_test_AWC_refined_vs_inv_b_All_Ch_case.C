// ============================================================================
// Closure_test_AWC_refined_vs_inv_b_allChannels.C
//
// Closure test of the ALL-CHANNEL AWC trimming/refinement.
//
// Relation used:
//
//   AWC_i^Trim = <AWC^Raw>_all + c1_all * ( 1/b_i - 1/<b>_all )
//
// IMPORTANT:
//   the centering term is 1/<b>_all, NOT <1/b>_all.
//
// Input:
//   AWC_refined_allChannels.tsv
//
// All selected L and R channels are shown in the same canvas.
// L and R are drawn with different markers/colors, while the refinement line
// is common to all channels.
//
// Usage:
//   root -l
//   .L Closure_test_AWC_refined_vs_inv_b_allChannels.C+
//   plotRefinedAWCvsInvB_AllChannels("/path/to/AWC_refined_allChannels.tsv");
//
// ============================================================================

#include <TCanvas.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

struct RefinedAWCPoint
{
  int bar = -1;
  std::string side;
  int ith2 = -1;
  double Vov = 0.;
  int energyBin = -1;
  double trimmedAWC = 0.;
  double rawAWC = 0.;
  double rawAWCErr = 0.;
  double b = 0.;
  double bErr = 0.;
  double invB = 0.;
  double invBErr = 0.;
  double meanRawAWCAll = 0.;
  double meanBAll = 0.;
  double storedInvMeanBAll = 0.;
  double c1All = 0.;
  double c1AllErr = 0.;
};

bool ReadRefinedAWCPayloadAll(const std::string& fileName, std::vector<RefinedAWCPoint>& points)
{
  points.clear();
  std::ifstream input(fileName);
  if(!input.is_open()) { std::cerr << "[ERROR] Cannot open refined AWC payload:\n" << fileName << std::endl; return false; }

  std::string line;
  while(std::getline(input,line))
  {
    if(line.empty() || line[0] == '#') continue;

    std::istringstream parser(line);
    RefinedAWCPoint point;

    if(!(parser >> point.bar >> point.side >> point.ith2 >> point.Vov >> point.energyBin >> point.trimmedAWC >> point.rawAWC >> point.rawAWCErr >> point.b >> point.bErr >> point.invB >> point.invBErr >> point.meanRawAWCAll >> point.meanBAll >> point.storedInvMeanBAll >> point.c1All >> point.c1AllErr)) continue;
    if(point.side != "L" && point.side != "R") continue;
    if(!std::isfinite(point.trimmedAWC) || !std::isfinite(point.b) || !std::isfinite(point.bErr) || !std::isfinite(point.invB) || !std::isfinite(point.invBErr) || !std::isfinite(point.meanRawAWCAll) || !std::isfinite(point.meanBAll) || !std::isfinite(point.c1All)) continue;
    if(std::abs(point.b) < 1.e-12 || std::abs(point.meanBAll) < 1.e-12) continue;

    points.push_back(point);
  }

  input.close();
  std::sort(points.begin(),points.end(),[](const RefinedAWCPoint& a,const RefinedAWCPoint& b){ if(a.bar != b.bar) return a.bar < b.bar; return a.side < b.side; });
  return !points.empty();
}

std::vector<RefinedAWCPoint> SelectPointsAll(const std::vector<RefinedAWCPoint>& inputPoints, const int firstBar, const int lastBar, const int selectedIth2, const double selectedVov, const int selectedEnergyBin)
{
  std::vector<RefinedAWCPoint> points;

  for(const auto& point : inputPoints)
  {
    if(point.bar < firstBar || point.bar > lastBar) continue;
    if(point.ith2 != selectedIth2) continue;
    if(std::abs(point.Vov-selectedVov) > 1.e-6) continue;
    if(point.energyBin != selectedEnergyBin) continue;
    points.push_back(point);
  }

  std::sort(points.begin(),points.end(),[](const RefinedAWCPoint& a,const RefinedAWCPoint& b){ if(a.bar != b.bar) return a.bar < b.bar; return a.side < b.side; });
  return points;
}

double EvaluateTrimmedAWCAll(const double invB, const double meanRawAWC, const double meanB, const double c1)
{
  if(std::abs(meanB) < 1.e-12) return std::numeric_limits<double>::quiet_NaN();
  return meanRawAWC + c1*(invB-1./meanB);
}

void WriteClosureTableAll(const std::vector<RefinedAWCPoint>& points, const std::string& outputDir, const int selectedIth2)
{
  const std::string fileName = outputDir + Form("/AWC_Trim_vs_invB_closure_allChannels_th%02d.tsv",selectedIth2);
  std::ofstream output(fileName);
  output << std::setprecision(12);
  output << "bar\tside\tith2\tVov\tenergyBin\tb\tbErr\tinvB\tinvBErr\tAWCTrim_uA\tAWCExpected_uA\tresidual_uA\tmeanRawAWCAll_uA\tmeanBAll\tinvMeanBAll\tc1All\tc1AllErr\n";

  for(const auto& point : points)
  {
    const double invMeanB = 1./point.meanBAll;
    const double expectedAWC = EvaluateTrimmedAWCAll(point.invB,point.meanRawAWCAll,point.meanBAll,point.c1All);
    const double residual = point.trimmedAWC-expectedAWC;
    output << point.bar << '\t' << point.side << '\t' << point.ith2 << '\t' << point.Vov << '\t' << point.energyBin << '\t' << point.b << '\t' << point.bErr << '\t' << point.invB << '\t' << point.invBErr << '\t' << point.trimmedAWC << '\t' << expectedAWC << '\t' << residual << '\t' << point.meanRawAWCAll << '\t' << point.meanBAll << '\t' << invMeanB << '\t' << point.c1All << '\t' << point.c1AllErr << '\n';
  }

  output.close();
}

void DrawAllChannels(const std::vector<RefinedAWCPoint>& points, const int selectedIth2, const double selectedVov, const int selectedEnergyBin, const std::string& outputDir)
{
  if(points.empty()) { std::cerr << "[WARNING] No selected points found." << std::endl; return; }

  const double meanRawAWC = points.front().meanRawAWCAll;
  const double meanB = points.front().meanBAll;
  const double invMeanB = 1./meanB;
  const double storedInvMeanB = points.front().storedInvMeanBAll;
  const double c1 = points.front().c1All;
  const double c1Err = points.front().c1AllErr;

  if(std::abs(storedInvMeanB-invMeanB) > 1.e-9*std::max(1.,std::abs(invMeanB))) std::cerr << "[WARNING] Payload invMeanB differs from 1/<b>: stored = " << storedInvMeanB << ", recomputed = " << invMeanB << std::endl;

  for(const auto& point : points)
  {
    if(std::abs(point.meanRawAWCAll-meanRawAWC) > 1.e-9 || std::abs(point.meanBAll-meanB) > 1.e-12 || std::abs(point.c1All-c1) > 1.e-12) std::cerr << "[WARNING] Non-common all-channel refinement parameters found for bar " << point.bar << " side " << point.side << std::endl;
  }

  TGraphErrors* graphL = new TGraphErrors();
  TGraphErrors* graphR = new TGraphErrors();
  graphL->SetName(Form("g_AWCTrim_vs_invB_all_L_th%02d",selectedIth2));
  graphR->SetName(Form("g_AWCTrim_vs_invB_all_R_th%02d",selectedIth2));

  double xMinData = std::numeric_limits<double>::max();
  double xMaxData = -std::numeric_limits<double>::max();
  double yMinData = std::numeric_limits<double>::max();
  double yMaxData = -std::numeric_limits<double>::max();
  double residualSum = 0.;
  double residual2Sum = 0.;
  double maxAbsResidual = 0.;
  int iL = 0;
  int iR = 0;

  for(const auto& point : points)
  {
    const double expectedAWC = EvaluateTrimmedAWCAll(point.invB,meanRawAWC,meanB,c1);
    const double residual = point.trimmedAWC-expectedAWC;

    if(point.side == "L") { graphL->SetPoint(iL,point.invB,point.trimmedAWC); graphL->SetPointError(iL,point.invBErr,0.); ++iL; }
    if(point.side == "R") { graphR->SetPoint(iR,point.invB,point.trimmedAWC); graphR->SetPointError(iR,point.invBErr,0.); ++iR; }

    xMinData = std::min(xMinData,point.invB-point.invBErr);
    xMaxData = std::max(xMaxData,point.invB+point.invBErr);
    yMinData = std::min(yMinData,point.trimmedAWC);
    yMaxData = std::max(yMaxData,point.trimmedAWC);
    residualSum += residual;
    residual2Sum += residual*residual;
    maxAbsResidual = std::max(maxAbsResidual,std::abs(residual));
  }

  const int nPoints = static_cast<int>(points.size());
  const double residualMean = residualSum/static_cast<double>(nPoints);
  const double residualRMS = std::sqrt(std::max(0.,residual2Sum/static_cast<double>(nPoints)-residualMean*residualMean));

  double xWidth = xMaxData-xMinData;
  if(!(xWidth > 0.)) xWidth = std::max(1.e-6,0.10*std::abs(xMinData));

  const double xMin = xMinData-0.15*xWidth;
  const double xMax = xMaxData+0.15*xWidth;

  const double lineY1 = EvaluateTrimmedAWCAll(xMin,meanRawAWC,meanB,c1);
  const double lineY2 = EvaluateTrimmedAWCAll(xMax,meanRawAWC,meanB,c1);
  yMinData = std::min(yMinData,std::min(lineY1,lineY2));
  yMaxData = std::max(yMaxData,std::max(lineY1,lineY2));

  double yWidth = yMaxData-yMinData;
  if(!(yWidth > 0.)) yWidth = 5.;

  const double yMin = yMinData-0.25*yWidth;
  const double yMax = yMaxData+0.35*yWidth;

  TF1* refinementLine = new TF1(Form("f_AWCTrim_vs_invB_all_th%02d",selectedIth2),"[0]+[1]*(x-[2])",xMin,xMax);
  refinementLine->SetParameter(0,meanRawAWC);
  refinementLine->SetParameter(1,c1);
  refinementLine->SetParameter(2,invMeanB);
  refinementLine->SetLineColor(kBlack);
  refinementLine->SetLineWidth(3);
  refinementLine->SetLineStyle(2);

  graphL->SetMarkerColor(kBlue+1);
  graphL->SetLineColor(kBlue+1);
  graphL->SetMarkerStyle(20);
  graphL->SetMarkerSize(1.25);
  graphL->SetLineWidth(2);

  graphR->SetMarkerColor(kRed+1);
  graphR->SetLineColor(kRed+1);
  graphR->SetMarkerStyle(21);
  graphR->SetMarkerSize(1.20);
  graphR->SetLineWidth(2);

  TCanvas* canvas = new TCanvas(Form("c_AWCTrim_vs_invB_allChannels_th%02d_Vov%.2f_energyBin%02d",selectedIth2,selectedVov,selectedEnergyBin),"",850,700);
  canvas->SetLeftMargin(0.14);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.13);
  canvas->SetTopMargin(0.10);
  canvas->SetGridx();
  canvas->SetGridy();

  graphL->SetTitle(";1/b [(ns #upoint ADC)/#muA];AWC_{i}^{Trim} [#muA]");
  graphL->GetXaxis()->SetLimits(xMin,xMax);
  graphL->SetMinimum(yMin);
  graphL->SetMaximum(yMax);
  graphL->Draw("AP");
  graphR->Draw("P SAME");
  refinementLine->Draw("SAME");

  TLatex barLabel;
  barLabel.SetTextSize(0.024);
  barLabel.SetTextAlign(25);
  const double labelOffset = 0.018*yWidth;

  for(const auto& point : points)
  {
    const char* label = point.side == "L" ? Form("%02dL",point.bar) : Form("%02dR",point.bar);
    barLabel.DrawLatex(point.invB,point.trimmedAWC+labelOffset,label);
  }

  TLegend* legend = new TLegend(0.54,0.7,0.92,0.85);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.031);
  legend->AddEntry(graphL,"AWC_{i}^{Trim}, L channels","pe");
  legend->AddEntry(graphR,"AWC_{i}^{Trim}, R channels","pe");
  legend->AddEntry(refinementLine,"#LT AWC^{Raw} #GT_{all} + c_{1}^{all}(1/b - 1/#LT b #GT_{all})","l");
  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextFont(62);
  latex.SetTextSize(0.048);
  latex.DrawLatex(0.16,0.93,Form("All channels | i_{th2} = %d DAC   |   V_{ov} = %.2f V",selectedIth2,selectedVov));

  latex.SetTextFont(42);
  latex.SetTextSize(0.032);
  //latex.DrawLatex(0.16,0.845,Form("i_{th2} = %d DAC   |   V_{ov} = %.2f V",selectedIth2,selectedVov));
  //latex.DrawLatex(0.16,0.795,Form("N = %d channels",nPoints));
  latex.DrawLatex(0.16,0.820,Form("#LT AWC^{Raw} #GT_{all} = %.3f #muA",meanRawAWC));
  latex.DrawLatex(0.16,0.770,Form("1/#LT b #GT_{all} = %.4g (ns #upoint ADC)/#muA",invMeanB));
  latex.DrawLatex(0.16,0.720,Form("c_{1}^{all} = %.4g #pm %.3g",c1,c1Err));
  //latex.DrawLatex(0.16,0.615,Form("Closure RMS = %.3g #muA",residualRMS));

  canvas->SaveAs(Form("%s/%s.png",outputDir.c_str(),canvas->GetName()));
  canvas->SaveAs(Form("%s/%s.pdf",outputDir.c_str(),canvas->GetName()));

  WriteClosureTableAll(points,outputDir,selectedIth2);

  std::cout << "\n---------------- All channels ----------------" << std::endl;
  std::cout << "N channels              = " << nPoints << std::endl;
  std::cout << "<AWC^Raw>_all           = " << meanRawAWC << " uA" << std::endl;
  std::cout << "<b>_all                 = " << meanB << " uA/(ns ADC)" << std::endl;
  std::cout << "1/<b>_all               = " << invMeanB << " (ns ADC)/uA" << std::endl;
  std::cout << "stored invMeanB_all     = " << storedInvMeanB << " (ns ADC)/uA" << std::endl;
  std::cout << "stored - recomputed     = " << storedInvMeanB-invMeanB << " (ns ADC)/uA" << std::endl;
  std::cout << "c1_all                  = " << c1 << " +/- " << c1Err << std::endl;
  std::cout << "closure residual mean   = " << residualMean << " uA" << std::endl;
  std::cout << "closure residual RMS    = " << residualRMS << " uA" << std::endl;
  std::cout << "max |closure residual|  = " << maxAbsResidual << " uA" << std::endl;

  delete legend;
  delete refinementLine;
  delete graphL;
  delete graphR;
  delete canvas;
}

void plotRefinedAWCvsInvB_AllChannels(const char* refinedPayloadFileName)
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  const int selectedIth2 = 32;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;
  const int firstBar = 3;
  const int lastBar = 12;

  const std::string outputDir = "/eos/user/c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/AWC_refinement_closure";
  gSystem->mkdir(outputDir.c_str(),true);

  std::vector<RefinedAWCPoint> allPoints;
  const bool loaded = ReadRefinedAWCPayloadAll(refinedPayloadFileName,allPoints);
  if(!loaded) { std::cerr << "[ERROR] No valid rows loaded from:\n" << refinedPayloadFileName << std::endl; return; }

  const auto points = SelectPointsAll(allPoints,firstBar,lastBar,selectedIth2,selectedVov,selectedEnergyBin);

  std::cout << "\n============================================================" << std::endl;
  std::cout << "AWC Trim vs 1/b closure study - ALL CHANNEL refinement" << std::endl;
  std::cout << "Relation: AWC_i^Trim = <AWC^Raw>_all + c1_all*(1/b_i - 1/<b>_all)" << std::endl;
  std::cout << "ith2 = " << selectedIth2 << " DAC, Vov = " << selectedVov << " V, energyBin = " << selectedEnergyBin << std::endl;
  std::cout << "bars = [" << firstBar << "," << lastBar << "], N = " << points.size() << std::endl;
  std::cout << "============================================================\n" << std::endl;

  DrawAllChannels(points,selectedIth2,selectedVov,selectedEnergyBin,outputDir);
  std::cout << "\nPlots saved in:\n" << outputDir << std::endl;
}

