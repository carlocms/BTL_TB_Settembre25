// ============================================================================
// Closure_test_AWC_refined_vs_inv_b.C
//
// Closure test of the channel-by-channel AWC trimming/refinement.
//
// The relation used to build the trimmed AWC values is:
//
//   AWC_i^Trim = <AWC^Raw> + c1 * ( 1/b_i - 1/<b> )
//
// IMPORTANT:
//   1/<b> is used, NOT <1/b>.
//
// Input:
//   AWC_refined_separatedSides.tsv
//
// The macro produces two independent plots:
//   - L channels: AWC_i^Trim vs 1/b_i
//   - R channels: AWC_i^Trim vs 1/b_i
//
// The line drawn on each plot is NOT a new fit. It is the refinement relation
// reconstructed from the parameters stored in the payload:
//
//   y(x) = <AWC^Raw>_side + c1_side * ( x - 1/<b>_side )
//
// with x = 1/b.
//
// Since AWC_i^Trim was built from the same relation, the residuals provide a
// closure test of the payload implementation.
//
// Usage:
//   root -l
//   .L Closure_test_AWC_refined_vs_inv_b.C+
//   plotRefinedAWCvsInvB("/path/to/AWC_refined_separatedSides.tsv");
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
  double meanRawAWCSide = 0.;
  double meanBSide = 0.;
  double storedInvMeanBSide = 0.;
  double c1Side = 0.;
  double c1SideErr = 0.;
};

bool ReadRefinedAWCPayload(const std::string& fileName, std::vector<RefinedAWCPoint>& points)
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

    if(!(parser >> point.bar >> point.side >> point.ith2 >> point.Vov >> point.energyBin >> point.trimmedAWC >> point.rawAWC >> point.rawAWCErr >> point.b >> point.bErr >> point.invB >> point.invBErr >> point.meanRawAWCSide >> point.meanBSide >> point.storedInvMeanBSide >> point.c1Side >> point.c1SideErr)) continue;
    if(point.side != "L" && point.side != "R") continue;
    if(!std::isfinite(point.trimmedAWC) || !std::isfinite(point.b) || !std::isfinite(point.bErr) || !std::isfinite(point.invB) || !std::isfinite(point.invBErr) || !std::isfinite(point.meanRawAWCSide) || !std::isfinite(point.meanBSide) || !std::isfinite(point.c1Side)) continue;
    if(std::abs(point.b) < 1.e-12 || std::abs(point.meanBSide) < 1.e-12) continue;

    points.push_back(point);
  }

  input.close();
  std::sort(points.begin(),points.end(),[](const RefinedAWCPoint& a,const RefinedAWCPoint& b){ if(a.side != b.side) return a.side < b.side; return a.bar < b.bar; });
  return !points.empty();
}

std::vector<RefinedAWCPoint> SelectPoints(const std::vector<RefinedAWCPoint>& inputPoints, const std::string& side, const int firstBar, const int lastBar, const int selectedIth2, const double selectedVov, const int selectedEnergyBin)
{
  std::vector<RefinedAWCPoint> points;

  for(const auto& point : inputPoints)
  {
    if(point.side != side) continue;
    if(point.bar < firstBar || point.bar > lastBar) continue;
    if(point.ith2 != selectedIth2) continue;
    if(std::abs(point.Vov-selectedVov) > 1.e-6) continue;
    if(point.energyBin != selectedEnergyBin) continue;

    points.push_back(point);
  }

  std::sort(points.begin(),points.end(),[](const RefinedAWCPoint& a,const RefinedAWCPoint& b){ return a.bar < b.bar; });
  return points;
}

double EvaluateTrimmedAWC(const double invB, const double meanRawAWC, const double meanB, const double c1)
{
  if(std::abs(meanB) < 1.e-12) return std::numeric_limits<double>::quiet_NaN();
  const double invMeanB = 1./meanB;
  return meanRawAWC + c1*(invB-invMeanB);
}

void WriteClosureTable(const std::vector<RefinedAWCPoint>& points, const std::string& side, const std::string& outputDir, const int selectedIth2)
{
  const std::string fileName = outputDir + Form("/AWC_Trim_vs_invB_closure_%s_th%02d.tsv",side.c_str(),selectedIth2);
  std::ofstream output(fileName);
  output << std::setprecision(12);
  output << "bar\tside\tith2\tVov\tenergyBin\tb\tbErr\tinvB\tinvBErr\tAWCTrim_uA\tAWCExpected_uA\tresidual_uA\tmeanRawAWC_uA\tmeanB\tinvMeanB\tc1\tc1Err\n";

  for(const auto& point : points)
  {
    const double invMeanB = 1./point.meanBSide;
    const double expectedAWC = EvaluateTrimmedAWC(point.invB,point.meanRawAWCSide,point.meanBSide,point.c1Side);
    const double residual = point.trimmedAWC-expectedAWC;
    output << point.bar << '\t' << point.side << '\t' << point.ith2 << '\t' << point.Vov << '\t' << point.energyBin << '\t' << point.b << '\t' << point.bErr << '\t' << point.invB << '\t' << point.invBErr << '\t' << point.trimmedAWC << '\t' << expectedAWC << '\t' << residual << '\t' << point.meanRawAWCSide << '\t' << point.meanBSide << '\t' << invMeanB << '\t' << point.c1Side << '\t' << point.c1SideErr << '\n';
  }

  output.close();
}

void DrawSide(const std::vector<RefinedAWCPoint>& points, const std::string& side, const int selectedIth2, const double selectedVov, const int selectedEnergyBin, const std::string& outputDir)
{
  if(points.empty()) { std::cerr << "[WARNING] No points found for side " << side << std::endl; return; }

  const double meanRawAWC = points.front().meanRawAWCSide;
  const double meanB = points.front().meanBSide;
  const double invMeanB = 1./meanB;
  const double c1 = points.front().c1Side;
  const double c1Err = points.front().c1SideErr;

  const double storedInvMeanB = points.front().storedInvMeanBSide;
  const double invMeanBDifference = storedInvMeanB-invMeanB;

  if(std::abs(invMeanBDifference) > 1.e-9*std::max(1.,std::abs(invMeanB))) std::cerr << "[WARNING] Payload invMeanB differs from 1/<b> for side " << side << ": stored = " << storedInvMeanB << ", recomputed = " << invMeanB << std::endl;

  for(const auto& point : points)
  {
    if(std::abs(point.meanRawAWCSide-meanRawAWC) > 1.e-9 || std::abs(point.meanBSide-meanB) > 1.e-12 || std::abs(point.c1Side-c1) > 1.e-12) std::cerr << "[WARNING] Non-common refinement parameters found for side " << side << ", bar " << point.bar << std::endl;
  }

  TGraphErrors* graph = new TGraphErrors();
  graph->SetName(Form("g_AWCTrim_vs_invB_%s_th%02d",side.c_str(),selectedIth2));

  double xMinData = std::numeric_limits<double>::max();
  double xMaxData = -std::numeric_limits<double>::max();
  double yMinData = std::numeric_limits<double>::max();
  double yMaxData = -std::numeric_limits<double>::max();
  double residualSum = 0.;
  double residual2Sum = 0.;
  double maxAbsResidual = 0.;

  int iPoint = 0;

  for(const auto& point : points)
  {
    const double expectedAWC = EvaluateTrimmedAWC(point.invB,meanRawAWC,meanB,c1);
    const double residual = point.trimmedAWC-expectedAWC;

    graph->SetPoint(iPoint,point.invB,point.trimmedAWC);
    graph->SetPointError(iPoint,point.invBErr,0.);

    xMinData = std::min(xMinData,point.invB-point.invBErr);
    xMaxData = std::max(xMaxData,point.invB+point.invBErr);
    yMinData = std::min(yMinData,point.trimmedAWC);
    yMaxData = std::max(yMaxData,point.trimmedAWC);
    residualSum += residual;
    residual2Sum += residual*residual;
    maxAbsResidual = std::max(maxAbsResidual,std::abs(residual));

    ++iPoint;
  }

  const int nPoints = graph->GetN();
  if(nPoints <= 0) { delete graph; return; }

  const double residualMean = residualSum/static_cast<double>(nPoints);
  const double residualRMS = std::sqrt(std::max(0.,residual2Sum/static_cast<double>(nPoints)-residualMean*residualMean));

  double xWidth = xMaxData-xMinData;
  if(!(xWidth > 0.)) xWidth = std::max(1.e-6,0.10*std::abs(xMinData));

  const double xMin = xMinData-0.15*xWidth;
  const double xMax = xMaxData+0.15*xWidth;

  const double lineY1 = EvaluateTrimmedAWC(xMin,meanRawAWC,meanB,c1);
  const double lineY2 = EvaluateTrimmedAWC(xMax,meanRawAWC,meanB,c1);
  yMinData = std::min(yMinData,std::min(lineY1,lineY2));
  yMaxData = std::max(yMaxData,std::max(lineY1,lineY2));

  double yWidth = yMaxData-yMinData;
  if(!(yWidth > 0.)) yWidth = 5.;

  const double yMin = yMinData-0.25*yWidth;
  const double yMax = yMaxData+0.35*yWidth;

  TF1* refinementLine = new TF1(Form("f_AWCTrim_vs_invB_%s_th%02d",side.c_str(),selectedIth2),"[0]+[1]*(x-[2])",xMin,xMax);
  refinementLine->SetParameter(0,meanRawAWC);
  refinementLine->SetParameter(1,c1);
  refinementLine->SetParameter(2,invMeanB);

  if(side == "L")
  {
    graph->SetMarkerColor(kBlue+1);
    graph->SetLineColor(kBlue+1);
    refinementLine->SetLineColor(kBlue+2);
  }
  else
  {
    graph->SetMarkerColor(kRed+1);
    graph->SetLineColor(kRed+1);
    refinementLine->SetLineColor(kRed+2);
  }

  graph->SetMarkerStyle(20);
  graph->SetMarkerSize(1.3);
  graph->SetLineWidth(2);
  refinementLine->SetLineWidth(3);
  refinementLine->SetLineStyle(2);

  TCanvas* canvas = new TCanvas(Form("c_AWCTrim_vs_invB_%s_th%02d_Vov%.2f_energyBin%02d",side.c_str(),selectedIth2,selectedVov,selectedEnergyBin),"",800,700);
  canvas->SetLeftMargin(0.14);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.13);
  canvas->SetTopMargin(0.10);
  canvas->SetGridx();
  canvas->SetGridy();

  graph->SetTitle(";1/b [(ns #upoint ADC)/#muA];AWC_{i}^{Trim} [#muA]");
  graph->GetXaxis()->SetLimits(xMin,xMax);
  graph->SetMinimum(yMin);
  graph->SetMaximum(yMax);
  graph->GetXaxis()->SetTitleSize(0.05);
  graph->GetYaxis()->SetTitleSize(0.05);
  graph->Draw("AP");
  refinementLine->Draw("SAME");

  TLatex barLabel;
  barLabel.SetTextSize(0.027);
  barLabel.SetTextAlign(20);

  const double labelOffset = 0.018*yWidth;
  for(const auto& point : points) barLabel.DrawLatex(point.invB,point.trimmedAWC+labelOffset,Form("%02d",point.bar));

  TLegend* legend = new TLegend(0.6,0.8,0.92,0.87);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.033);
  legend->AddEntry(graph,Form("AWC_{i}^{Trim}, side %s",side.c_str()),"pe");
  //legend->AddEntry(refinementLine,"#LT AWC^{Raw} #GT + c_{1}(1/b - 1/#LT b #GT)","l");
  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextFont(62);
  latex.SetTextSize(0.045);
  latex.DrawLatex(0.16,0.93,Form("i_{th2} = %d DAC | V_{ov} = %.2f V | Side %s",selectedIth2,selectedVov,side.c_str()));

  latex.SetTextFont(42);
  latex.SetTextSize(0.033);
  latex.DrawLatex(0.16,0.845,Form("#LT AWC^{Raw} #GT + c_{1}(1/b - 1/#LT b #GT)"));
  //latex.DrawLatex(0.16,0.755,Form("N = %d channels",nPoints));
  latex.DrawLatex(0.16,0.785,Form("#LT AWC^{Raw} #GT = %.3f #muA",meanRawAWC));
  latex.DrawLatex(0.16,0.735,Form("1/#LT b #GT = %.4g (ns #upoint ADC)/#muA",invMeanB));
  latex.DrawLatex(0.16,0.685,Form("c_{1} = %.4g #pm %.3g",c1,c1Err));
  //latex.DrawLatex(0.16,0.615,Form("Closure RMS = %.3g #muA",residualRMS));

  canvas->SaveAs(Form("%s/%s.png",outputDir.c_str(),canvas->GetName()));
  canvas->SaveAs(Form("%s/%s.pdf",outputDir.c_str(),canvas->GetName()));

  WriteClosureTable(points,side,outputDir,selectedIth2);

  std::cout << "\n---------------- Side " << side << " ----------------" << std::endl;
  std::cout << "N channels              = " << nPoints << std::endl;
  std::cout << "<AWC^Raw>_side          = " << meanRawAWC << " uA" << std::endl;
  std::cout << "<b>_side                = " << meanB << " uA/(ns ADC)" << std::endl;
  std::cout << "1/<b>_side              = " << invMeanB << " (ns ADC)/uA" << std::endl;
  std::cout << "stored invMeanB_side    = " << storedInvMeanB << " (ns ADC)/uA" << std::endl;
  std::cout << "stored - recomputed     = " << invMeanBDifference << " (ns ADC)/uA" << std::endl;
  std::cout << "c1_side                 = " << c1 << " +/- " << c1Err << std::endl;
  std::cout << "closure residual mean   = " << residualMean << " uA" << std::endl;
  std::cout << "closure residual RMS    = " << residualRMS << " uA" << std::endl;
  std::cout << "max |closure residual|  = " << maxAbsResidual << " uA" << std::endl;

  delete legend;
  delete refinementLine;
  delete graph;
  delete canvas;
}

void plotRefinedAWCvsInvB(const char* refinedPayloadFileName)
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  // Hard-coded selection.
  const int selectedIth2 = 32;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;
  const int firstBar = 3;
  const int lastBar = 12;

  const std::string outputDir = "/eos/user/c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/AWC_refinement_closure";
  gSystem->mkdir(outputDir.c_str(),true);

  std::vector<RefinedAWCPoint> allPoints;
  const bool loaded = ReadRefinedAWCPayload(refinedPayloadFileName,allPoints);

  if(!loaded) { std::cerr << "[ERROR] No valid rows loaded from:\n" << refinedPayloadFileName << std::endl; return; }

  const auto pointsL = SelectPoints(allPoints,"L",firstBar,lastBar,selectedIth2,selectedVov,selectedEnergyBin);
  const auto pointsR = SelectPoints(allPoints,"R",firstBar,lastBar,selectedIth2,selectedVov,selectedEnergyBin);

  std::cout << "\n============================================================" << std::endl;
  std::cout << "AWC Trim vs 1/b closure study" << std::endl;
  std::cout << "Relation: AWC_i^Trim = <AWC^Raw> + c1*(1/b_i - 1/<b>)" << std::endl;
  std::cout << "ith2 = " << selectedIth2 << " DAC, Vov = " << selectedVov << " V, energyBin = " << selectedEnergyBin << std::endl;
  std::cout << "bars = [" << firstBar << "," << lastBar << "], N_L = " << pointsL.size() << ", N_R = " << pointsR.size() << std::endl;
  std::cout << "============================================================\n" << std::endl;

  DrawSide(pointsL,"L",selectedIth2,selectedVov,selectedEnergyBin,outputDir);
  DrawSide(pointsR,"R",selectedIth2,selectedVov,selectedEnergyBin,outputDir);

  std::cout << "\nPlots saved in:\n" << outputDir << std::endl;
}
