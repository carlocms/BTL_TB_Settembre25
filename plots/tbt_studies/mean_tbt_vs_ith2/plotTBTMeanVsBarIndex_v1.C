#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TObject.h>
#include <TAxis.h>
#include <TString.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <iomanip>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <vector>


// ==========================================================
// Structure containing Gaussian fit results
// ==========================================================

struct GaussianResult
{
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  bool valid = false;
};


// ==========================================================
// Read Gaussian fit
// ==========================================================

GaussianResult GetGaussianResult(
  TFile* inputFile,
  const int bar,
  const std::string& side,
  const int ith2,
  const double Vov,
  const int energyBin)
{
  GaussianResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
    return result;

  const std::string functionName =
    Form(
      "f_h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
      side.c_str(),
      bar,
      Vov,
      ith2,
      energyBin
    );

  /*
   * TFile::Get automatically retrieves the most recent
   * ROOT cycle when no explicit cycle is specified.
   */
  TF1* fit =
    dynamic_cast<TF1*>(
      inputFile->Get(functionName.c_str())
    );

  if(fit == nullptr)
  {
    std::cerr
      << "[WARNING] Fit not found: "
      << functionName
      << std::endl;

    return result;
  }

  result.mean       = fit->GetParameter(1);
  result.meanError  = fit->GetParError(1);
  result.sigma      = std::abs(fit->GetParameter(2));
  result.sigmaError = fit->GetParError(2);

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    result.meanError >= 0.;

  return result;
}


// ==========================================================
// Automatically determine common y range for all graphs
// ==========================================================

bool SetAutomaticYRangeForGraphs(
  TGraphErrors* axisGraph,
  const std::vector<TGraphErrors*>& graphs,
  const double marginFraction = 0.15,
  const double minimumHalfWidth = 0.02)
{
  if(axisGraph == nullptr)
    return false;

  double globalMinimum =
    std::numeric_limits<double>::max();

  double globalMaximum =
    -std::numeric_limits<double>::max();

  int numberOfValidPoints = 0;

  for(const TGraphErrors* graph : graphs)
  {
    if(graph == nullptr)
      continue;

    for(int point = 0; point < graph->GetN(); ++point)
    {
      double x = 0.;
      double y = 0.;

      graph->GetPoint(point,x,y);

      const double errorY =
        std::abs(graph->GetErrorY(point));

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

      ++numberOfValidPoints;
    }
  }

  if(numberOfValidPoints == 0)
    return false;
/*
  const double center = 0.5*(globalMinimum+globalMaximum);
  double halfWidth = 0.5*(globalMaximum-globalMinimum);
  halfWidth =std::max(halfWidth, minimumHalfWidth);
  halfWidth *=1.+marginFraction;
  axisGraph->GetYaxis()->SetRangeUser(center-halfWidth,center+halfWidth );
*/
  double ySpan =
  globalMaximum-globalMinimum;

ySpan =
  std::max(
    ySpan,
    2.*minimumHalfWidth
  );

const double lowerMarginFraction = 0.10;
const double upperMarginFraction = 0.40;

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
// Automatically determine y range for a single graph
// ==========================================================

bool SetAutomaticYRange(
  TGraphErrors* graph,
  const double marginFraction = 0.20,
  const double minimumHalfWidth = 0.02)
{
  if(graph == nullptr || graph->GetN() == 0)
    return false;

  double yMinimum = std::numeric_limits<double>::max();
  double yMaximum = -std::numeric_limits<double>::max();
  int numberOfValidPoints = 0;

  for(int point = 0; point < graph->GetN(); ++point)
  {
    double x = 0.;
    double y = 0.;
    graph->GetPoint(point,x,y);

    const double errorY = std::abs(graph->GetErrorY(point));

    if(!std::isfinite(y) || !std::isfinite(errorY))
      continue;

    yMinimum = std::min(yMinimum,y-errorY);
    yMaximum = std::max(yMaximum,y+errorY);
    ++numberOfValidPoints;
  }

  if(numberOfValidPoints == 0)
    return false;

  double halfWidth = 0.5*(yMaximum-yMinimum);
  halfWidth = std::max(halfWidth,minimumHalfWidth);

  const double center = 0.5*(yMaximum+yMinimum);
  halfWidth *= 1.+marginFraction;

  graph->GetYaxis()->SetRangeUser(
    center-halfWidth,
    center+halfWidth
  );

  return true;
}


// ==========================================================
// Find first non-empty graph
// ==========================================================

TGraphErrors* GetFirstNonEmptyGraph(const std::vector<TGraphErrors*>& graphs)
{
  for(TGraphErrors* graph : graphs)
  {
    if(graph != nullptr && graph->GetN() > 0)
      return graph;
  }

  return nullptr;
}


// ==========================================================
// Graph style
// ==========================================================

void StyleThresholdGraph(TGraphErrors* graph,const int graphIndex)
{
  if(graph == nullptr)
    return;

  /*
   * ROOT standard color sequence.
   * The integer values are ROOT color indices.
   */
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

  static const std::vector<int> markerStyles ={20, 21,22,23,24,25,26,27,28,30};
  const int styleIndex =graphIndex % static_cast<int>(colors.size());
  graph->SetLineColor(colors.at(styleIndex));
  graph->SetMarkerColor(colors.at(styleIndex));
  graph->SetMarkerStyle(markerStyles.at(styleIndex));
  graph->SetMarkerSize(0.9);
  graph->SetLineWidth(2);
}


// ==========================================================
// Draw one family of graphs
// ==========================================================

void DrawThresholdGraphs(
  const std::vector<TGraphErrors*>& graphs,
  const std::vector<int>& thresholds,
  const std::string& canvasName,
  const std::string& yAxisTitle,
  const std::string& outputFileName,
  const double minimumHalfWidth)
{
  TGraphErrors* firstGraph =
    GetFirstNonEmptyGraph(graphs);

  if(firstGraph == nullptr)
  {
    std::cerr
      << "[WARNING] No valid graphs available for "
      << canvasName
      << std::endl;

    return;
  }

  TCanvas* canvas =new TCanvas(canvasName.c_str(),"",1000,750);
  canvas->SetGridx();
  canvas->SetGridy();
  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);

  bool firstGraphDrawn = false;

  for(TGraphErrors* graph : graphs)
  {
    if(graph == nullptr || graph->GetN() == 0)
      continue;

    if(!firstGraphDrawn)
    {
      graph->SetTitle( Form(";DUT bar index;%s",yAxisTitle.c_str()));
      graph->Draw("APL");

      graph->GetXaxis()->SetLimits(-0.5,15.5);
      graph->GetXaxis()->SetNdivisions(16);
      graph->GetXaxis()->CenterTitle();
      graph->GetYaxis()->CenterTitle();

      graph->GetXaxis()->SetTitleOffset(1.1);
      graph->GetYaxis()->SetTitleOffset(1.35);

      SetAutomaticYRangeForGraphs(graph,graphs,0.15,minimumHalfWidth);
      firstGraphDrawn = true;
    }
    else
    {
      graph->Draw("PL SAME");
    }
  }

  TLegend* legend =new TLegend(0.15,0.68,0.54,0.88);

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.032);
  legend->SetNColumns(2);

  for(std::size_t index = 0;index < graphs.size();++index)
  {
    if(graphs.at(index) == nullptr ||graphs.at(index)->GetN() == 0)
    {
      continue;
    }

    legend->AddEntry(graphs.at(index), Form("ith2 = %d DAC",thresholds.at(index)),"PL");
  }

  legend->Draw();



  //--------------------------------------------------------------
  // Header labels
  //--------------------------------------------------------------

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
  latex.DrawLatex(0.77,0.91,"BTL Test Beam");

  //--------------------------------------------------------------
  // TAC ID information
  //--------------------------------------------------------------
  //latex.SetTextFont(42);
  //latex.SetTextSize(0.035);
  //latex.DrawLatex(0.18,0.88,Form("DUT module - Bar %02d",selectedBar));



  canvas->Modified();
  canvas->Update();

  canvas->SaveAs(outputFileName.c_str());

  delete legend;
  delete canvas;
}


// ==========================================================
// Main function
// ==========================================================

void plotTBTMeanVsBarIndex(const std::string& inputFileName,const double selectedVov = 3.00,const int selectedEnergyBin = 1, const std::string& outputDirectory = ".")
{
  gROOT->SetBatch(kTRUE);
  TFile* inputFile = TFile::Open(inputFileName.c_str(), "READ");

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input file: "<< inputFileName<< std::endl;
    return;
  }

  if(gSystem->AccessPathName(outputDirectory.c_str()))
  {
    const int returnCode = gSystem->mkdir(outputDirectory.c_str(), true );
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

  const std::vector<int> thresholds ={7, 8, 9,10,11,12, 13,18,25,32};
  const int firstBar = 0;
  const int lastBar = 15;

  std::vector<TGraphErrors*> graphsLeft;
  std::vector<TGraphErrors*> graphsRight;
  std::vector<TGraphErrors*> graphsDifference;

  graphsLeft.reserve(thresholds.size());
  graphsRight.reserve(thresholds.size());
  graphsDifference.reserve(thresholds.size());


  // ========================================================
  // Create one graph for each ith2 value
  // ========================================================

  for(std::size_t thresholdIndex = 0;thresholdIndex < thresholds.size(); ++thresholdIndex)
  {
    const int ith2 = thresholds.at(thresholdIndex);
    TGraphErrors* graphLeft = new TGraphErrors();
    TGraphErrors* graphRight = new TGraphErrors();
    TGraphErrors* graphDifference = new TGraphErrors();

    graphLeft->SetName(Form("g_tbtMean_L_vs_bar_th%02d",ith2 ) );
    graphRight->SetName(Form("g_tbtMean_R_vs_bar_th%02d",ith2 ));
    graphDifference->SetName(Form("g_tbtMeanDifference_LR_vs_bar_th%02d",ith2 ));

    StyleThresholdGraph(graphLeft,thresholdIndex);
    StyleThresholdGraph(graphRight,thresholdIndex);
    StyleThresholdGraph(graphDifference,thresholdIndex);

    // ======================================================
    // Loop over DUT bars
    // ======================================================

    for(int bar = firstBar;
        bar <= lastBar;
        ++bar)
    {
      const GaussianResult resultLeft = GetGaussianResult(inputFile,bar,"L",ith2,selectedVov,selectedEnergyBin);
      const GaussianResult resultRight = GetGaussianResult(inputFile, bar,"R",ith2,selectedVov,selectedEnergyBin);
      // ----------------------------------------------------
      // Left side
      // ----------------------------------------------------
      if(resultLeft.valid)
      {
        const int point =graphLeft->GetN();
        graphLeft->SetPoint(point,bar,resultLeft.mean);
        graphLeft->SetPointError(point,0.,resultLeft.meanError);
      }

      // ----------------------------------------------------
      // Right side
      // ----------------------------------------------------
      if(resultRight.valid)
      {
        const int point =graphRight->GetN();
        graphRight->SetPoint(point,bar,resultRight.mean);
        graphRight->SetPointError(point,0.,resultRight.meanError);
      }


      // ----------------------------------------------------
      // Left - Right difference
      // ----------------------------------------------------
      if(resultLeft.valid && resultRight.valid)
      {
        const double difference = resultLeft.mean-resultRight.mean;
        /*
         * The covariance between L and R is not available.
         * The uncertainties are therefore propagated assuming
         * independent fitted means.
         */
        const double differenceError =std::sqrt(resultLeft.meanError*resultLeft.meanError +resultRight.meanError*resultRight.meanError);
        const int point =graphDifference->GetN();
        graphDifference->SetPoint(point,bar,difference);
        graphDifference->SetPointError(point,0.,differenceError);
      }
    }

    graphsLeft.push_back(graphLeft);
    graphsRight.push_back(graphRight);
    graphsDifference.push_back(graphDifference);
  }
 







  // =====================================================================
  // Summary of the L-R difference over the ith2 scan
  //
  // For each DUT bar:
  //   - central value = mean of the L-R differences over all ith2 values
  //   - vertical error = RMS spread over the ith2 values
  // =====================================================================

  TGraphErrors* graphDifferenceSummary = new TGraphErrors();
  TGraphErrors* graphDifferenceSpread  = new TGraphErrors();
 
  graphDifferenceSummary->SetName("g_tbtMeanDifferenceSummary_vs_barIndex");
  graphDifferenceSpread->SetName("g_tbtMeanDifferenceSpread_vs_barIndex");
 
  // ---------------------------------------------------------------------
  // Style
  // ---------------------------------------------------------------------

  graphDifferenceSummary->SetMarkerStyle(20);
  graphDifferenceSummary->SetMarkerSize(0.9);
  graphDifferenceSummary->SetLineWidth(2);

  graphDifferenceSpread->SetMarkerStyle(20);
  graphDifferenceSpread->SetMarkerSize(0.9);
  graphDifferenceSpread->SetLineWidth(2);

  // Store the numerical values for the summary legend
  std::vector<double> meanDifferencePerBar(lastBar-firstBar+1,0.);
  std::vector<double> spreadDifferencePerBar( lastBar-firstBar+1,0.); 
  std::vector<bool> validSummaryPerBar(lastBar-firstBar+1,false);
  
  // =====================================================================
  // Loop over DUT bars
  // =====================================================================

  for(int bar = firstBar; bar <= lastBar; ++bar)
  {
  std::vector<double> differences;
  differences.reserve(graphsDifference.size());
 
  // -------------------------------------------------------------------
  // Retrieve the L-R difference for this bar from every ith2 graph
  // -------------------------------------------------------------------

  for(TGraphErrors* graph : graphsDifference)
  {
    if(graph == nullptr)
      continue;

    for(int point = 0; point < graph->GetN(); ++point)
    {
      double x = 0.;
      double y = 0.;

      graph->GetPoint(point,x,y);
      if(std::abs(x-static_cast<double>(bar)) < 0.1)
      {
        differences.push_back(y);
        break;
      }
    }
  }

  if(differences.empty())
  {
    std::cerr<< "[WARNING] No valid L-R differences found for DUT bar "<< bar<< std::endl;
    continue;
  }

  // -------------------------------------------------------------------
  // Mean L-R difference over ith2
  // -------------------------------------------------------------------

  double meanDifference = 0.;

  for(const double value : differences)
    meanDifference += value;

  meanDifference /=static_cast<double>(differences.size());

  // -------------------------------------------------------------------
  // RMS spread over ith2
  // -------------------------------------------------------------------

  double sumSquaredDeviations = 0.;

  for(const double value : differences)
  {
    const double deviation =value-meanDifference;
    sumSquaredDeviations +=deviation*deviation;
  }

  double spreadDifference = 0.;

  if(differences.size() > 1)
  {
    spreadDifference =std::sqrt(sumSquaredDeviations /static_cast<double>(differences.size()));
  }

  // -------------------------------------------------------------------
  // Fill mean +/- spread graph
  // -------------------------------------------------------------------

  int outputPoint =graphDifferenceSummary->GetN();

  graphDifferenceSummary->SetPoint( outputPoint,bar, meanDifference);
  graphDifferenceSummary->SetPointError(outputPoint,0., spreadDifference );

  // -------------------------------------------------------------------
  // Fill spread-only graph
  // -------------------------------------------------------------------

  outputPoint =graphDifferenceSpread->GetN();
  graphDifferenceSpread->SetPoint(outputPoint,bar,spreadDifference);
  graphDifferenceSpread->SetPointError(outputPoint,0.,0.);

  // Values used in the legend
  const int barIndex =bar-firstBar;
  meanDifferencePerBar.at(barIndex) =meanDifference;
  spreadDifferencePerBar.at(barIndex) =spreadDifference;
  validSummaryPerBar.at(barIndex) =true;

  std::cout
    << "[INFO] DUT bar "
    << bar
    << ": mean L-R = "
    << meanDifference
    << " ns, spread = "
    << spreadDifference
    << " ns, N_ith2 = "
    << differences.size()
    << std::endl;
}

// =====================================================================
// Output names
// =====================================================================

const std::string outputLeft =Form("%s/tbt_gaussianMean_L_vs_barIndex_""Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
const std::string outputRight =Form("%s/tbt_gaussianMean_R_vs_barIndex_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
const std::string outputDifference =Form("%s/tbt_gaussianMeanDifference_LR_vs_barIndex_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
const std::string outputDifferenceSummary =Form("%s/tbt_gaussianMeanDifferenceSummary_vs_barIndex_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
const std::string outputDifferenceSpread =Form("%s/tbt_gaussianMeanDifferenceSpread_vs_barIndex_""Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),selectedVov,selectedEnergyBin);
     
// =====================================================================
// Draw threshold graphs
// =====================================================================

DrawThresholdGraphs(graphsLeft,thresholds, "c_tbtMean_L_vs_barIndex","TBT Gaussian mean [ns]", outputLeft,0.02);
DrawThresholdGraphs(graphsRight,thresholds,"c_tbtMean_R_vs_barIndex","TBT Gaussian mean [ns]",outputRight,0.02);
DrawThresholdGraphs(graphsDifference,thresholds,"c_tbtMeanDifference_LR_vs_barIndex","#LT TBT_{L} #GT - #LT TBT_{R} #GT [ns]",outputDifference,0.01);

/*
// =====================================================================
// Draw mean L-R difference with ith2 spread
// =====================================================================

TCanvas* canvasSummary = new TCanvas( "c_tbtMeanDifferenceSummary_vs_barIndex","",1400,800);
canvasSummary->SetGridx();
canvasSummary->SetGridy();

canvasSummary->SetRightMargin(0.34);
graphDifferenceSummary->SetTitle(";DUT bar index;#LT#LT TBT_{L} #GT - #LT TBT_{R} #GT#GT_{i_{th2}} [ns]");
graphDifferenceSummary->Draw("AP");

graphDifferenceSummary->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5); 
graphDifferenceSummary->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
 
graphDifferenceSummary->GetXaxis()->CenterTitle();
graphDifferenceSummary->GetYaxis()->CenterTitle();

graphDifferenceSummary->GetXaxis()->SetTitleOffset(1.10);
graphDifferenceSummary->GetYaxis()->SetTitleOffset(1.35);

// Automatic Y range including the vertical spread bars
SetAutomaticYRange(graphDifferenceSummary,0.20,0.02);
canvasSummary->Modified();
canvasSummary->Update();

// ---------------------------------------------------------------------
// Horizontal zero line
// ---------------------------------------------------------------------

TLine* zeroLineSummary =new TLine(firstBar-0.5,0.,lastBar+0.5,0.);
zeroLineSummary->SetLineStyle(2);
zeroLineSummary->SetLineWidth(2);
zeroLineSummary->Draw("SAME");

// ---------------------------------------------------------------------
// Legend: numerical mean and spread for every bar
// ---------------------------------------------------------------------

TLegend* legendSummary =new TLegend(0.68,0.12,0.985,0.88);
legendSummary->SetBorderSize(0);
legendSummary->SetFillStyle(0);
legendSummary->SetTextSize(0.024);
legendSummary->SetNColumns(2);
legendSummary->SetHeader("Mean and RMS spread over i_{th2}","C");

for(int bar = firstBar; bar <= lastBar; ++bar)
{
  const int barIndex = bar-firstBar;

  if(!validSummaryPerBar.at(barIndex))
    continue;

  legendSummary->AddEntry( static_cast<TObject*>(nullptr),Form("Bar %02d: %.4f #pm %.4f ns", bar,meanDifferencePerBar.at(barIndex),spreadDifferencePerBar.at(barIndex)),"" );
}

legendSummary->Draw();

TLatex latexSummary;
latexSummary.SetNDC();
latexSummary.SetTextFont(61);
latexSummary.SetTextSize(0.05);
latexSummary.DrawLatex(0.13,0.91,"CMS");
latexSummary.SetTextFont(52);
latexSummary.SetTextSize(0.038);
latexSummary.DrawLatex(0.22,0.91,"Private work");
latexSummary.SetTextFont(42);
latexSummary.SetTextSize(0.038);
latexSummary.DrawLatex(0.77,0.91,"BTL Test Beam");

canvasSummary->SaveAs(outputDifferenceSummary.c_str());

*/



// =====================================================================
// Draw mean L-R difference with RMS spread over ith2
// =====================================================================

TCanvas* canvasSummary =
  new TCanvas(
    "c_tbtMeanDifferenceSummary_vs_barIndex",
    "",
    1000,
    750
  );

canvasSummary->SetGridx();
canvasSummary->SetGridy();

canvasSummary->SetLeftMargin(0.13);
canvasSummary->SetRightMargin(0.05);
canvasSummary->SetBottomMargin(0.12);
//canvasSummary->SetTopMargin(0.08);

graphDifferenceSummary->SetTitle(
  ";DUT bar index;"
  "#LT#LT TBT_{L} #GT - #LT TBT_{R} #GT#GT_{i_{th2}} [ns]"
);

// APL:
// A = draw axes
// P = draw markers
// L = connect the points with a line
graphDifferenceSummary->Draw("APL");

graphDifferenceSummary->GetXaxis()->SetLimits(
  firstBar-0.5,
  lastBar+0.5
);

graphDifferenceSummary->GetXaxis()->SetNdivisions(
  lastBar-firstBar+1
);

graphDifferenceSummary->GetXaxis()->CenterTitle();
graphDifferenceSummary->GetYaxis()->CenterTitle();

graphDifferenceSummary->GetXaxis()->SetTitleOffset(1.10);
graphDifferenceSummary->GetYaxis()->SetTitleOffset(1.40);

// =====================================================================
// Automatic Y range, including the RMS vertical bars
// =====================================================================

double summaryMinimum =
  std::numeric_limits<double>::max();

double summaryMaximum =
  -std::numeric_limits<double>::max();

for(int point = 0;
    point < graphDifferenceSummary->GetN();
    ++point)
{
  double x = 0.;
  double y = 0.;

  graphDifferenceSummary->GetPoint(
    point,
    x,
    y
  );

  const double errorY =
    std::abs(
      graphDifferenceSummary->GetErrorY(point)
    );

  if(!std::isfinite(y) ||
     !std::isfinite(errorY))
  {
    continue;
  }

  summaryMinimum =
    std::min(
      summaryMinimum,
      y-errorY
    );

  summaryMaximum =
    std::max(
      summaryMaximum,
      y+errorY
    );
}

if(graphDifferenceSummary->GetN() > 0)
{
  double summarySpan =
    summaryMaximum-summaryMinimum;

  /*
   * Prevent an excessively narrow axis range when all
   * points have similar values.
   */
  summarySpan =
    std::max(
      summarySpan,
      0.02
    );

  const double lowerMarginFraction = 0.10;
  const double upperMarginFraction = 0.40;

  graphDifferenceSummary->GetYaxis()->SetRangeUser(
    summaryMinimum-lowerMarginFraction*summarySpan,
    summaryMaximum+upperMarginFraction*summarySpan
  );
}

canvasSummary->Modified();
canvasSummary->Update();

// =====================================================================
// Horizontal line at zero
// =====================================================================

TLine* zeroLineSummary =
  new TLine(
    firstBar-0.5,
    0.,
    lastBar+0.5,
    0.
  );

zeroLineSummary->SetLineStyle(2);
zeroLineSummary->SetLineWidth(2);
zeroLineSummary->Draw("SAME");

// =====================================================================
// Header labels
// =====================================================================

TLatex latexSummary;
latexSummary.SetNDC();

latexSummary.SetTextFont(61);
latexSummary.SetTextSize(0.05);
latexSummary.DrawLatex(0.13,0.91,"CMS");

latexSummary.SetTextFont(52);
latexSummary.SetTextSize(0.038);
latexSummary.DrawLatex(0.22,0.91,"Private work");
  
latexSummary.SetTextFont(42);
latexSummary.SetTextSize(0.038);
latexSummary.DrawLatex(0.77,0.91,"BTL Test Beam");
   
canvasSummary->Modified();
canvasSummary->Update();

canvasSummary->SaveAs(
  outputDifferenceSummary.c_str()
);






// =====================================================================
// Draw spread-only graph
// =====================================================================

TCanvas* canvasSpread = new TCanvas("c_tbtMeanDifferenceSpread_vs_barIndex","",1000,750);

canvasSpread->SetGridx();
canvasSpread->SetGridy();

canvasSpread->SetLeftMargin(0.13);
canvasSpread->SetRightMargin(0.05);
canvasSpread->SetBottomMargin(0.12);

graphDifferenceSpread->SetTitle(";DUT bar index;RMS of #LT TBT_{L} #GT - #LT TBT_{R} #GT [ns]");
   
graphDifferenceSpread->Draw("APL");
graphDifferenceSpread->GetXaxis()->SetLimits(firstBar-0.5,lastBar+0.5);
graphDifferenceSpread->GetXaxis()->SetNdivisions(lastBar-firstBar+1);
graphDifferenceSpread->GetXaxis()->CenterTitle();
graphDifferenceSpread->GetYaxis()->CenterTitle();
graphDifferenceSpread->GetXaxis()->SetTitleOffset(1.14);
graphDifferenceSpread->GetYaxis()->SetTitleOffset(1.80);

// The spread is non-negative, so start the axis at zero
double maximumSpread = 0.;

for(int point = 0;point < graphDifferenceSpread->GetN();++point)
{
  double x = 0.;
  double y = 0.;

  graphDifferenceSpread->GetPoint(point,x,y);
  maximumSpread =std::max( maximumSpread,y);
}

if(maximumSpread <= 0.)
  maximumSpread = 0.01;

graphDifferenceSpread->GetYaxis()->SetRangeUser(0.,1.30*maximumSpread);
canvasSpread->Modified();
canvasSpread->Update();

TLatex latexSpread;
latexSpread.SetNDC();
latexSpread.SetTextFont(61);
latexSpread.SetTextSize(0.05);
latexSpread.DrawLatex(0.13,0.91,"CMS");
latexSpread.SetTextFont(52);
latexSpread.SetTextSize(0.038);
latexSpread.DrawLatex(0.22,0.91,"Private work");
latexSpread.SetTextFont(42);
latexSpread.SetTextSize(0.038);
latexSpread.DrawLatex(0.77,0.91,"BTL Test Beam");

canvasSpread->SaveAs(outputDifferenceSpread.c_str());
 





// =====================================================================
// Print LaTeX table with mean L-R difference and RMS spread
// =====================================================================

std::cout << std::endl;
std::cout << "% ======================================================" << std::endl;
std::cout << "% LaTeX table: mean L-R difference and RMS over ith2" << std::endl;
std::cout << "% ======================================================" << std::endl;
std::cout << "\\begin{table}[htbp]" << std::endl;
std::cout << "  \\centering" << std::endl;
std::cout << "  \\caption{Mean Left--Right TBT difference and its RMS spread "
             "over the scanned values of $i_{\\mathrm{th2}}$ for each DUT bar.}"
          << std::endl;
std::cout << "  \\label{tab:tbt_lr_difference_summary}" << std::endl;
std::cout << "  \\begin{tabular}{ccc}" << std::endl;
std::cout << "    \\toprule" << std::endl;
std::cout << "    DUT bar & "
             "$\\overline{\\Delta_{LR}}$ [ns] & "
             "$\\mathrm{RMS}(\\Delta_{LR})$ [ns] \\\\"
          << std::endl;
std::cout << "    \\midrule" << std::endl;

std::cout << std::fixed
          << std::setprecision(4);

for(int bar = firstBar; bar <= lastBar; ++bar)
{
  const int barIndex =
    bar-firstBar;

  if(!validSummaryPerBar.at(barIndex))
    continue;

  std::cout
    << "    "
    << bar
    << " & "
    << meanDifferencePerBar.at(barIndex)
    << " & "
    << spreadDifferencePerBar.at(barIndex)
    << " \\\\"
    << std::endl;
}

std::cout << "    \\bottomrule" << std::endl;
std::cout << "  \\end{tabular}" << std::endl;
std::cout << "\\end{table}" << std::endl;
std::cout << std::endl;




// =====================================================================
// Cleanup
// =====================================================================

//delete legendSummary;
delete zeroLineSummary;

delete canvasSummary;
delete canvasSpread;

delete graphDifferenceSummary;
delete graphDifferenceSpread;

for(TGraphErrors* graph : graphsLeft)
  delete graph;

for(TGraphErrors* graph : graphsRight)
  delete graph;

for(TGraphErrors* graph : graphsDifference)
  delete graph;

inputFile->Close();
delete inputFile;

std::cout << std::endl;
std::cout << "Plots successfully saved:" << std::endl;
std::cout << "  " << outputLeft << std::endl;
std::cout << "  " << outputRight << std::endl;
std::cout << "  " << outputDifference << std::endl;
std::cout << "  " << outputDifferenceSummary << std::endl;
std::cout << "  " << outputDifferenceSpread << std::endl;
  
}
