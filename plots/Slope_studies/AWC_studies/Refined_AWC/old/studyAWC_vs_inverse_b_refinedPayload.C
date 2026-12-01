// ============================================================================
// studyAWCvsInverseB.C
//
// White-Boletti inspired study of the channel-to-channel AWC refinement.
//
// For every (bar, side, ith2):
//
//   S(E) = a + b*E
//
// where b is parameter 1 of the slope-LUT linear fit.
//
// The raw AWC coefficient is taken from:
//
//   DeltaT_raw = q0 + q1*(1/S_LUT)
//
// with:
//
//   AWC [uA] = q1/1000.
//
// For each ith2 this macro builds:
//
//   raw AWC_i  vs  1/b_i
//
// for all selected DUT channels and fits:
//
//   AWC = c0 + c1*(1/b)
//
// It also evaluates the channel-to-channel RMS before the fit and the RMS of
// the residuals around the linear relation, which is the direct analogue of
// the spread reduction discussed by White and Boletti.
//
// Input ROOT objects expected:
//
// slope-LUT fit file:
//   f_slopeLookup_barXX_L_Vov3.00_thYY_energyBin01
//   f_slopeLookup_barXX_R_Vov3.00_thYY_energyBin01
//
// AWC channel-study file:
//   f_AWClookup_barXX_L_Vov3.00_thYY_energyBin01
//   f_AWClookup_barXX_R_Vov3.00_thYY_energyBin01
//
// ============================================================================

#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TKey.h>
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
#include <map>
#include <numeric>
#include <regex>
#include <set>
#include <string>
#include <vector>


// ============================================================================
// One channel
// ============================================================================
struct ChannelPoint
{
  int bar = -1;
  std::string side;

  double b = 0.;
  double bErr = 0.;

  double invB = 0.;
  double invBErr = 0.;

  double awc = 0.;
  double awcErr = 0.;

  double predictedAWC = 0.;
  double residual = 0.;
};


// ============================================================================
// Simple statistics
// ============================================================================
struct PopulationStats
{
  int n = 0;
  double mean = 0.;
  double rms = 0.;
  double relRMS = 0.;
};


PopulationStats ComputeStats(const std::vector<double>& values)
{
  PopulationStats result;

  result.n = static_cast<int>(values.size());

  if(values.empty())
    return result;

  result.mean = std::accumulate(values.begin(),values.end(),0.) / static_cast<double>(values.size());
  double variance = 0.;

  for(const double value : values)
  {
    variance +=
      (value-result.mean)*
      (value-result.mean);
  }

  variance /= static_cast<double>(values.size());
  result.rms =std::sqrt(std::max(0.,variance));
  if(std::abs(result.mean) > 1.e-12)
  {
    result.relRMS = 100.*result.rms/std::abs(result.mean);
  } 

  return result;
}

// ============================================================================
// Metadata from slope-LUT fit name
// ============================================================================
struct SlopeFitInfo
{
  int bar = -1;
  std::string side;
  double Vov = 0.;
  int ith2 = -1;
  int energyBin = -1;
  std::string name;
};


bool ParseSlopeFitName(const std::string& name,SlopeFitInfo& info)
{ 
  static const std::regex re(R"(^f_slopeLookup_bar([0-9]+)_([LR])_Vov([0-9]+(?:\.[0-9]+)?)_th([0-9]+)_energyBin([0-9]+)$)"); 
  std::smatch match;

  if(!std::regex_match(name,match,re))
    return false;

  info.bar = std::stoi(match[1].str());
  info.side = match[2].str();
  info.Vov = std::stod(match[3].str());
  info.ith2 = std::stoi(match[4].str());
  info.energyBin = std::stoi(match[5].str());
  info.name = name;

  return true;
}


// ============================================================================
// Corresponding AWC-fit function name
// ============================================================================
std::string GetAWCFitName(const SlopeFitInfo& info)
{ 
  return Form(
    "f_AWClookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",
    info.bar,
    info.side.c_str(),
    info.Vov,
    info.ith2,
    info.energyBin
  );
}


// ============================================================================
// Correlation coefficient
// ============================================================================
double PearsonCorrelation(
    const std::vector<ChannelPoint>& points)
{
  if(points.size() < 2)
    return 0.;

  double meanX = 0.;
  double meanY = 0.;

  for(const auto& point : points)
  {
    meanX += point.invB;
    meanY += point.awc;
  }

  meanX /= points.size();
  meanY /= points.size();

  double covariance = 0.;
  double varianceX = 0.;
  double varianceY = 0.;

  for(const auto& point : points)
  {
    const double dx = point.invB-meanX;
    const double dy = point.awc-meanY;
 
    covariance += dx*dy;
    varianceX += dx*dx;
    varianceY += dy*dy;
  }

  if(varianceX <= 0. || varianceY <= 0.)
    return 0.;

  return covariance / std::sqrt(varianceX*varianceY);
} 


// ============================================================================
// Automatic plotting range
// ============================================================================
void GetPlotRanges(
    const std::vector<ChannelPoint>& points,
    double& xmin,
    double& xmax,
    double& ymin,
    double& ymax)
{
  xmin =  std::numeric_limits<double>::max();
  xmax = -std::numeric_limits<double>::max();
  ymin =  std::numeric_limits<double>::max();
  ymax = -std::numeric_limits<double>::max();

  for(const auto& point : points)
  {
    xmin =std::min(xmin,point.invB-point.invBErr);
    xmax = std::max(xmax,point.invB+point.invBErr);

    ymin =std::min(ymin, point.awc-point.awcErr);
    ymax =std::max(ymax,point.awc+point.awcErr);
   }   

  if(!(xmax > xmin))
  {
    xmin -= 1.;
    xmax += 1.;
  }

  if(!(ymax > ymin))
  {
    ymin -= 1.;
    ymax += 1.;
  }

  const double xWidth = xmax-xmin;
  const double yWidth = ymax-ymin;
 
  xmin -= 0.15*xWidth;
  xmax += 0.15*xWidth;

  ymin -= 0.20*yWidth;
  ymax += 0.25*yWidth;
}


// ============================================================================
// Main
// ============================================================================
void studyAWCvsInverseB(
    const char* slopeFitRootFile =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/test/slopeLookup_fitObjects_allBars.root",
    const char* awcFitRootFile =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_channelStudy/lookupAWC_channelStudy.root",
    const char* outputBaseDir =
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/slopeLookupCharacterization/AWC_refinement",
    const char* plotBaseDir =
      "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/Slope_studies/LookupTable_AWC_refinement",
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1,
    const int firstBar = 3,
    const int lastBar = 12)
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);


  // --------------------------------------------------------------------------
  // Sanity checks
  // --------------------------------------------------------------------------
  if(firstBar < 0 || lastBar > 15 || firstBar > lastBar)
  {  
    std::cerr
      << "[ERROR] Invalid bar range: "
      << firstBar
      << " -> "
      << lastBar
      << std::endl;

    return;
  }


  // --------------------------------------------------------------------------
  // Directories
  // --------------------------------------------------------------------------
  gSystem->mkdir(outputBaseDir,true);
  gSystem->mkdir(plotBaseDir,true);

  // --------------------------------------------------------------------------
  // Open input ROOT files
  // --------------------------------------------------------------------------
  TFile* slopeFile = TFile::Open(slopeFitRootFile,"READ");
  
  if(!slopeFile || slopeFile->IsZombie())
  { 
    std::cerr
      << "[ERROR] Cannot open slope-fit ROOT file:\n"
      << slopeFitRootFile
      << std::endl;

    return;
  }


  TFile* awcFile = TFile::Open(awcFitRootFile,"READ");
   
  if(!awcFile || awcFile->IsZombie())
  { 
    std::cerr
      << "[ERROR] Cannot open AWC-fit ROOT file:\n"
      << awcFitRootFile
      << std::endl;

    slopeFile->Close();
    delete slopeFile;

    return;
  }


  // --------------------------------------------------------------------------
  // Outputs
  // --------------------------------------------------------------------------
  const std::string outputRootName = std::string(outputBaseDir) + "/AWC_vs_inverseB.root";
  const std::string summaryName = std::string(outputBaseDir) + "/AWC_vs_inverseB_summary.tsv";
  const std::string detailName = std::string(outputBaseDir) + "/AWC_vs_inverseB_channels.tsv";
  const std::string sideSummaryName = std::string(outputBaseDir) + "/AWC_vs_inverseB_sideFits_summary.tsv";
  
  // White-Boletti-style refined AWC payloads.
  //
  // All-channel refinement:
  //
  //   AWC_i^ref(all) =
  //     <AWC>_all
  //     + c1_all * ( 1/b_i - 1/<b>_all )
  //
  // Side-separated refinement:
  //
  //   AWC_i^ref(side) =
  //     <AWC>_side
  //     + c1_side * ( 1/b_i - 1/<b>_side )
  //
  // Here c1 is the fitted slope of AWC vs 1/b.
  // In the notation of White-Boletti, c1 = -kappa.
  const std::string refinedAllName = std::string(outputBaseDir) + "/AWC_refined_allChannels.tsv";
  const std::string refinedSidesName = std::string(outputBaseDir) + "/AWC_refined_separatedSides.tsv";
  

  TFile* outputFile = TFile::Open( outputRootName.c_str(),"RECREATE");
  if(!outputFile || outputFile->IsZombie())
  { 
    std::cerr
      << "[ERROR] Cannot create output ROOT file:\n"
      << outputRootName
      << std::endl;

    awcFile->Close();
    slopeFile->Close();

    delete awcFile;
    delete slopeFile;

    return;
  }


  // --------------------------------------------------------------------------
  // Discover and match slope-LUT fits to AWC fits
  // --------------------------------------------------------------------------
  std::map<int,std::vector<ChannelPoint>> pointsByThreshold;
  std::set<std::string> processedNames;
  TIter nextKey(slopeFile->GetListOfKeys());
 
  while(TKey* key = dynamic_cast<TKey*>(nextKey()))
  { 
    const std::string name = key->GetName();
 
    // Ignore repeated ROOT cycles.
    if(!processedNames.insert(name).second)
      continue;


    SlopeFitInfo info;

    if(!ParseSlopeFitName(name,info))
      continue;


    if(std::abs(info.Vov-selectedVov) > 1.e-6)
      continue;

    if(info.energyBin != selectedEnergyBin)
      continue;

    if(info.bar < firstBar || info.bar > lastBar)
      continue;
 
    if(info.ith2 <= 10)
      continue;

    TF1* slopeFit = dynamic_cast<TF1*>(slopeFile->Get(name.c_str()));
   
    if(!slopeFit || slopeFit->GetNpar() < 2)
      continue;

    const std::string awcFitName = GetAWCFitName(info);
 
    TF1* awcFit = dynamic_cast<TF1*>(awcFile->Get(awcFitName.c_str()));
   
    if(!awcFit || awcFit->GetNpar() < 2)
    {
      std::cerr
        << "[WARNING] Matching AWC fit not found: "
        << awcFitName
        << std::endl;

      continue;
    }


    // ------------------------------------------------------------------------
    // b from S(E) = a + b E
    // ------------------------------------------------------------------------
    const double b = slopeFit->GetParameter(1);
    const double bErr = std::abs(slopeFit->GetParError(1));
  
    if(!std::isfinite(b) || !std::isfinite(bErr) || std::abs(b) < 1.e-12)
    { 
      std::cerr
        << "[WARNING] Invalid/near-zero b for "
        << name
        << std::endl;

      continue;
    }

    const double invB = 1./b;
    const double invBErr = bErr/(b*b);
 
    // ------------------------------------------------------------------------
    // raw AWC from DeltaT = q0 + q1*(1/S_LUT)
    //
    // q1 is in ps*uA/ns, hence AWC = q1/1000 in uA.
    // ------------------------------------------------------------------------
    const double q1 = awcFit->GetParameter(1);
    const double q1Err = std::abs(awcFit->GetParError(1));
    const double awc = q1/1000.;
    const double awcErr = q1Err/1000.;
 
    if(!std::isfinite(invB) ||
       !std::isfinite(invBErr) ||
       !std::isfinite(awc) ||
       !std::isfinite(awcErr))
    {
      continue;
    }


    ChannelPoint point;

    point.bar = info.bar;
    point.side = info.side;

    point.b = b;
    point.bErr = bErr;

    point.invB = invB;
    point.invBErr = invBErr;

    point.awc = awc;
    point.awcErr = awcErr;

    pointsByThreshold[info.ith2].push_back(point);
  }


  if(pointsByThreshold.empty())
  {
    std::cerr
      << "[ERROR] No matched AWC / slope-LUT channel points found."
      << std::endl;

    outputFile->Close();
    awcFile->Close();
    slopeFile->Close();

    delete outputFile;
    delete awcFile;
    delete slopeFile;

    return;
  }


  // --------------------------------------------------------------------------
  // Output tables
  // --------------------------------------------------------------------------
  std::ofstream summaryFile(summaryName);
  std::ofstream detailFile(detailName);
  std::ofstream sideSummaryFile(sideSummaryName);
  std::ofstream refinedAllFile(refinedAllName);
  std::ofstream refinedSidesFile(refinedSidesName);
 
  summaryFile
    << std::setprecision(12)
    << "ith2\tVov\tenergyBin\tnChannels\t"
    << "meanRawAWC_uA\trawRMS_uA\trawRelRMS_percent\t"
    << "fitIntercept_uA\tfitInterceptErr_uA\t"
    << "fitSlope\tfitSlopeErr\tchi2\tndf\tchi2ndf\t"
    << "pearsonR\tresidualMean_uA\tresidualRMS_uA\t"
    << "residualRelRMS_percent\tmeanB\tinvMeanB\n";


  detailFile
    << std::setprecision(12)
    << "bar\tside\tith2\tVov\tenergyBin\t"
    << "b\tbErr\tinvB\tinvBErr\t"
    << "rawAWC_uA\trawAWCErr_uA\t"
    << "fitPredictedAWC_uA\tresidual_uA\n";

  sideSummaryFile
    << std::setprecision(12)
    << "ith2\tside\tVov\tenergyBin\tnChannels\t"
    << "meanRawAWC_uA\trawRMS_uA\trawRelRMS_percent\t"
    << "fitIntercept_uA\tfitInterceptErr_uA\t"
    << "fitSlope\tfitSlopeErr\tchi2\tndf\tchi2ndf\t"
    << "pearsonR\tresidualMean_uA\tresidualRMS_uA\t"
    << "residualRelRMS_percent\n";


  // --------------------------------------------------------------------------
  // Refined AWC payloads
  //
  // IMPORTANT:
  // The first six columns are deliberately simple and stable for a future
  // step-2 reader:
  //
  //   bar side ith2 Vov energyBin refinedAWC_uA
  //
  // Remaining columns are QA / provenance information.
  // --------------------------------------------------------------------------

  refinedAllFile
    << std::setprecision(12)
    << "# White-Boletti-style AWC refinement using one common all-channel fit\n"
    << "# AWC_ref = <AWC>_all + c1_all * (1/b_i - 1/<b>_all)\n"
    << "# c1_all is the fitted slope of raw AWC vs 1/b; equivalently c1=-kappa\n"
    << "bar\tside\tith2\tVov\tenergyBin\trefinedAWC_uA\t"
    << "rawAWC_uA\trawAWCErr_uA\tb\tbErr\tinvB\tinvBErr\t"
    << "meanRawAWC_uA\tmeanB\tinvMeanB\tc1\tc1Err\n";

  refinedSidesFile
    << std::setprecision(12)
    << "# White-Boletti-style AWC refinement using independent L/R fits\n"
    << "# AWC_ref = <AWC>_side + c1_side * (1/b_i - 1/<b>_side)\n"
    << "# c1_side is fitted separately for L and R\n"
    << "bar\tside\tith2\tVov\tenergyBin\trefinedAWC_uA\t"
    << "rawAWC_uA\trawAWCErr_uA\tb\tbErr\tinvB\tinvBErr\t"
    << "meanRawAWC_side_uA\tmeanB_side\tinvMeanB_side\tc1_side\tc1SideErr\n";


  // --------------------------------------------------------------------------
  // One plot / fit for each ith2
  // --------------------------------------------------------------------------
  for(auto& thresholdIt : pointsByThreshold)
  {
    const int ith2 = thresholdIt.first;
    std::vector<ChannelPoint>& points = thresholdIt.second;
    std::sort(points.begin(),points.end(),[](const ChannelPoint& a, const ChannelPoint& b)
      {   
        if(a.bar != b.bar)
          return a.bar < b.bar;

        return a.side < b.side;
      }
    );


    if(points.size() < 4)
    {
      std::cerr
        << "[WARNING] Too few points for ith2="
        << ith2
        << ": "
        << points.size()
        << std::endl;

      continue;
    }


    // ------------------------------------------------------------------------
    // Graphs: all for the fit, L/R for display
    // ------------------------------------------------------------------------
    TGraphErrors* graphAll = new TGraphErrors();
    TGraphErrors* graphL = new TGraphErrors();
    TGraphErrors* graphR = new TGraphErrors();

    int pointAll = 0;
    int pointL = 0;
    int pointR = 0;

    std::vector<double> awcValues;
    std::vector<double> bValues;

    std::vector<double> awcValuesL;
    std::vector<double> awcValuesR;

    std::vector<double> bValuesL;
    std::vector<double> bValuesR;

    std::vector<ChannelPoint> pointsL;
    std::vector<ChannelPoint> pointsR;


    for(const auto& point : points)
    {
      graphAll->SetPoint(
        pointAll,
        point.invB,
        point.awc);

      graphAll->SetPointError(
        pointAll,
        point.invBErr,
        point.awcErr
      );

      ++pointAll;


      TGraphErrors* sideGraph =
        (point.side == "L") ?
        graphL :
        graphR;

      int& sidePoint =
        (point.side == "L") ?
        pointL :
        pointR;


      sideGraph->SetPoint(
        sidePoint,
        point.invB,
        point.awc
      );

      sideGraph->SetPointError(
        sidePoint,
        point.invBErr,
        point.awcErr
      );

      ++sidePoint;


      awcValues.push_back(
        point.awc
      );

      bValues.push_back(
        point.b
      );

      if(point.side == "L")
      {
        awcValuesL.push_back(point.awc);
        bValuesL.push_back(point.b);
        pointsL.push_back(point);
      }
      else
      {
        awcValuesR.push_back(point.awc);
        bValuesR.push_back(point.b);
        pointsR.push_back(point);
      }
    }


    graphAll->SetName(
      Form(
        "g_AWC_vs_invB_all_th%02d_Vov%.2f_energyBin%02d",
        ith2,
        selectedVov,
        selectedEnergyBin
      ));

    graphL->SetName(Form("g_AWC_vs_invB_L_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin));
    graphR->SetName(Form("g_AWC_vs_invB_R_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin));
   
    graphL->SetMarkerStyle(20);
    graphL->SetMarkerSize(1.0);
    graphL->SetMarkerColor(kRed+1);
    graphL->SetLineColor(kRed+1);

    graphR->SetMarkerStyle(21);
    graphR->SetMarkerSize(1.0);
    graphR->SetMarkerColor(kBlue+1);
    graphR->SetLineColor(kBlue+1);

    // ------------------------------------------------------------------------
    // Raw channel spread
    // ------------------------------------------------------------------------
    const PopulationStats rawStats =ComputeStats(awcValues);
    const PopulationStats rawStatsL =ComputeStats(awcValuesL);
    const PopulationStats rawStatsR =ComputeStats(awcValuesR);

    const double meanB =
      std::accumulate(
        bValues.begin(),
        bValues.end(),
        0.
      ) / static_cast<double>(bValues.size());

    const double invMeanB =
      (std::abs(meanB) > 1.e-12) ?
      1./meanB :
      0.;


    const double meanBL =
      !bValuesL.empty() ?
      std::accumulate(
        bValuesL.begin(),
        bValuesL.end(),
        0.
      ) / static_cast<double>(bValuesL.size()) :
      0.;

    const double invMeanBL =
      (std::abs(meanBL) > 1.e-12) ?
      1./meanBL :
      0.;


    const double meanBR =
      !bValuesR.empty() ?
      std::accumulate(
        bValuesR.begin(),
        bValuesR.end(),
        0.
      ) / static_cast<double>(bValuesR.size()) :
      0.;

    const double invMeanBR =
      (std::abs(meanBR) > 1.e-12) ?
      1./meanBR :
      0.;
 
    // ------------------------------------------------------------------------
    // Linear fit AWC = c0 + c1*(1/b)
    // ------------------------------------------------------------------------
    double xmin = 0.;
    double xmax = 0.;
    double ymin = 0.;
    double ymax = 0.;

    GetPlotRanges(points,xmin,xmax,ymin,ymax);

    TF1* fit =new TF1(Form("f_AWC_vs_invB_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin),"pol1",xmin,xmax);
    TFitResultPtr fitResult = graphAll->Fit(fit,"QRS");
    const int fitStatus = static_cast<int>(fitResult);
  
    if(fitStatus != 0)
    {
      std::cerr
        << "[WARNING] AWC vs 1/b fit failed for ith2="
        << ith2
        << " status="
        << fitStatus
        << std::endl;
    }

    const double c0 = fit->GetParameter(0);
    const double c0Err = fit->GetParError(0);
    const double c1 = fit->GetParameter(1);
    const double c1Err = fit->GetParError(1);
  

    // ------------------------------------------------------------------------
    // Residual spread around the fitted channel correlation
    // ------------------------------------------------------------------------
    std::vector<double> residualValues;

    for(auto& point : points)
    {
      point.predictedAWC = fit->Eval(point.invB);
      point.residual = point.awc - point.predictedAWC;
      residualValues.push_back(point.residual);
    }

    const PopulationStats residualStats = ComputeStats(residualValues);
    const double residualRelRMS = (std::abs(rawStats.mean) > 1.e-12) ? 100.*residualStats.rms/std::abs(rawStats.mean) : 0.;
    const double pearsonR = PearsonCorrelation(points);
    const double chi2 = fit->GetChisquare();
    const int ndf = fit->GetNDF();
    const double chi2ndf = (ndf > 0) ? chi2/ndf : 0.;


    // ------------------------------------------------------------------------
    // Independent L/R fits
    //
    //   AWC_L = c0_L + c1_L*(1/b)
    //   AWC_R = c0_R + c1_R*(1/b)
    //
    // The original all-channel fit above is kept unchanged.
    // ------------------------------------------------------------------------

    TF1* fitL = nullptr;
    TF1* fitR = nullptr;

    int fitStatusL = -1;
    int fitStatusR = -1;

    double c0L = 0.;
    double c0ErrL = 0.;
    double c1L = 0.;
    double c1ErrL = 0.;
    double chi2L = 0.;
    int ndfL = 0;
    double chi2ndfL = 0.;
    double pearsonL = 0.;
    PopulationStats residualStatsL;
    double residualRelRMSL = 0.;

    double c0R = 0.;
    double c0ErrR = 0.;
    double c1R = 0.;
    double c1ErrR = 0.;
    double chi2R = 0.;
    int ndfR = 0;
    double chi2ndfR = 0.;
    double pearsonRside = 0.;
    PopulationStats residualStatsR;
    double residualRelRMSR = 0.;


    // LEFT
    if(pointsL.size() >= 3)
    {
      double xminL = 0.;
      double xmaxL = 0.;
      double yminL = 0.;
      double ymaxL = 0.;

      GetPlotRanges(pointsL,xminL,xmaxL,yminL,ymaxL);
      fitL =new TF1(Form("f_AWC_vs_invB_L_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin),"pol1",xminL,xmaxL);
      TFitResultPtr fitResultL = graphL->Fit(fitL,"QRS0");
      fitStatusL = static_cast<int>(fitResultL);

      c0L = fitL->GetParameter(0);
      c0ErrL = fitL->GetParError(0);
      c1L = fitL->GetParameter(1);
      c1ErrL = fitL->GetParError(1);

      chi2L = fitL->GetChisquare();
      ndfL = fitL->GetNDF();
      chi2ndfL = (ndfL > 0) ? chi2L/ndfL : 0.;

      pearsonL = PearsonCorrelation(pointsL);
      std::vector<double> residualValuesL;

      for(const auto& point : pointsL)
      {
        residualValuesL.push_back(point.awc-fitL->Eval(point.invB));
      } 

      residualStatsL = ComputeStats(residualValuesL);
      residualRelRMSL = (std::abs(rawStatsL.mean) > 1.e-12) ? 100.*residualStatsL.rms/std::abs(rawStatsL.mean) : 0.;
  
      if(fitStatusL != 0)
      {
        std::cerr
          << "[WARNING] L-only AWC vs 1/b fit failed for ith2="
          << ith2
          << " status="
          << fitStatusL
          << std::endl;
      }
    }


    // RIGHT
    if(pointsR.size() >= 3)
    {
      double xminR = 0.;
      double xmaxR = 0.;
      double yminR = 0.;
      double ymaxR = 0.;

      GetPlotRanges(pointsR,xminR,xmaxR,yminR,ymaxR);
      fitR = new TF1(Form("f_AWC_vs_invB_R_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin),"pol1",xminR,xmaxR);
      TFitResultPtr fitResultR = graphR->Fit(fitR,"QRS0");
      fitStatusR = static_cast<int>(fitResultR);

      c0R = fitR->GetParameter(0);
      c0ErrR = fitR->GetParError(0);
      c1R = fitR->GetParameter(1);
      c1ErrR = fitR->GetParError(1);

      chi2R = fitR->GetChisquare();
      ndfR = fitR->GetNDF();
      chi2ndfR = (ndfR > 0) ? chi2R/ndfR : 0.;

      pearsonRside = PearsonCorrelation(pointsR);
      std::vector<double> residualValuesR;

      for(const auto& point : pointsR)
      {
        residualValuesR.push_back(point.awc-fitR->Eval(point.invB));
      } 

      residualStatsR = ComputeStats(residualValuesR);
      residualRelRMSR = (std::abs(rawStatsR.mean) > 1.e-12) ? 100.*residualStatsR.rms/std::abs(rawStatsR.mean) : 0.;
  
      if(fitStatusR != 0)
      {
        std::cerr
          << "[WARNING] R-only AWC vs 1/b fit failed for ith2="
          << ith2
          << " status="
          << fitStatusR
          << std::endl;
      }
    }


   // ------------------------------------------------------------------------
    // Canvas
    // ------------------------------------------------------------------------
    TCanvas* canvas = new TCanvas(Form("c_AWC_vs_invB_th%02d_Vov%.2f_energyBin%02d",ith2,selectedVov,selectedEnergyBin),"",950,720);
     
    canvas->SetLeftMargin(0.13);
    canvas->SetRightMargin(0.05);
    canvas->SetBottomMargin(0.12);
    canvas->SetGrid();

    TH1F* frame = canvas->DrawFrame(xmin,ymin,xmax,ymax,";1/b [ns #upoint ADC/#muA];raw AWC [#muA]");
 
    frame->GetXaxis()->CenterTitle();
    frame->GetYaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleOffset(1.10);
    frame->GetYaxis()->SetTitleOffset(1.30);

    graphL->Draw("P SAME");
    graphR->Draw("P SAME");

    fit->SetLineColor(kBlack);
    fit->SetLineWidth(3);
    fit->Draw("SAME");

    TLegend* legend = new TLegend(0.60,0.68,0.90,0.87);

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextSize(0.032);

    legend->AddEntry(graphL,"L channels","pe");
    legend->AddEntry(graphR,"R channels","pe");
    legend->AddEntry(fit,"linear fit (DUT channels Bar [3,12])","l");
    legend->Draw();

    TLatex latex;
    latex.SetNDC();

    latex.SetTextFont(61);
    latex.SetTextSize(0.050);
    latex.DrawLatex(0.13,0.92,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.036);
    latex.DrawLatex(0.22,0.92,"Private work");

    latex.SetTextFont(42);
    latex.SetTextSize(0.033);

    latex.DrawLatex(0.15,0.84,Form("i_{th2}=%d DAC, V_{ov}=%.2f V",ith2,selectedVov));
    latex.DrawLatex(0.15,0.79,Form("raw AWC: mean=%.4f #muA, RMS=%.1f%%",rawStats.mean,rawStats.relRMS));
    latex.DrawLatex(0.15,0.74,Form("fit: AWC = %.4g %+.4g (1/b)",c0,c1));
    //latex.DrawLatex(0.15,0.69,Form("#chi^{2}/ndf=%.2f, Pearson r=%.3f",chi2ndf,pearsonR));
    latex.DrawLatex(0.15,0.69,Form("#chi^{2}/ndf=%.2f",chi2ndf));
    latex.DrawLatex(0.15,0.64,Form("residual RMS / |mean AWC| = %.1f%%",residualRelRMS));
 
    const std::string plotDir =std::string(plotBaseDir) +Form("/Vov%.2f_energyBin%02d",selectedVov,selectedEnergyBin);
    gSystem->mkdir(plotDir.c_str(),true);
 
    canvas->SaveAs(Form("%s/%s.png",plotDir.c_str(),canvas->GetName()));
    canvas->SaveAs(Form("%s/%s.pdf",plotDir.c_str(),canvas->GetName()));
    
    // ------------------------------------------------------------------------
    // Additional canvas with independent L and R fits.
    // The all-channel black fit is intentionally not drawn here.
    // ------------------------------------------------------------------------
    TCanvas* canvasSideFits =
      new TCanvas(
        Form(
          "c_AWC_vs_invB_sideFits_th%02d_Vov%.2f_energyBin%02d",
          ith2,
          selectedVov,
          selectedEnergyBin
        ),
        "",
        1100,
        760
      );

    canvasSideFits->SetLeftMargin(0.13);
    canvasSideFits->SetRightMargin(0.05);
    canvasSideFits->SetBottomMargin(0.12);
    canvasSideFits->SetGrid();

    TH1F* frameSideFits =
      canvasSideFits->DrawFrame(
        xmin,
        ymin,
        xmax,
        ymax,
        ";1/b [ns #upoint ADC/#muA];raw AWC [#muA]"
      );

    frameSideFits->GetXaxis()->CenterTitle();
    frameSideFits->GetYaxis()->CenterTitle();
    frameSideFits->GetXaxis()->SetTitleOffset(1.10);
    frameSideFits->GetYaxis()->SetTitleOffset(1.30);

    graphL->Draw("P SAME");
    graphR->Draw("P SAME");

    if(fitL)
    {
      fitL->SetLineColor(kRed+1);
      fitL->SetLineWidth(3);
      fitL->Draw("SAME");
    }

    if(fitR)
    {
      fitR->SetLineColor(kBlue+1);
      fitR->SetLineWidth(3);
      fitR->Draw("SAME");
    }

    TLegend* legendSideFits =
      new TLegend(
        0.49,
        0.50,
        0.93,
        0.88
      );

    legendSideFits->SetBorderSize(0);
    legendSideFits->SetFillStyle(0);
    legendSideFits->SetTextSize(0.027);

    legendSideFits->AddEntry(
      graphL,
      Form("L channels (N=%d)",rawStatsL.n),
      "pe"
    );

    if(fitL)
    {
      legendSideFits->AddEntry(
        fitL,
        Form(
          "L fit: AWC = %.3g %+.3g (1/b)",
          c0L,
          c1L
        ),
        "l"
      );

      legendSideFits->AddEntry(
        (TObject*)0,
        Form(
          "L: #chi^{2}/ndf=%.2f, Pearson r=%.3f",
          chi2ndfL,
          pearsonL
        ),
        ""
      );

      legendSideFits->AddEntry(
        (TObject*)0,
        Form(
          "L: raw RMS=%.1f%%, residual RMS=%.1f%%",
          rawStatsL.relRMS,
          residualRelRMSL
        ),
        ""
      );
    }

    legendSideFits->AddEntry(
      graphR,
      Form("R channels (N=%d)",rawStatsR.n),
      "pe"
    );

    if(fitR)
    {
      legendSideFits->AddEntry(
        fitR,
        Form(
          "R fit: AWC = %.3g %+.3g (1/b)",
          c0R,
          c1R
        ),
        "l"
      );

      legendSideFits->AddEntry(
        (TObject*)0,
        Form(
          "R: #chi^{2}/ndf=%.2f, Pearson r=%.3f",
          chi2ndfR,
          pearsonRside
        ),
        ""
      );

      legendSideFits->AddEntry(
        (TObject*)0,
        Form(
          "R: raw RMS=%.1f%%, residual RMS=%.1f%%",
          rawStatsR.relRMS,
          residualRelRMSR
        ),
        ""
      );
    }

    legendSideFits->Draw();

    TLatex latexSideFits;
    latexSideFits.SetNDC();

    latexSideFits.SetTextFont(61);
    latexSideFits.SetTextSize(0.050);
    latexSideFits.DrawLatex(0.13,0.92,"CMS");

    latexSideFits.SetTextFont(52);
    latexSideFits.SetTextSize(0.036);
    latexSideFits.DrawLatex(0.22,0.92,"Private work");

    latexSideFits.SetTextFont(42);
    latexSideFits.SetTextSize(0.033);
    latexSideFits.DrawLatex(
      0.15,
      0.84,
      Form(
        "i_{th2}=%d DAC, V_{ov}=%.2f V",
        ith2,
        selectedVov
      )
    );

    canvasSideFits->SaveAs(
      Form(
        "%s/%s.png",
        plotDir.c_str(),
        canvasSideFits->GetName()
      )
    );

    canvasSideFits->SaveAs(
      Form(
        "%s/%s.pdf",
        plotDir.c_str(),
        canvasSideFits->GetName()
      )
    );


    // ------------------------------------------------------------------------
    // Write summary and detail tables
    // ------------------------------------------------------------------------
    summaryFile
      << ith2 << '\t'
      << selectedVov << '\t'
      << selectedEnergyBin << '\t'
      << rawStats.n << '\t'
      << rawStats.mean << '\t'
      << rawStats.rms << '\t'
      << rawStats.relRMS << '\t'
      << c0 << '\t'
      << c0Err << '\t'
      << c1 << '\t'
      << c1Err << '\t'
      << chi2 << '\t'
      << ndf << '\t'
      << chi2ndf << '\t'
      << pearsonR << '\t'
      << residualStats.mean << '\t'
      << residualStats.rms << '\t'
      << residualRelRMS << '\t'
      << meanB << '\t'
      << invMeanB
      << '\n';


    if(fitL)
    {
      sideSummaryFile
        << ith2 << '\t'
        << "L" << '\t'
        << selectedVov << '\t'
        << selectedEnergyBin << '\t'
        << rawStatsL.n << '\t'
        << rawStatsL.mean << '\t'
        << rawStatsL.rms << '\t'
        << rawStatsL.relRMS << '\t'
        << c0L << '\t'
        << c0ErrL << '\t'
        << c1L << '\t'
        << c1ErrL << '\t'
        << chi2L << '\t'
        << ndfL << '\t'
        << chi2ndfL << '\t'
        << pearsonL << '\t'
        << residualStatsL.mean << '\t'
        << residualStatsL.rms << '\t'
        << residualRelRMSL
        << '\n';
    }

    if(fitR)
    {
      sideSummaryFile
        << ith2 << '\t'
        << "R" << '\t'
        << selectedVov << '\t'
        << selectedEnergyBin << '\t'
        << rawStatsR.n << '\t'
        << rawStatsR.mean << '\t'
        << rawStatsR.rms << '\t'
        << rawStatsR.relRMS << '\t'
        << c0R << '\t'
        << c0ErrR << '\t'
        << c1R << '\t'
        << c1ErrR << '\t'
        << chi2R << '\t'
        << ndfR << '\t'
        << chi2ndfR << '\t'
        << pearsonRside << '\t'
        << residualStatsR.mean << '\t'
        << residualStatsR.rms << '\t'
        << residualRelRMSR
        << '\n';
    }


    // ------------------------------------------------------------------------
    // Build refined AWC payloads
    //
    // We intentionally use the centered White-Boletti prescription rather
    // than simply evaluating the fitted line c0+c1/b:
    //
    //   AWC_ref = <AWC> + c1 * (1/b_i - 1/<b>)
    //
    // This preserves the chosen population mean at b=<b> and uses only the
    // channel-dependent LUT coefficient b_i plus one population-level trim
    // slope c1.
    //
    // ALL CHANNELS:
    //   one <AWC>, one <b>, one c1 for all 32 selected channels.
    //
    // SEPARATED SIDES:
    //   independent <AWC>_L/R, <b>_L/R and c1_L/R.
    // ------------------------------------------------------------------------

    if(fitStatus == 0 &&
       std::abs(meanB) > 1.e-12)
    {
      for(const auto& point : points)
      {
        const double refinedAWCAll =
          rawStats.mean +
          c1*(point.invB-invMeanB);

        refinedAllFile
          << point.bar << '\t'
          << point.side << '\t'
          << ith2 << '\t'
          << selectedVov << '\t'
          << selectedEnergyBin << '\t'
          << refinedAWCAll << '\t'
          << point.awc << '\t'
          << point.awcErr << '\t'
          << point.b << '\t'
          << point.bErr << '\t'
          << point.invB << '\t'
          << point.invBErr << '\t'
          << rawStats.mean << '\t'
          << meanB << '\t'
          << invMeanB << '\t'
          << c1 << '\t'
          << c1Err
          << '\n';
      }
    }


    for(const auto& point : points)
    {
      const bool isLeft =
        point.side == "L";

      const bool validSideFit =
        isLeft ?
        (fitL != nullptr && fitStatusL == 0 && std::abs(meanBL) > 1.e-12) :
        (fitR != nullptr && fitStatusR == 0 && std::abs(meanBR) > 1.e-12);

      if(!validSideFit)
        continue;


      const double meanAWCSide =
        isLeft ?
        rawStatsL.mean :
        rawStatsR.mean;

      const double meanBSide =
        isLeft ?
        meanBL :
        meanBR;

      const double invMeanBSide =
        isLeft ?
        invMeanBL :
        invMeanBR;

      const double c1Side =
        isLeft ?
        c1L :
        c1R;

      const double c1SideErr =
        isLeft ?
        c1ErrL :
        c1ErrR;


      const double refinedAWCSide =
        meanAWCSide +
        c1Side*(point.invB-invMeanBSide);


      refinedSidesFile
        << point.bar << '\t'
        << point.side << '\t'
        << ith2 << '\t'
        << selectedVov << '\t'
        << selectedEnergyBin << '\t'
        << refinedAWCSide << '\t'
        << point.awc << '\t'
        << point.awcErr << '\t'
        << point.b << '\t'
        << point.bErr << '\t'
        << point.invB << '\t'
        << point.invBErr << '\t'
        << meanAWCSide << '\t'
        << meanBSide << '\t'
        << invMeanBSide << '\t'
        << c1Side << '\t'
        << c1SideErr
        << '\n';
    }


    // ------------------------------------------------------------------------
    // Existing detailed raw-AWC table
    // ------------------------------------------------------------------------

    for(const auto& point : points)
    {
      detailFile
        << point.bar << '\t'
        << point.side << '\t'
        << ith2 << '\t'
        << selectedVov << '\t'
        << selectedEnergyBin << '\t'
        << point.b << '\t'
        << point.bErr << '\t'
        << point.invB << '\t'
        << point.invBErr << '\t'
        << point.awc << '\t'
        << point.awcErr << '\t'
        << point.predictedAWC << '\t'
        << point.residual
        << '\n';
    }


    // ------------------------------------------------------------------------
    // ROOT output
    // ------------------------------------------------------------------------
    outputFile->cd();

    graphAll->Write();
    graphL->Write();
    graphR->Write();

    fit->Write();
    canvas->Write();

    if(fitL)
      fitL->Write();

    if(fitR)
      fitR->Write();

    canvasSideFits->Write();


    // ------------------------------------------------------------------------
    // Terminal summary
    // ------------------------------------------------------------------------
    std::cout
      << "[ith2=" << ith2 << "]"
      << " N=" << rawStats.n
      << "  raw RMS=" << rawStats.relRMS << "%"
      << "  residual RMS=" << residualRelRMS << "%"
      << "  Pearson r=" << pearsonR
      << "  fit slope=" << c1
      << " +/- " << c1Err
      << std::endl;

    if(fitL)
    {
      std::cout
        << "          L:"
        << " raw RMS=" << rawStatsL.relRMS << "%"
        << " residual RMS=" << residualRelRMSL << "%"
        << " Pearson r=" << pearsonL
        << " fit slope=" << c1L
        << " +/- " << c1ErrL
        << " chi2/ndf=" << chi2ndfL
        << std::endl;
    }

    if(fitR)
    {
      std::cout
        << "          R:"
        << " raw RMS=" << rawStatsR.relRMS << "%"
        << " residual RMS=" << residualRelRMSR << "%"
        << " Pearson r=" << pearsonRside
        << " fit slope=" << c1R
        << " +/- " << c1ErrR
        << " chi2/ndf=" << chi2ndfR
        << std::endl;
    }


    // ------------------------------------------------------------------------
    // Cleanup
    // ------------------------------------------------------------------------
    delete legendSideFits;
    delete canvasSideFits;

    delete fitL;
    delete fitR;

    delete legend;
    delete canvas;
    delete fit;
    delete graphAll;
    delete graphL;
    delete graphR;
  }


  // --------------------------------------------------------------------------
  // Finalize
  // --------------------------------------------------------------------------
  summaryFile.close();
  detailFile.close();
  sideSummaryFile.close();

  refinedAllFile.close();
  refinedSidesFile.close();

  outputFile->Write();
  outputFile->Close();

  awcFile->Close();
  slopeFile->Close();

  delete outputFile;
  delete awcFile;
  delete slopeFile;


  std::cout
    << "\n============================================================\n"
    << "AWC vs inverse-b study completed\n"
    << "ROOT output : " << outputRootName << "\n"
    << "summary TSV : " << summaryName << "\n"
    << "side summary: " << sideSummaryName << "\n"
    << "detail TSV  : " << detailName << "\n"
    << "refined all : " << refinedAllName << "\n"
    << "refined L/R : " << refinedSidesName << "\n"
    << "plots       : " << plotBaseDir << "\n"
    << "bar range   : " << firstBar << " -> " << lastBar << "\n"
    << "============================================================"
    << std::endl;
}

