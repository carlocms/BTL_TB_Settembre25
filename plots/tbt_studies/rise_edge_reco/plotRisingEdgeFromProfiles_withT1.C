#include <TFile.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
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

struct EnergyBinInfo
{
  int binT2 = -1;
  double low = 0.;
  double high = 0.;
  double center = 0.;
};

const std::vector<int> kColors =
{
  kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,
  kOrange+7,kCyan+2,kViolet+1,kAzure+2,kPink+1
};

const std::vector<int> kMarkers =
{
  20,21,22,23,24,25,26,27,28,30
};

void StyleCurve(TGraphErrors* graph,const std::size_t index)
{
  if(!graph) return;
  const std::size_t i = index % kColors.size();
  graph->SetLineColor(kColors.at(i));
  graph->SetMarkerColor(kColors.at(i));
  graph->SetMarkerStyle(kMarkers.at(i));
  graph->SetMarkerSize(0.9);
  graph->SetLineWidth(2);
}

void StyleT1Point(TGraphErrors* graph,const std::size_t index)
{
  if(!graph) return;
  const std::size_t i = index % kColors.size();
  graph->SetLineColor(kColors.at(i));
  graph->SetMarkerColor(kColors.at(i));
  graph->SetMarkerStyle(29);
  graph->SetMarkerSize(1.35);
  graph->SetLineWidth(2);
}

// --------------------------------------------------------------------------
// -- Recupera il TProfile 
// --------------------------------------------------------------------------
TProfile* GetT2Profile(TFile* file,const int bar,const std::string& side, const double vov,const int ith2,const int analysisEnergyBin)
{
  if(!file || file->IsZombie()) return nullptr;

  const std::string name = Form("p1_DeltaTime2_vs_energy_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d",side.c_str(),bar,vov,ith2,analysisEnergyBin);
  
  TProfile* profile = dynamic_cast<TProfile*>(file->Get(name.c_str()));
  if(!profile)
    std::cerr << "[WARNING] Missing T2 profile: " << name << '\n';

  return profile;
}


// --------------------------------------------------------------------------
// -- Recupera il TProfile del tempo sulla prima threshold
// -------------------------------------------------------------------------- 
TProfile* GetT1Profile(TFile* file,const int bar,const std::string& side,const double vov,const int sourceIth2,const int analysisEnergyBin)
{
  if(!file || file->IsZombie()) return nullptr;

  const std::string name =
    side == "L"
    ? Form("p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,vov,sourceIth2,analysisEnergyBin)
    : Form("p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,vov,sourceIth2,analysisEnergyBin);

  TProfile* profile = dynamic_cast<TProfile*>(file->Get(name.c_str()));
  if(!profile)
    std::cerr << "[WARNING] Missing T1 profile: " << name << '\n';

  return profile;
}



// --------------------------------------------------------------------------
// ---
// --------------------------------------------------------------------------
bool ValidBin(const TProfile* profile,const int bin,const bool useErrorCut,const double maxAbsError,const double maxRelError,const double minEntries)
{   
  if(!profile || bin < 1 || bin > profile->GetNbinsX()) return false;

  const double entries = profile->GetBinEntries(bin);
  const double value = profile->GetBinContent(bin);
  const double error = profile->GetBinError(bin);

  if(entries < minEntries) return false;
  if(!std::isfinite(value) || !std::isfinite(error) || error < 0.) return false;
  if(!useErrorCut) return true;

  if(maxAbsError >= 0. && error > maxAbsError) return false;

  if(maxRelError >= 0.)
  {
    if(std::abs(value) <= 0.) return false;
    if(error/std::abs(value) > maxRelError) return false;
  }

  return true;
}



/*
std::vector<EnergyBinInfo> FindCommonBins(
    const std::map<int,TProfile*>& t2Profiles,
    const TProfile* t1Profile,
    const std::vector<int>& thresholds,
    const int numberOfBins,
    const bool useErrorCut,const double maxAbsError,
    const double maxRelError,const double minEntries)
{
  std::vector<EnergyBinInfo> result;
  if(!t1Profile || thresholds.empty() || numberOfBins <= 0) return result;

  TProfile* reference = nullptr;
  for(const int ith2 : thresholds)
  {
    const auto it = t2Profiles.find(ith2);
    if(it != t2Profiles.end() && it->second)
    {
      reference = it->second;
      break;
    }
  }
  if(!reference) return result;

  for(int bin = 1; bin <= reference->GetNbinsX(); ++bin)
  {
    bool valid = true;

    for(const int ith2 : thresholds)
    {
      const auto it = t2Profiles.find(ith2);
      if(it == t2Profiles.end() || !it->second ||
         !ValidBin(it->second,bin,useErrorCut,maxAbsError,maxRelError,minEntries))
      {
        valid = false;
        break;
      }
    }
    if(!valid) continue;

    const double center = reference->GetXaxis()->GetBinCenter(bin);
    const int t1Bin = t1Profile->GetXaxis()->FindBin(center);

    if(!ValidBin(t1Profile,t1Bin,useErrorCut,maxAbsError,maxRelError,minEntries))
      continue;

    result.push_back({
      bin,
      reference->GetXaxis()->GetBinLowEdge(bin),
      reference->GetXaxis()->GetBinUpEdge(bin),
      center
    });

    if(static_cast<int>(result.size()) >= numberOfBins) break;
  }

  return result;
}

*/
std::vector<EnergyBinInfo> FindCommonBins(
    const std::map<int,TProfile*>& t2Profiles,
    const TProfile* t1Profile,
    const std::vector<int>& thresholds,
    const int numberOfEnergyBins,
    const int firstValidBinToSelect,
    const int validBinStep,
    const bool useErrorCut,
    const double maxAbsError,
    const double maxRelError,
    const double minEntries)
{
  std::vector<EnergyBinInfo> result;

  if(!t1Profile ||
     thresholds.empty() ||
     numberOfEnergyBins <= 0 ||
     firstValidBinToSelect < 1 ||
     validBinStep < 1)
  {
    return result;
  }

  TProfile* reference = nullptr;

  for(const int ith2 : thresholds)
  {
    const auto it =
      t2Profiles.find(ith2);

    if(it != t2Profiles.end() &&
       it->second)
    {
      reference =
        it->second;

      break;
    }
  }

  if(!reference)
    return result;

  /*
   * Counter of bins that pass all requirements.
   *
   * Important:
   * this does not count the raw ROOT bin number, but only
   * the bins valid for every ith2 and for DeltaT1.
   */
  int validBinCounter = 0;

  for(int bin = 1;
      bin <= reference->GetNbinsX();
      ++bin)
  {
    bool valid = true;

    // ------------------------------------------------------
    // Require this bin to be valid for every ith2 profile
    // ------------------------------------------------------

    for(const int ith2 : thresholds)
    {
      const auto it =
        t2Profiles.find(ith2);

      if(it == t2Profiles.end() ||
         !it->second ||
         !ValidBin(
           it->second,
           bin,
           useErrorCut,
           maxAbsError,
           maxRelError,
           minEntries
         ))
      {
        valid = false;
        break;
      }
    }

    if(!valid)
      continue;

    // ------------------------------------------------------
    // Require a valid DeltaT1 point at the same energy
    // ------------------------------------------------------

    const double center =
      reference
        ->GetXaxis()
        ->GetBinCenter(bin);

    const int t1Bin =
      t1Profile
        ->GetXaxis()
        ->FindBin(center);

    if(!ValidBin(
         t1Profile,
         t1Bin,
         useErrorCut,
         maxAbsError,
         maxRelError,
         minEntries))
    {
      continue;
    }

    /*
     * From here onward, the bin is valid for:
     *
     * - every ith2 profile;
     * - the DeltaT1 profile.
     */
    ++validBinCounter;

    // Skip the valid bins before the requested starting one
    if(validBinCounter < firstValidBinToSelect)
      continue;

    /*
     * Select one bin every validBinStep.
     *
     * Example:
     *
     * firstValidBinToSelect = 2
     * validBinStep          = 2
     *
     * selected valid-bin positions:
     *
     * 2, 4, 6, 8, ...
     */
    if(
      (
        validBinCounter -
        firstValidBinToSelect
      ) %
      validBinStep
      != 0
    )
    {
      continue;
    }

    result.push_back(
      {
        bin,
        reference
          ->GetXaxis()
          ->GetBinLowEdge(bin),
        reference
          ->GetXaxis()
          ->GetBinUpEdge(bin),
        center
      }
    );

    if(static_cast<int>(result.size()) >=
       numberOfEnergyBins)
    {
      break;
    }
  }

  return result;
}


// --------------------------------------------------------------------------
// ---
// --------------------------------------------------------------------------
bool SetTimeRange(
    TGraphErrors* axisGraph,
    const std::vector<TGraphErrors*>& curves,
    const std::vector<TGraphErrors*>& t1Points,
    const double lowMargin = 0.10,
    const double highMargin = 0.22)
{
  if(!axisGraph) return false;

  double minimum = std::numeric_limits<double>::max();
  double maximum = -std::numeric_limits<double>::max();
  int count = 0;

  auto inspect = [&](const std::vector<TGraphErrors*>& graphs)
  {
    for(const TGraphErrors* graph : graphs)
    {
      if(!graph) continue;
      for(int i = 0; i < graph->GetN(); ++i)
      {
        double x = 0., y = 0.;
        graph->GetPoint(i,x,y);
        const double ex = std::abs(graph->GetErrorX(i));
        if(!std::isfinite(x) || !std::isfinite(ex)) continue;
        minimum = std::min(minimum,x-ex);
        maximum = std::max(maximum,x+ex);
        ++count;
      }
    }
  };

  inspect(curves);
  inspect(t1Points);
  if(count == 0) return false;

  double span = std::max(maximum-minimum,100.);
  axisGraph->GetXaxis()->SetLimits(
    minimum-lowMargin*span,
    maximum+highMargin*span
  );
  return true;
}



// --------------------------------------------------------------------------
// ---
// --------------------------------------------------------------------------

bool GetXAtThreshold(const TGraphErrors* graph,const double threshold,double& x)
{
  if(!graph) return false;
  for(int i = 0; i < graph->GetN(); ++i)
  {
    double px = 0., py = 0.;
    graph->GetPoint(i,px,py);
    if(std::abs(py-threshold) < 1.e-6)
    {
      x = px;
      return true;
    }
  }
  return false;
}




// --------------------------------------------------------------------------
// ---
// --------------------------------------------------------------------------
void DrawHeader(const int bar,const std::string& side,const double vov)
{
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

  latex.SetTextSize(0.033);
  latex.DrawLatex(0.63,0.84,Form("DUT bar %d, side %s",bar,side.c_str()));
  latex.DrawLatex(0.63,0.79,Form("V_{ov} = %.2f V",vov));
}



// --------------------------------------------------------------------------
// ---
// --------------------------------------------------------------------------
void DrawExplanation(
    const std::vector<TGraphErrors*>& curves,
    const std::vector<TGraphErrors*>& t1Points,
    const std::vector<EnergyBinInfo>& bins,
    const int bar,const std::string& side,const double vov,
    const int analysisEnergyBin,const std::string& outputDirectory)
{
  if(curves.size() < 2 || t1Points.size() < 2 || bins.size() < 2) return;

  const std::size_t lowIndex = 0;
  const std::size_t highIndex = bins.size()-1;

  TGraphErrors* lowCurve = curves.at(lowIndex);
  TGraphErrors* highCurve = curves.at(highIndex);
  TGraphErrors* lowT1Point = t1Points.at(lowIndex);
  TGraphErrors* highT1Point = t1Points.at(highIndex);

  TCanvas* canvas = new TCanvas(Form("c_risingEdgeExplanation_bar%02d_side%s",bar,side.c_str()),"",1000,750);
  canvas->SetGridx();
  canvas->SetGridy();
  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);
  canvas->SetTopMargin(0.08);

  lowCurve->SetTitle(";#LT#Delta t#GT [ps];Threshold setting [DAC]");
  lowCurve->Draw("APL");
  lowCurve->GetXaxis()->CenterTitle();
  lowCurve->GetYaxis()->CenterTitle();
  lowCurve->GetXaxis()->SetTitleOffset(1.10);
  lowCurve->GetYaxis()->SetTitleOffset(1.30);
  lowCurve->GetYaxis()->SetRangeUser(5.,34.);

  std::vector<TGraphErrors*> chosenCurves = {lowCurve,highCurve};
  std::vector<TGraphErrors*> chosenT1 = {lowT1Point,highT1Point};
  SetTimeRange(lowCurve,chosenCurves,chosenT1,0.12,0.22);

  highCurve->Draw("PL SAME");
  lowT1Point->Draw("P SAME");
  highT1Point->Draw("P SAME");

  double lowT1 = 0., dummy = 0.;
  double highT1 = 0.;
  lowT1Point->GetPoint(0,lowT1,dummy);
  highT1Point->GetPoint(0,highT1,dummy);

  TLine* lowVertical = new TLine(lowT1,5.,lowT1,34.);
  lowVertical->SetLineColor(lowCurve->GetLineColor());
  lowVertical->SetLineStyle(3);
  lowVertical->SetLineWidth(2);
  lowVertical->Draw("SAME");

  TLine* highVertical = new TLine(highT1,5.,highT1,34.);
  highVertical->SetLineColor(highCurve->GetLineColor());
  highVertical->SetLineStyle(3);
  highVertical->SetLineWidth(2);
  highVertical->Draw("SAME");

  std::vector<TLine*> segments;

  for(const double threshold : {7.,32.})
  {
    double lowT2 = 0.;
    if(GetXAtThreshold(lowCurve,threshold,lowT2))
    {
      TLine* line = new TLine(lowT1,threshold,lowT2,threshold);
      line->SetLineColor(lowCurve->GetLineColor());
      line->SetLineWidth(4);
      line->Draw("SAME");
      segments.push_back(line);
    }

    double highT2 = 0.;
    if(GetXAtThreshold(highCurve,threshold,highT2))
    {
      TLine* line = new TLine(highT1,threshold,highT2,threshold);
      line->SetLineColor(highCurve->GetLineColor());
      line->SetLineWidth(4);
      line->SetLineStyle(2);
      line->Draw("SAME");
      segments.push_back(line);
    }
  }

  TLegend* legend = new TLegend(0.15,0.64,0.58,0.86);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.030);

  legend->AddEntry(lowCurve,Form("Low E: %.1f #leq E < %.1f ADC",bins.at(lowIndex).low,bins.at(lowIndex).high),"pl");
  legend->AddEntry(highCurve,Form("High E: %.1f #leq E < %.1f ADC",bins.at(highIndex).low,bins.at(highIndex).high),"pl");
  legend->AddEntry(lowT1Point,"#LT#Delta t_{1}#GT, i_{th1}=10 DAC","p");
  legend->AddEntry(lowVertical,"Guide at #LT#Delta t_{1}#GT","l");

  if(!segments.empty())
    legend->AddEntry(segments.front(),"Horizontal segment: #LTTBT#GT","l");

  legend->Draw();
  DrawHeader(bar,side,vov);

  canvas->Modified();
  canvas->Update();

  const std::string output = Form("%s/risingEdgeExplanation_bar%02d_side%s_Vov%.2f_energyBin%02d.pdf", outputDirectory.c_str(),bar,side.c_str(),vov,analysisEnergyBin); 
  canvas->SaveAs(output.c_str()); 
  std::cout << "[INFO] Saved: " << output << '\n';

  delete legend;
  delete lowVertical;
  delete highVertical;
  for(TLine* line : segments) delete line;
  delete canvas;
}





// --------------------------------------------------------------------------
// --- ProcessSide function
// --------------------------------------------------------------------------
void ProcessSide(
    TFile* file,const std::vector<int>& thresholds,
    const int bar,const std::string& side,const double vov,
    const int analysisEnergyBin,const int firstThreshold,
    const int t1SourceIth2,const int numberOfEnergyBins,
    const bool useErrorCut,const double maxAbsError,
    const double maxRelError,const double minEntries,
    const int firstValidBinToSelect, const int validBinStep,
    const std::string& outputDirectory)
{
  // Recupero del TProfile del delta T2:
  std::map<int,TProfile*> t2Profiles;
  for(const int ith2 : thresholds) 
  {
    t2Profiles[ith2] = GetT2Profile(file,bar,side,vov,ith2,analysisEnergyBin);
  }

  TProfile* t1Profile = GetT1Profile(file,bar,side,vov,t1SourceIth2,analysisEnergyBin);
  if(!t1Profile) return;


  TProfile* referenceT2 = nullptr;
  for(const int ith2 : thresholds)
  {
    if(t2Profiles[ith2])
    {
      referenceT2 = t2Profiles[ith2];
      break;
    }
  }

  if(!referenceT2) return;
  const double widthT1 = t1Profile->GetXaxis()->GetBinWidth(1);
  const double widthT2 = referenceT2->GetXaxis()->GetBinWidth(1);

  std::cout
    << "\n[INFO] Side " << side
    << ": DeltaT1 bin width = " << widthT1
    << " ADC, DeltaT2 bin width = " << widthT2 << " ADC\n";

  if(std::abs(widthT1-widthT2) > 1.e-6)
  {
    std::cout
      << "[WARNING] Different energy binnings: DeltaT1 is evaluated "
      << "at the center of each selected DeltaT2 bin.\n";
  }

  const std::vector<EnergyBinInfo> selectedBins = FindCommonBins(t2Profiles,t1Profile,thresholds,numberOfEnergyBins,firstValidBinToSelect,validBinStep,useErrorCut,maxAbsError,maxRelError,minEntries);
  if(selectedBins.empty())
  {
    std::cerr << "[WARNING] No common valid bins for side " << side << '\n';
    return;
  }

  std::vector<TGraphErrors*> curves;
  std::vector<TGraphErrors*> t1Points;

  for(std::size_t e = 0; e < selectedBins.size(); ++e)
  {
    const EnergyBinInfo& energyBin = selectedBins.at(e);

    TGraphErrors* curve = new TGraphErrors();
    curve->SetName( Form("g_risingEdge_T2_bar%02d_side%s_energy%.0f_%.0f",bar,side.c_str(),energyBin.low,energyBin.high));
    StyleCurve(curve,e); 

    for(const int ith2 : thresholds)
    {
      TProfile* profile = t2Profiles.at(ith2);
      const double mean = profile->GetBinContent(energyBin.binT2);
      const double error = profile->GetBinError(energyBin.binT2);
      const int point = curve->GetN();
      curve->SetPoint(point,mean,ith2);
      curve->SetPointError(point,error,0.);
    }

    TGraphErrors* t1Point = new TGraphErrors();
    t1Point->SetName(Form("g_risingEdge_T1_bar%02d_side%s_energy%.0f_%.0f",bar,side.c_str(),energyBin.low,energyBin.high));
    StyleT1Point(t1Point,e);  

    const int binT1 = t1Profile->FindBin(energyBin.center);
    t1Point->SetPoint(0,t1Profile->GetBinContent(binT1),firstThreshold);
    t1Point->SetPointError(0,t1Profile->GetBinError(binT1),0.);

    curves.push_back(curve);
    t1Points.push_back(t1Point);

    std::cout
      << "  selected E bin: ["
      << energyBin.low << ", " << energyBin.high << ") ADC\n";
  }

  TCanvas* canvas = new TCanvas(Form("c_risingEdge_bar%02d_side%s",bar,side.c_str()),"",1000,750);
  canvas->SetGridx();
  canvas->SetGridy();
  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);
  canvas->SetTopMargin(0.08);

  curves.front()->SetTitle(";#LT#Delta t#GT [ps];Threshold setting [DAC]");
  curves.front()->Draw("APL");
  curves.front()->GetXaxis()->CenterTitle();
  curves.front()->GetYaxis()->CenterTitle();
  curves.front()->GetXaxis()->SetTitleOffset(1.10);
  curves.front()->GetYaxis()->SetTitleOffset(1.30);
  curves.front()->GetYaxis()->SetRangeUser(5.,34.);

  SetTimeRange(curves.front(),curves,t1Points,0.10,0.25);

  for(std::size_t i = 1; i < curves.size(); ++i)
    curves.at(i)->Draw("PL SAME");

  for(TGraphErrors* point : t1Points)
    point->Draw("P SAME");

  TLegend* legend = new TLegend(0.15,0.53,0.58,0.86);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.026);
  legend->SetNColumns(2);

  for(std::size_t e = 0; e < curves.size(); ++e)
  {
    legend->AddEntry( curves.at(e),Form("%.1f #leq E < %.1f ADC",selectedBins.at(e).low,selectedBins.at(e).high),"pl");
  }

  legend->AddEntry(t1Points.front(),"#LT#Delta t_{1}#GT point, i_{th1}=10 DAC", "p");

  legend->Draw();
  DrawHeader(bar,side,vov);

  canvas->Modified();
  canvas->Update();

  const std::string output = Form("%s/risingEdgeFromProfiles_withDeltaT1_bar%02d_side%s_Vov%.2f_energyBin%02d.pdf",outputDirectory.c_str(),bar,side.c_str(),vov,analysisEnergyBin);
 
  canvas->SaveAs(output.c_str());
  std::cout << "[INFO] Saved: " << output << '\n';

  DrawExplanation(curves,t1Points,selectedBins,bar,side,vov,analysisEnergyBin,outputDirectory);
  
  delete legend;
  delete canvas;
  for(TGraphErrors* graph : curves) delete graph;
  for(TGraphErrors* graph : t1Points) delete graph;
}




// ========================================================
// Main Function
// ========================================================

void plotRisingEdgeFromProfiles_withDeltaT1()
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  TGaxis::SetMaxDigits(6);


  // ----------------------------
  // -- Hardoced config
  // ----------------------------
  const std::string inputFileName = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";
   
  const std::string outputDirectory = ".";
  const int selectedBar = 7;
  const double selectedVov = 3.00;
  const int analysisEnergyBin = 1;
  const int firstThreshold = 10;
  // DeltaT1 profile is taken from the dataset with ith2 = 10.
  const int t1SourceIth2 = 10;
  const std::vector<int> thresholds = {7,8,9,10,11,12,13,18,25,32};
  const int numberOfEnergyBins = 10;
 
  // Start from the se cond valid common energy bin
  const int firstValidBinToSelect = 2;
 
  // Select one valid bin every two
  const int validBinStep = 2;  
 

  // ========================================================
  // Point-quality selection
  // ========================================================

  const bool useErrorCut = false;

  // ps; negative disables the cut
  const double maximumAbsoluteError = 20.;

  // e.g. 0.05 = 5%; negative disables the cut
  const double maximumRelativeError = -1.;

  const double minimumBinEntries = 20.;

  TFile* file = TFile::Open(inputFileName.c_str(),"READ");

  if(!file || file->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open ROOT file:\n" << inputFileName << '\n';
    if(file) delete file;
    return;
  }

  if(gSystem->AccessPathName(outputDirectory.c_str()))
  {
    if(gSystem->mkdir(outputDirectory.c_str(),true) != 0)
    {
      std::cerr << "[ERROR] Cannot create output directory: " << outputDirectory << '\n';
      file->Close();
      delete file;
      return;
    }
  }

  ProcessSide(
    file,thresholds,selectedBar,"L",selectedVov,
    analysisEnergyBin,firstThreshold,t1SourceIth2,
    numberOfEnergyBins,useErrorCut,maximumAbsoluteError,
    maximumRelativeError,minimumBinEntries,firstValidBinToSelect,validBinStep,outputDirectory
  );

  ProcessSide(
    file,thresholds,selectedBar,"R",selectedVov,
    analysisEnergyBin,firstThreshold,t1SourceIth2,
    numberOfEnergyBins,useErrorCut,maximumAbsoluteError,
    maximumRelativeError,minimumBinEntries,firstValidBinToSelect,validBinStep,outputDirectory
  );

  file->Close();
  delete file;

  std::cout << "\nRising-edge reconstruction completed.\n";
}
