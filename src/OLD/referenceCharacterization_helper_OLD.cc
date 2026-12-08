#include "interface/referenceCharacterization_helper.h"
#include "macros/CMS_lumi.h"

#include "TFitResult.h"
#include "TFitResultPtr.h"
#include "TMatrixDSym.h"
#include <TPaveStats.h>
#include "TColor.h"

#include <filesystem>
#include <algorithm>
#include <cmath>
#include <limits>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>


namespace
{
    class ScopedCMSStats
    {
    public:

        ScopedCMSStats()
            : oldOptFit_(gStyle->GetOptFit()),
              oldOptStat_(gStyle->GetOptStat())
        {
            gStyle->SetOptFit(0);
            gStyle->SetOptStat(0);
        }

        ~ScopedCMSStats()
        {
            gStyle->SetOptFit(oldOptFit_);
            gStyle->SetOptStat(oldOptStat_);
        }

    private:

        int oldOptFit_;
        int oldOptStat_;
    };
}



SigmaResult ilTriangoloNo(float sigma12, float sigma23, float sigma13, float sigmaCorr) {
  SigmaResult res;
  res.sRef = sqrt(0.5 * (sigma12*sigma12 + sigma13*sigma13 - sigma23*sigma23 - sigmaCorr*sigmaCorr));
  res.sL = sqrt(0.5 * (sigma12*sigma12 + sigma23*sigma23 - sigma13*sigma13 - sigmaCorr*sigmaCorr));
  res.sR = sqrt(0.5 * (sigma13*sigma13 + sigma23*sigma23 - sigma12*sigma12) - sigmaCorr*sigmaCorr);
  return res;
}




// =====================================================
// Common CMS canvas style
// =====================================================
/*
void ApplyCMSPlotStyle(TCanvas* c, bool is2D)
{
    if (!c) return;

    c->cd();

    // Canvas and frame
    c->SetFillColor(kWhite);
    c->SetBorderMode(0);
    c->SetFrameBorderMode(0);
    c->SetFrameFillColor(kWhite);

    // Canvas margins
    c->SetLeftMargin(0.16);
    c->SetRightMargin(is2D ? 0.18 : 0.05);
    c->SetTopMargin(0.12);
    c->SetBottomMargin(0.13);

    // Tick marks on all sides
    c->SetTicks(1,1);

    // No grid
    c->SetGridx(false);
    c->SetGridy(false);
}
*/

void ApplyCMSPlotStyle(TCanvas* c, bool is2D)
{
    if (!c) return;

    c->cd();

    // Canvas and frame
    c->SetFillColor(kWhite);
    c->SetBorderMode(0);
    c->SetFrameBorderMode(0);
    c->SetFrameFillColor(kWhite);

    // Canvas margins
    c->SetLeftMargin(0.16);
    c->SetRightMargin(is2D ? 0.18 : 0.05);
    c->SetTopMargin(0.08);
    c->SetBottomMargin(0.13);

    // Tick marks on all sides
    c->SetTicks(1,1);

    // No grid
    c->SetGridx(false);
    c->SetGridy(false);
}



// =====================================================
// Draw CMS labels and save the canvas
// =====================================================
/*
void SaveCMSPlot(
    TCanvas* c,
    const std::string& plotdirectory,
    const std::string& objectName,
    bool savePDF)
{
    if (!c) return;

    c->cd();
    c->Modified();
    c->Update();

    // Save the original CMS_lumi settings
    const bool oldWriteExtraText = writeExtraText;
    const float oldCmsTextSize = cmsTextSize;
    const float oldLumiTextSize = lumiTextSize;
    const float oldLumiTextOffset = lumiTextOffset;
    const float oldRelPosX = relPosX;

    // CMS label settings for the common plot layout
    writeExtraText = false;

    cmsTextSize = 0.50;
    lumiTextSize = 0.45;
    lumiTextOffset = 0.55;

    // iPeriod = 0: BTL Test Beam
    // iPosX   = 0: CMS outside the frame
    CMS_lumi(c, 0, 0);

    // Restore the original CMS_lumi settings
    writeExtraText = oldWriteExtraText;
    cmsTextSize = oldCmsTextSize;
    lumiTextSize = oldLumiTextSize;
    lumiTextOffset = oldLumiTextOffset;
    relPosX = oldRelPosX;

    // Experimental configuration
    DrawHeaderLabel(objectName, true);

    c->RedrawAxis();
    c->Modified();
    c->Update();

    // Create output directory if necessary
    if (!plotdirectory.empty())
        std::filesystem::create_directories(plotdirectory);

    const std::string outputName =
        (std::filesystem::path(plotdirectory) /
         c->GetName()).string();

    // PNG output
    c->SaveAs((outputName + ".png").c_str());

    // Optional vector PDF output
    if (savePDF)
        c->SaveAs((outputName + ".pdf").c_str());
}
*/



// =====================================================
// Draw CMS labels and save the canvas
// =====================================================

void SaveCMSPlot(
    TCanvas* c,
    const std::string& plotdirectory,
    const std::string& objectName,
    bool savePDF)
{
    if (!c) return;

    c->cd();
    c->Modified();
    c->Update();

    // Save the original CMS_lumi settings
    const TString oldCmsText = cmsText;
    const TString oldLumiText = lumi_sqrtS;

    const bool oldWriteExtraText = writeExtraText;

    const float oldCmsTextSize = cmsTextSize;
    const float oldLumiTextSize = lumiTextSize;
    const float oldLumiTextOffset = lumiTextOffset;
    const float oldRelPosX = relPosX;

    // -------------------------------------------------
    // CMS labels outside the frame
    // -------------------------------------------------

    cmsText =
        "#font[61]{CMS} "
        "#font[52]{#scale[0.76]{Private Work}}";

    lumi_sqrtS = "BTL Test Beam";

    // Private Work is already included in cmsText
    writeExtraText = false;

    // Text sizes relative to the top margin
    cmsTextSize = 0.75;
    lumiTextSize = 0.60;
    lumiTextOffset = 0.25;

    // iPeriod = 0: BTL Test Beam
    // iPosX   = 0: outside the frame
    CMS_lumi(c, 0, 0);

    // Restore the original CMS_lumi settings
    cmsText = oldCmsText;
    lumi_sqrtS = oldLumiText;

    writeExtraText = oldWriteExtraText;

    cmsTextSize = oldCmsTextSize;
    lumiTextSize = oldLumiTextSize;
    lumiTextOffset = oldLumiTextOffset;
    relPosX = oldRelPosX;

    // -------------------------------------------------
    // Original red experimental configuration label
    // -------------------------------------------------

    DrawHeaderLabel(objectName);

    // Update canvas
    c->RedrawAxis();
    c->Modified();
    c->Update();

    // Create output directory if necessary
    if (!plotdirectory.empty())
        std::filesystem::create_directories(plotdirectory);

    const std::string outputName =
        (std::filesystem::path(plotdirectory) /
         c->GetName()).string();

    // PNG output
    c->SaveAs((outputName + ".png").c_str());

    // Optional vector PDF output
    if (savePDF)
        c->SaveAs((outputName + ".pdf").c_str());
}




// =====================================================
// Common fit summary
// =====================================================

void DrawCMSFitSummary(
    TF1* fit,
    const char* fitLabel,
    double entries)
{
    if (!fit || !gPad) return;

    const double right = gPad->GetRightMargin();
    const double top   = gPad->GetTopMargin();

    const double x2 = 1. - right - 0.02;
    const double x1 = x2 - 0.34;

    const double y2 = 1. - top - 0.025;

    const int nRows =
        1 + fit->GetNpar()
        + (fit->GetNDF() > 0 ? 2 : 0)
        + (entries >= 0. ? 1 : 0);

    const double y1 = y2 - 0.035*nRows;

    TLegend leg(x1, y1, x2, y2);

    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.030);

    leg.AddEntry(fit, fitLabel, "l");

    // Fit parameters
    for (int ip = 0; ip < fit->GetNpar(); ++ip)
    {
        leg.AddEntry(
            static_cast<TObject*>(nullptr),
            Form(
                "%s = %.4g #pm %.2g",
                fit->GetParName(ip),
                fit->GetParameter(ip),
                fit->GetParError(ip)
            ),
            ""
        );
    }

    // Fit quality
    if (fit->GetNDF() > 0)
    {
        leg.AddEntry(
            static_cast<TObject*>(nullptr),
            Form(
                "#chi^{2}/ndf = %.2f/%d",
                fit->GetChisquare(),
                fit->GetNDF()
            ),
            ""
        );

        leg.AddEntry(
            static_cast<TObject*>(nullptr),
            Form("Prob. = %.3g", fit->GetProb()),
            ""
        );
    }

    // Number of entries
    if (entries >= 0.)
    {
        leg.AddEntry(
            static_cast<TObject*>(nullptr),
            Form("Entries = %.0f", entries),
            ""
        );
    }

    leg.DrawClone();
}







TH1F* AutoRebinAndRange(TH1F* h, double nSigma)
{
    int nBinsOrig = h->GetNbinsX();
    double mean = h->GetMean();
    double rms  = h->GetRMS();
    double xMin = mean - nSigma * rms;
    double xMax = mean + nSigma * rms;
    double targetBinWidth = rms / 5.;
    double currentBinWidth = (h->GetXaxis()->GetXmax() - h->GetXaxis()->GetXmin()) / nBinsOrig;
    int rebinFactor = std::round(targetBinWidth / currentBinWidth);
    if (rebinFactor < 1) rebinFactor = 1;
    while (nBinsOrig % rebinFactor != 0)
        rebinFactor--;
    if (rebinFactor < 1) rebinFactor = 1;
    TH1F* hRebinned = (TH1F*)h->Rebin(rebinFactor, Form("%s_rebinned_tmp", h->GetName()));
    // new histo with reduced range
    int nBinsNew = (xMax - xMin) / (rebinFactor * currentBinWidth);
    if (nBinsNew < 10) nBinsNew = 10;
    TH1F* hFinal = new TH1F(Form("%s_final", h->GetName()), h->GetTitle(), nBinsNew, xMin, xMax);
    for (int i = 1; i <= hRebinned->GetNbinsX(); i++)
    {
        double x = hRebinned->GetBinCenter(i);
        double content = hRebinned->GetBinContent(i);
        if (x >= xMin && x <= xMax)
            hFinal->Fill(x, content);
    }
    return hFinal;
}

void AutoRangeRMS(TH1F* h, double nSigma)
{
    double mean = h->GetMean();
    double rms  = h->GetRMS();
    h->GetXaxis()->SetRangeUser(mean - nSigma*rms, mean + nSigma*rms);
}

void SaveHistoToCanvas(TFile* outFile, TH1F* histo, const std::string& plotdirectory) {
  if (!histo){
    std::cerr << "[SKIP] Histo null: " << std::endl;
    return;
  }
  outFile->cd();
  AutoRangeRMS(histo);
  TCanvas* c = new TCanvas(Form("c_%s", histo->GetName()), histo->GetName(), 600, 500);
  double ymax = histo->GetMaximum();
  histo->SetMaximum(1.20 * ymax);
  histo->Draw();
  DrawHeaderLabel(histo->GetName());  
  histo->Write();
  CMS_lumi(c,0,11);  
  c->Modified();
  c->Update();
  c->SaveAs(Form("%s/%s.png", plotdirectory.c_str(), c->GetName()));
  delete c;
}
void SaveHisto2ToCanvas(TFile* outFile, TH2* histo, const std::string& plotdirectory) {
  if (!histo){
    std::cerr << "[SKIP] Histo null: " << std::endl;
    return;
  }
  outFile->cd();
  TCanvas* c = new TCanvas(Form("c_%s", histo->GetName()), histo->GetName(), 600, 500);
  histo->Draw("COLZ");
  DrawHeaderLabel(histo->GetName());  
  histo->Write();
  c->SaveAs(Form("%s/%s.png", plotdirectory.c_str(), c->GetName()));
  delete c;
}
void SaveProfileToCanvas(TFile* outFile, TProfile* prof, const std::string& plotdirectory) {
  if (!prof) {
    std::cerr << "[SKIP] Profile null: " << std::endl;
    return;
  }
  if (prof->GetEntries() < 10) {
    std::cerr << "[SKIP] Few entries (" << prof->GetEntries() << "): " <<prof->GetName() << std::endl;
    return;
  }
  // - compute global Y mean/RMS to identify bulk region
  double meanY = prof->GetMean(2);
  double rmsY  = prof->GetRMS(2);
  double nsigma = 2.0;
  int firstFitBin = -1;
  int lastFitBin  = -1;
  int goodBins    = 0;
  for (int i = 1; i <= prof->GetNbinsX(); ++i) {
    if (prof->GetBinEntries(i) < 5)
      continue;
    double y = prof->GetBinContent(i);
    if (fabs(y - meanY) > nsigma * rmsY)
      continue;
    if (firstFitBin == -1)
      firstFitBin = i;
    lastFitBin = i;
    goodBins++;
  }
  if (goodBins < 3) {
    std::cerr << "[SKIP] Too few valid bins after selection: " << prof->GetName() << std::endl;
    return;
  }
  double xmin = prof->GetXaxis()->GetBinLowEdge(firstFitBin);
  double xmax = prof->GetXaxis()->GetBinUpEdge(lastFitBin);
  if (xmin >= xmax) {
    std::cerr << "[SKIP] Bad fit range for " << prof->GetName() << std::endl;
    return;
  }
  TCanvas* c = new TCanvas(Form("c_%s", prof->GetName()), prof->GetName(), 600, 500);
  prof->Draw();
  DrawHeaderLabel(prof->GetName());
  c->SaveAs(Form("%s/%s.png", plotdirectory.c_str(), c->GetName()));
  outFile->cd();
  prof->Write();
  delete c;
}

TF1* FitAndSaveHisto(TFile* outFile, TH1F* histo, const std::string& plotdirectory, double nSigmaLow, double nSigmaUp, int saveFlag, FitType fitType) {
  if (!histo){
    std::cerr << "[SKIP] Histo null: " << std::endl;
    return nullptr;
  }
  if (histo->GetEntries()<10)
    {
      std::cerr << "[SKIP] Few entries " << histo->GetName() << std::endl;
      return nullptr;
    }
  outFile->cd();
  AutoRangeRMS(histo);
  
  int peakBin = histo->GetMaximumBin();   
  double peakX = histo->GetXaxis()->GetBinCenter(peakBin);
  double sigmaGuess = histo->GetRMS();
  double xmin = peakX - nSigmaLow * sigmaGuess;
  double xmax = peakX + nSigmaUp * sigmaGuess;
  // safety bounds
  if (xmin < histo->GetXaxis()->GetXmin())
    xmin = histo->GetXaxis()->GetXmin();
  if (xmax > histo->GetXaxis()->GetXmax())
    xmax = histo->GetXaxis()->GetXmax();
  if (xmin >= xmax) {
    std::cerr << "[SKIP] Bad range: " << histo->GetName() << std::endl;
    return nullptr;
  }
  const char* funcName = nullptr;
  const char* funcExpr = nullptr;
  switch (fitType) {
  case kGaussian:
    funcName = "gaus";
    funcExpr = "gaus";
    break;
  case kLandau:
    funcName = "landau";
    funcExpr = "landau";
    break;
  }
  TCanvas* c = new TCanvas(Form("c_%s", histo->GetName()), histo->GetName(), 600, 500);
  TF1* f = new TF1(Form("f_%s_%s", histo->GetName(), funcName), funcExpr, xmin, xmax);
  f->SetParameters(histo->GetMaximum(), peakX, 20);
  histo->Fit(f, "QRS");
  double ymax = histo->GetMaximum();
  histo->SetMaximum(1.2 * ymax);
  histo->Draw();

  if (fitType == kGaussian)
  {
    TLegend* leg = new TLegend(0.48,0.63,0.78,0.87);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.030);
    leg->AddEntry(f,"Gaussian fit","");

    leg->AddEntry((TObject*)0,Form("#mu = %.4f #pm %.4f",f->GetParameter(1),f->GetParError(1)),"");
    leg->AddEntry((TObject*)0,Form("#sigma = %.4f #pm %.4f",f->GetParameter(2),f->GetParError(2)),"");
    leg->AddEntry((TObject*)0,Form("Entries = %.0f",histo->GetEntries()),"");
    //leg->AddEntry((TObject*)0,Form("Mean = %.4f #pm %.3f",histo->GetMean(),histo->GetMeanError()),"");
    //leg->AddEntry((TObject*)0,Form("Std Dev = %.4f #pm %.3f",histo->GetStdDev(),histo->GetStdDevError()),"");
    //leg->AddEntry((TObject*)0,Form("#chi^{2}/NDF = %.1f / %d = %.2f",f->GetChisquare(),f->GetNDF(),f->GetNDF()>0 ? f->GetChisquare()/f->GetNDF() : 0.),"");
    leg->Draw();
}  

  DrawHeaderLabel(histo->GetName());
    CMS_lumi(c,0,11);
    c->Modified();
    c->Update();

  c->SaveAs(Form("%s/%s.png", plotdirectory.c_str(), c->GetName()));
  if (saveFlag == 1) {
    outFile->cd();
    histo->Write();
    f->Write();
  }
  delete c;
  return f;
}

TF1* FitAndSaveProfile(TFile* outFile, TProfile* prof, const std::string& plotdirectory, int saveFlag) {
  if (!prof) {
    std::cerr << "[SKIP] Profile null: " << std::endl;
    return nullptr;
  }
  if (prof->GetEntries() < 10) {
    std::cerr << "[SKIP] Few entries (" << prof->GetEntries() << "): " <<prof->GetName() << std::endl;
    return nullptr;
  }
  // - compute global Y mean/RMS to identify bulk region
  double meanY = prof->GetMean(2);
  double rmsY  = prof->GetRMS(2);
  double nsigma = 2.0;
  int firstFitBin = -1;
  int lastFitBin  = -1;
  int goodBins    = 0;
  for (int i = 1; i <= prof->GetNbinsX(); ++i) {
    if (prof->GetBinEntries(i) < 5)
      continue;
    double y = prof->GetBinContent(i);
    if (fabs(y - meanY) > nsigma * rmsY)
      continue;
    if (firstFitBin == -1)
      firstFitBin = i;
    lastFitBin = i;
    goodBins++;
  }
  if (goodBins < 3) {
    std::cerr << "[SKIP] Too few valid bins after selection: " << prof->GetName() << std::endl;
    return nullptr;
  }
  double xmin = prof->GetXaxis()->GetBinLowEdge(firstFitBin);
  double xmax = prof->GetXaxis()->GetBinUpEdge(lastFitBin);
  if (xmin >= xmax) {
    std::cerr << "[SKIP] Bad fit range for " << prof->GetName() << std::endl;
    return nullptr;
  }
  TCanvas* c = new TCanvas(Form("c_%s", prof->GetName()), prof->GetName(), 600, 500);
  TF1* f = new TF1(Form("f_%s", prof->GetName()), "pol1", xmin, xmax);
  prof->Fit(f, "QRS");
  prof->Draw();
  DrawHeaderLabel(prof->GetName());
  c->SaveAs(Form("%s/%s.png", plotdirectory.c_str(), c->GetName()));
  if (saveFlag == 1) {
    outFile->cd();
    prof->Write();
    f->Write();
  }
  delete c;
  return f;
}

bool PassSelection(ModuleEventWithRefClass* anEvent, double deltaTL, double deltaTR, double deltaTL_AveRef, double deltaTR_AveRef, std::map<std::string, std::map<int, std::vector<float>*> > &ranges, int index1, double energyL, double energyR)
{
    if (std::abs(deltaTL) > 5000 || std::abs(deltaTR) > 5000 || std::abs(deltaTL_AveRef) > 5000 || std::abs(deltaTR_AveRef) > 5000)
        return false;
    if (anEvent->totL < 0 || anEvent->totL > 25 || anEvent->totR < 0 || anEvent->totR > 25 || anEvent->totL_ref < 0 || anEvent->totL_ref > 25 || anEvent->totR_ref < 0 || anEvent->totR_ref > 25)
        return false;
    if (!ranges.at("L-R")[index1] || !ranges.at("L")[index1] || !ranges.at("R")[index1])
        return false;
    auto it = ranges.at("L-R").find(index1);
    if (it == ranges.at("L-R").end() || !it->second || it->second->size() < 2)
        return false;
    int energyBinAverage = FindBin(0.5 * (anEvent->energyL + anEvent->energyR), ranges.at("L-R")[index1]) + 1;
    if (energyBinAverage < 1)
        return false;
    double energyAve = 0.5*(energyL+energyR);   
    if (energyAve < ranges.at("L-R")[index1]->at(0) || energyAve > ranges.at("L-R")[index1]->at(1))
        return false;
    return true;
}

std::string GetQuantityFromFilename(const std::string& name)
{
    // name of the kind of c_<obj>_<quantity>_barXX...
    std::regex re("^c_[^_]+_(.+?)_bar");
    std::smatch match;
    if (!std::regex_search(name, match, re))
        return "UNKNOWN";
    std::string quantity = match[1];
    // remove vs_...
    size_t pos = quantity.find("vs_");
    if (pos != std::string::npos)
        quantity = quantity.substr(0, pos);
    // remove underscores
    while (!quantity.empty() && quantity.back() == '_')
        quantity.pop_back();
    return quantity;
}

void SortPlotsByQuantity(const std::string& plotDir)
{
    DIR* dir = opendir(plotDir.c_str());
    if (!dir) {
      std::cerr << "Cannot open directory: " << plotDir << std::endl;
      return; }
    struct dirent* entry;
    while ((entry = readdir(dir)) != nullptr)
    {
        std::string fileName = entry->d_name;
        if (fileName == "." || fileName == "..")
            continue;
        if (fileName.find(".png") == std::string::npos)
            continue;
        std::string quantity = GetQuantityFromFilename(fileName);
        std::string targetDir = plotDir + "/" + quantity;
        mkdir(targetDir.c_str(), 0755);
        std::string oldPath = plotDir + "/" + fileName;
        std::string newPath = targetDir + "/" + fileName;
        rename(oldPath.c_str(), newPath.c_str());
    }
    closedir(dir);
}


//--------------------------------------------------------------
 
void DrawHeaderLabel(const std::string& objName)
{
  std::regex re("bar([0-9]+)_Vov([0-9]+\\.[0-9]+)_th([0-9]+)");
  std::smatch match;

  if(!std::regex_search(objName, match, re))
    return;

  std::string bar = match[1];
  std::string vov = match[2];
  std::string th  = match[3];

  std::string side = "";

  if(objName.find("_eL_") != std::string::npos ||
     objName.find("_tL_") != std::string::npos ||
     objName.find("phaseL") != std::string::npos)
    side = "L";

  else if(objName.find("_eR_") != std::string::npos ||
          objName.find("_tR_") != std::string::npos ||
          objName.find("phaseR") != std::string::npos)
    side = "R";

  TLatex latex;
  latex.SetNDC();
  latex.SetTextAlign(22);     
  latex.SetTextSize(0.040);
  latex.SetTextColor(kRed+1);
  latex.DrawLatex(0.50,0.88,Form("Bar %s | V_{OV} = %s V | th = %s DAC",bar.c_str(),vov.c_str(),th.c_str()));
}



// ============= TProfile and TH2F in a same canvas =============
//========================================================================
/*
void SaveProfileOverlayToCanvas(
    TFile* outFile,
    TH2* histo2,
    TProfile* prof,
    const std::string& plotdirectory,
    TF1* fit,
    int saveFlag
)
*/

/* é buona solo test con quella dopo
void SaveProfileOverlayToCanvas(
    TFile* outFile,
    TH2* histo2,
    TProfile* prof,
    const std::string& plotdirectory,
    TF1* fit,
    int saveFlag,
    bool setXRangeRMS,
    double nRMSX
)
{
    if (!histo2 || !prof)
    {
        std::cerr << "[SKIP] Null pointer" << std::endl;
        return;
    }

    TCanvas* c = new TCanvas(Form("c_overlay_%s", histo2->GetName()),histo2->GetName(),1100,700);
    c->SetGridx();
    c->SetGridy();

    double meanY = histo2->GetMean(2);
    double rmsY  = histo2->GetRMS(2);
    histo2->GetYaxis()->SetRangeUser(meanY - 5.*rmsY,meanY + 5.*rmsY);
 
    // Optional restriction of the displayed X range
// to meanX +/- nRMSX * RMSX
if(setXRangeRMS)
{
    const double meanX = histo2->GetMean(1);
    const double rmsX  = histo2->GetRMS(1);

    if(std::isfinite(meanX) &&
       std::isfinite(rmsX) &&
       rmsX > 0.)
    {
        const double bookedXMin =
            histo2->GetXaxis()->GetXmin();

        const double bookedXMax =
            histo2->GetXaxis()->GetXmax();

        const double displayXMin =
            std::max(
                bookedXMin,
                meanX - nRMSX*rmsX
            );

        const double displayXMax =
            std::min(
                bookedXMax,
                meanX + nRMSX*rmsX
            );

        histo2->GetXaxis()->SetRangeUser(
            displayXMin,
            displayXMax
        );
    }
}



    histo2->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
    histo2->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());
    histo2->GetXaxis()->SetTitleSize(0.060);
    histo2->GetYaxis()->SetTitleSize(0.060);
    histo2->GetXaxis()->SetLabelSize(0.050);
    histo2->GetYaxis()->SetLabelSize(0.050);
    histo2->GetYaxis()->SetTitleOffset(1.15);
    histo2->Draw("COLZ");

    prof->SetMarkerStyle(20);
    prof->SetMarkerSize(0.9);
    prof->SetMarkerColor(kBlack);
    prof->SetLineColor(kBlack);

    prof->Draw("same");

    if (fit)
    {
        fit->SetLineColor(kRed+1);
        fit->SetLineWidth(3);
        fit->Draw("same");
    }

    DrawHeaderLabel(histo2->GetName());

    //TLegend* leg = new TLegend(0.15,0.75,0.40,0.88);
    //leg->SetBorderSize(0);
    //leg->SetFillStyle(0);
    //leg->AddEntry(prof,"TProfile","pl");

    //if (fit) leg->AddEntry(fit,"Fit","l");

    //leg->Draw();

    CMS_lumi(c,0,11);
    c->Modified();
    c->Update();    
    c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));

    if (saveFlag)
    {
        outFile->cd();
        histo2->Write();
        prof->Write();

        if (fit) fit->Write();
    }

    //delete leg;
    delete c;
}



*/


void SaveProfileOverlayToCanvas(
    TFile* outFile,
    TH2* histo2,
    TProfile* prof,
    const std::string& plotdirectory,
    TF1* fit,
    int saveFlag,
    bool setXRangeRMS,
    double nRMSX
)
{
    if (!histo2 || !prof)
    {
        std::cerr << "[SKIP] Null pointer" << std::endl;
        return;
    }

    TCanvas* c = new TCanvas(Form("c_overlay_%s",histo2->GetName()),histo2->GetName(),1100,700);

    c->SetGridx();
    c->SetGridy();

    double meanY = histo2->GetMean(2);
    double rmsY  = histo2->GetRMS(2);

    histo2->GetYaxis()->SetRangeUser(meanY-5.*rmsY,meanY+5.*rmsY);

    // Optional restriction of the displayed X range to meanX +/- nRMSX * RMSX
    if(setXRangeRMS)
    {
        const double meanX = histo2->GetMean(1);
        const double rmsX  = histo2->GetRMS(1);

        if(std::isfinite(meanX) && std::isfinite(rmsX) && rmsX > 0.)
        {
            const double bookedXMin = histo2->GetXaxis()->GetXmin();
            const double bookedXMax = histo2->GetXaxis()->GetXmax();

            const double displayXMin = std::max(bookedXMin,meanX-nRMSX*rmsX);
            const double displayXMax = std::min(bookedXMax,meanX+nRMSX*rmsX);

            histo2->GetXaxis()->SetRangeUser(displayXMin,displayXMax);
        }
    }

    histo2->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
    histo2->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

    histo2->GetXaxis()->SetTitleSize(0.060);
    histo2->GetYaxis()->SetTitleSize(0.060);
    histo2->GetXaxis()->SetLabelSize(0.050);
    histo2->GetYaxis()->SetLabelSize(0.050);
    histo2->GetYaxis()->SetTitleOffset(1.15);

    // Save current ROOT style options
    const int oldOptFit  = gStyle->GetOptFit();
    const int oldOptStat = gStyle->GetOptStat();

    // Show fit parameters, errors, chi2/ndf and probability
    gStyle->SetOptFit(1111);
    gStyle->SetOptStat(0);

    histo2->Draw("COLZ");

    prof->SetMarkerStyle(20);
    prof->SetMarkerSize(0.9);
    prof->SetMarkerColor(kBlack);
    prof->SetLineColor(kBlack);
    prof->SetStats(kTRUE);

    // ROOT generates the fit box only if the TF1 is associated with the profile
    bool fitAlreadyAttached = false;

    if(fit)
    {
        fitAlreadyAttached = (prof->GetListOfFunctions()->FindObject(fit) != nullptr);

        if(!fitAlreadyAttached)
            prof->GetListOfFunctions()->Add(fit);

        fit->SetLineColor(kRed+1);
        fit->SetLineWidth(3);
    }

    prof->Draw("same");

    if(fit)
        fit->Draw("same");

    DrawHeaderLabel(histo2->GetName());

    CMS_lumi(c,0,11);

    // Force creation of the ROOT statistics/fit box
    c->Modified();
    c->Update();

    if(fit)
    {
        TPaveStats* stats = dynamic_cast<TPaveStats*>(prof->GetListOfFunctions()->FindObject("stats"));

        if(stats)
        {
            stats->SetX1NDC(0.60);
            stats->SetX2NDC(0.88);
            stats->SetY1NDC(0.62);
            stats->SetY2NDC(0.88);

            stats->SetTextFont(42);
            stats->SetTextSize(0.030);
            stats->SetBorderSize(1);
            stats->SetFillColor(0);

            stats->Draw();
        }
    }

    c->Modified();
    c->Update();

    c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));

    if(saveFlag)
    {
        outFile->cd();

        histo2->Write();
        prof->Write();

        if(fit)
            fit->Write();
    }

    // Remove the temporary association to avoid modifying the profile permanently
    if(fit && !fitAlreadyAttached)
        prof->GetListOfFunctions()->Remove(fit);

    // Restore previous ROOT style
    gStyle->SetOptFit(oldOptFit);
    gStyle->SetOptStat(oldOptStat);

    delete c;
}













// ============= For Amplitude walk correction Profile Fit =============
//======================================================================
TF1* FitAndSaveAmplitudeWalkProfile(
    TFile* outFile,
    TProfile* prof,
    const std::string& plotdirectory,
    double energyMin,
    int polOrder,
    int minEntriesPerBin,
    double outlierNSigma,
    int saveFlag
)
{
  if (!prof)
  {
    std::cerr << "[SKIP] Profile null" << std::endl;
    return nullptr;
  }

  if (prof->GetEntries() < 10)
  {
    std::cerr << "[SKIP] Few entries: "<< prof->GetName()<< std::endl;
    return nullptr;
  }

  // =====================================================
  // Build graph from profile
  // =====================================================

  std::vector<double> vx;
  std::vector<double> vy;
  std::vector<double> vex;
  std::vector<double> vey;

  for (int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if (prof->GetBinEntries(i) < minEntriesPerBin) continue;

    double x = prof->GetBinCenter(i);

    if (x < energyMin) continue;

    double y  = prof->GetBinContent(i);
    double ey = prof->GetBinError(i);

    if (ey <= 0.) continue;

    vx.push_back(x);
    vy.push_back(y);
    vex.push_back(0.);
    vey.push_back(ey);
  }

  if (vx.size() < 5)
  {
    std::cerr << "[SKIP] Too few good bins: " << prof->GetName() << std::endl;
    return nullptr;
  }

  TGraphErrors* gr =new TGraphErrors(vx.size(),vx.data(),vy.data(),vex.data(),vey.data());
  // =====================================================
  // Full profile range
  // =====================================================
  double xminProfile = prof->GetXaxis()->GetXmin();
  double xmaxProfile = prof->GetXaxis()->GetXmax();

  // =====================================================
  // First fit
  // =====================================================
  TF1* f1 = new TF1(Form("f1_%s",prof->GetName()),Form("pol%d",polOrder),energyMin,xmaxProfile);
  gr->Fit(f1,"Q");

  // =====================================================
  // Residual RMS
  // =====================================================
  std::vector<double> residuals;

  for (int i = 0; i < gr->GetN(); ++i)
  {
    double x,y;
    gr->GetPoint(i,x,y);
    residuals.push_back(y - f1->Eval(x));
  } 

  double meanRes = 0.;

  for (auto r : residuals)
    meanRes += r;

  meanRes /= residuals.size();
  double rmsRes = 0.;

  for (auto r : residuals)
    rmsRes += (r-meanRes)*(r-meanRes);

  rmsRes /= residuals.size();
  rmsRes = sqrt(rmsRes);

  // =====================================================
  // Build cleaned + rejected graphs
  // =====================================================
  std::vector<double> vxClean;
  std::vector<double> vyClean;
  std::vector<double> vexClean;
  std::vector<double> veyClean;

  std::vector<double> vxReject;
  std::vector<double> vyReject;
  std::vector<double> vexReject;
  std::vector<double> veyReject;

  for (int i = 0; i < gr->GetN(); ++i)
  {
    double x,y;
    gr->GetPoint(i,x,y);

    double residual = y - f1->Eval(x);

    bool keep = fabs(residual-meanRes) <= outlierNSigma*rmsRes;

    if (keep)
    {
      vxClean.push_back(x);
      vyClean.push_back(y);
      vexClean.push_back(0.);
      veyClean.push_back(gr->GetErrorY(i));
    }
    else
    {
      vxReject.push_back(x);
      vyReject.push_back(y);
      vexReject.push_back(0.);
      veyReject.push_back(gr->GetErrorY(i));
    }
  }

  if (vxClean.size() < 5)
  {
    std::cerr << "[SKIP] Too many outliers removed: "<< prof->GetName()<< std::endl;
    delete gr;
    delete f1;
    return nullptr;
  }

  TGraphErrors* grClean = new TGraphErrors(vxClean.size(),vxClean.data(),vyClean.data(),vexClean.data(),veyClean.data());
//  TGraphErrors* grReject = new TGraphErrors(vxReject.size(),vxReject.data(),vyReject.data(),vexReject.data(),veyReject.data());

  // =====================================================
  // Final fit
  // =====================================================
  double fitXMin = *std::min_element(vxClean.begin(),vxClean.end());
  double fitXMax = *std::max_element(vxClean.begin(),vxClean.end());
  //double fitXMax = 500; per test per amplitude walk vs position
  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);
  
  TF1* fFinal = new TF1(Form("f_%s",prof->GetName()),Form("pol%d",polOrder),fitXMin,fitXMax);
  grClean->Fit(fFinal,"QRS");

  // =====================================================
  // Style
  // =====================================================

  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  grClean->SetMarkerStyle(20);
  grClean->SetMarkerSize(1.2);
  grClean->SetMarkerColor(kRed);
  grClean->SetLineColor(kRed);

  fFinal->SetLineColor(kBlue+1);
  fFinal->SetLineWidth(3);

  // =====================================================
  // Determine Y range from FULL profile
  // =====================================================
  double ymin =  1.e9;
  double ymax = -1.e9;

  for (int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if (prof->GetBinEntries(i) <= 0) continue;

    double y = prof->GetBinContent(i);
    ymin = std::min(ymin,y);
    ymax = std::max(ymax,y);
  }

  double margin = 0.15*(ymax-ymin);
  if( margin <= 0. ) margin = 1.;
 
  // =====================================================
  // Draw
  // =====================================================
  TCanvas* c = new TCanvas(Form("c_%s",prof->GetName()),prof->GetName(),1000,700);

  c->SetTickx(1);      
  c->SetTicky(1);

  TH1F* frame =c->DrawFrame(xminProfile,ymin-margin,xmaxProfile,ymax+margin);
  frame->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());
  
  prof->Draw("PE SAME");
  //if (grReject->GetN() > 0) grReject->Draw("P SAME");
  grClean->Draw("P SAME"); 
  fFinal->Draw("SAME");
  DrawHeaderLabel(prof->GetName());


  // =====================================================
  // Fit quality
  // =====================================================

  const double chi2 = fFinal->GetChisquare();
  const int ndf = fFinal->GetNDF();
  const double chi2ndf =(ndf > 0) ? chi2/static_cast<double>(ndf) :0.;

  // =====================================================
  // Legend
  // =====================================================

  TLegend* leg = new TLegend(0.45,0.60,0.82,0.84);
 
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.028);

  // Data entries
  leg->AddEntry(prof,"TProfile (all bins)","p");
  leg->AddEntry(grClean,"Used in fit","p");
 
  // =====================================================
  // Fit entry
  // =====================================================
 
  if(polOrder == 1 && fFinal->GetNpar() >= 2)
  {
    const double p0 = fFinal->GetParameter(0);
    const double p1 = fFinal->GetParameter(1);
    
    //leg->AddEntry(fFinal,Form("Fit: pol1  (p_{1} = %.4g #pm %.2g, p_{0} = %.4g #pm %.2g)",fFinal->GetParameter(1),fFinal->GetParError(1),fFinal->GetParameter(0),fFinal->GetParError(0)),"");

    leg->AddEntry(fFinal, "Fit: pol1", "");
    leg->AddEntry((TObject*)0,Form("p_{1} = %.4g #pm %.2g",fFinal->GetParameter(1),fFinal->GetParError(1)),"");
    leg->AddEntry((TObject*)0,Form("p_{0} = %.4g #pm %.2g",fFinal->GetParameter(0),fFinal->GetParError(0)),"");

}
else
{
  /*
   * Generic fallback for polynomial orders different
   * from one.
   */
  leg->AddEntry( fFinal, Form( "Fit: pol%d",polOrder),"l");
}

// =====================================================
// Chi2/NDF entry
//
// A null object is used because this is text only.
// =====================================================

leg->AddEntry(static_cast<TObject*>(nullptr),Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf, chi2ndf),"");
leg->Draw();

  CMS_lumi(c,0,11);
  c->Modified();
  c->Update();
  c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));


  // =====================================================
  // Save
  // =====================================================
  if (saveFlag)
  {
    outFile->cd();
    prof->Write();
    gr->Write(Form("grAll_%s",prof->GetName()));
    grClean->Write(Form("grFit_%s",prof->GetName()));
    //grReject->Write(Form("grRejected_%s",prof->GetName()));
    fFinal->Write();
  }

  delete leg;
  delete c;
  delete f1;
  delete gr;

  return fFinal;
}
//============================================================================


TF1* FitAndSaveAmplitudeWalkProfile_v2(
    TFile* outFile,
    TProfile* prof,
    double energyMin,
    double energyMax,
    bool saveFlag,
    FitModel model
)
{
  if (!prof)
  {
    std::cerr << "[SKIP] Null profile\n";
    return nullptr;
  }

  if (prof->GetEntries() < 10)
  {
    std::cerr << "[SKIP] Too few entries: " << prof->GetName() << "\n";
    return nullptr;
  }

  // ================================
  // Build TGraphErrors from profile
  // ================================
  std::vector<double> x, y, ex, ey;

  for (int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if (prof->GetBinEntries(i) < 5) continue;

    double xi = prof->GetBinCenter(i);
    if (xi < energyMin || xi > energyMax) continue;

    double yi = prof->GetBinContent(i);
    double eyi = prof->GetBinError(i);

    if (eyi <= 0) continue;

    x.push_back(xi);
    y.push_back(yi);
    ex.push_back(0.);
    ey.push_back(eyi);
  }

  if (x.size() < 5)
  {
    std::cerr << "[SKIP] Too few valid bins\n";
    return nullptr;
  }

  TGraphErrors* gr = new TGraphErrors(x.size(), x.data(), y.data(), ex.data(), ey.data());

  // ================================
  // Choose fit function (HARD CODED)
  // ================================
  TF1* f = nullptr;

  if (model == kExpDecay)
  {
    // a * exp(-b x)
    f = new TF1(Form("f_exp_%s", prof->GetName()),
                "[0]*TMath::Exp(-[1]*x) + [2]*x + [3]",
                energyMin, energyMax);

    //f->SetParameters(1.0, 0.001);
    //f->SetParameters(-200, 0.03, -1.0, -1200);
    double C = -1.;
double D = y.back();

if (x.size() > 10)
{
    int iTail = 0.8*x.size();

    double x1 = x[iTail];
    double y1 = y[iTail];

    double x2 = x.back();
    double y2 = y.back();

    C = (y2-y1)/(x2-x1);
    D = y2 - C*x2;
}

double A =
    y.front()
    - (C*x.front()+D);

double tau =
    0.2*(energyMax-energyMin);

double B = 1./tau;

f->SetParameters(A,B,C,D);

f->SetParLimits(1,1e-5,1.);
  }
  else if (model == kInvSqrt)
  {
    // a / sqrt(x)
    f = new TF1(Form("f_isqrt_%s", prof->GetName()),
                "[0]/TMath::Sqrt(x)",
                energyMin, energyMax);

    f->SetParameter(0, 2.0);
  }

  // ================================
  // Fit
  // ================================
  gr->Fit(f, "Q");

  // ================================
  // Style + plot
  // ================================
  TCanvas* c = new TCanvas(Form("c_%s", prof->GetName()),
                           prof->GetName(),
                           900, 700);

  c->SetGrid();

  gr->SetMarkerStyle(20);
  gr->SetMarkerSize(0.8);
  gr->SetMarkerColor(kBlack);

  f->SetLineColor(kRed);
  f->SetLineWidth(2);

  gr->Draw("AP");
  f->Draw("SAME");

  gr->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  gr->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

  // ================================
  // Save
  // ================================
  if (saveFlag && outFile)
  {
    outFile->cd();
    prof->Write();
    gr->Write(Form("gr_%s", prof->GetName()));
    f->Write();
  }

  c->SaveAs(Form("fit_%s.png", prof->GetName()));

  delete c;
  delete gr;

  return f;
}



void UpdateT1FineMap(
    std::map<int,T1FineRangeInfo>& myMap,
    int vth,
    int barID,
    int side,
    unsigned short tacID,
    unsigned short t1fine,
    float qT1
)
{
  int key = 10000*vth + 100*barID + 10*side + tacID;

  auto& info = myMap[key];

  if(t1fine < info.t1fineMin)
  {
    info.t1fineMin = t1fine;
    info.qT1AtMin  = qT1;
  }

  if(t1fine > info.t1fineMax)
  {
    info.t1fineMax = t1fine;
    info.qT1AtMax  = qT1;
  }
}




void SaveT1FineMapToTxt(
    const std::map<int,T1FineRangeInfo>& myMap,
    const std::string& outDir
)
{
  std::map<int,std::ofstream> files;

  for(const auto& it : myMap)
  {
    int key = it.first;

    int vth   = key / 10000;
    int barID = (key % 10000) / 100;
    int side  = (key % 100) / 10;
    int tacID = key % 10;

    if(files.find(vth) == files.end())
    {
      std::string fileName =
        Form("%s/DUT_t1fine_ranges_th%02d.txt",
             outDir.c_str(),
             vth);

      files[vth].open(fileName);

      files[vth]
        << "# bar\t"
        << "side\t"
        << "tacID\t"
        << "t1fineMin\t"
        << "t1fineMax\t"
        << "qT1AtMin\t"
        << "qT1AtMax\n";
    }

    const auto& info = it.second;

    files[vth]
      << barID << "\t"
      << (side==0 ? "L" : "R") << "\t"
      << tacID << "\t"
      << info.t1fineMin << "\t"
      << info.t1fineMax << "\t"
      << info.qT1AtMin << "\t"
      << info.qT1AtMax
      << "\n";
  }
}




void UpdateT1FineMap_REF(
    std::map<int,T1FineRangeInfo>& myMap,
    int vth,
    int side,
    unsigned short tacID,
    unsigned short t1fine,
    float qT1
)
{
  int key = 1000*vth + 10*side + tacID;

  auto& info = myMap[key];

  if(t1fine < info.t1fineMin)
  {
    info.t1fineMin = t1fine;
    info.qT1AtMin  = qT1;
  }

  if(t1fine > info.t1fineMax)
  {
    info.t1fineMax = t1fine;
    info.qT1AtMax  = qT1;
  }
}




void SaveT1FineMapToTxt_REF(const std::map<int,T1FineRangeInfo>& myMap,const std::string& outDir)
{
  std::map<int,std::ofstream> files;

  for(const auto& it : myMap)
  {
    int key = it.first;

    int vth   = key / 1000;
    int side  = (key % 1000) / 10;
    int tacID = key % 10;

    if(files.find(vth) == files.end())
    {
      std::string fileName = Form("%s/REF_t1fine_ranges_th%02d.txt",outDir.c_str(),vth);

      files[vth].open(fileName);

      files[vth]
        << "# side\t"
        << "tacID\t"
        << "t1fineMin\t"
        << "t1fineMax\t"
        << "qT1AtMin\t"
        << "qT1AtMax\n";
    }

    const auto& info = it.second;

    files[vth]
      << (side==0 ? "L" : "R") << "\t"
      << tacID << "\t"
      << info.t1fineMin << "\t"
      << info.t1fineMax << "\t"
      << info.qT1AtMin << "\t"
      << info.qT1AtMax
      << "\n";
  }
}








bool ReadTBTOffsets(
    const std::string& fileName,
    TBTOffsetMap& offsetMap)
{
  offsetMap.clear();

  std::ifstream inputFile(fileName);

  if(!inputFile.is_open())
  {
    std::cerr
      << "[ReadTBTOffsets] Cannot open TBT offset file: "
      << fileName
      << std::endl;

    return false;
  }

  std::string line;
  int lineNumber = 0;

  while(std::getline(inputFile,line))
  {
    ++lineNumber;

    // Skip empty lines
    if(line.empty())
      continue;

    // Skip comment/header lines
    if(line.front() == '#')
      continue;

    std::istringstream stream(line);

    int barID = -1;
    std::string side;

    /*
     * These quantities are retained in the calibration file
     * but are not currently needed by the analysis.
     */
    int ith2 = -1;
    double Vov = 0.;
    int energyBin = -1;

    double mean = 0.;
    double meanError = 0.;
    double sigma = 0.;
    double sigmaError = 0.;

    if(!(stream
         >> barID
         >> side
         >> ith2
         >> Vov
         >> energyBin
         >> mean
         >> meanError
         >> sigma
         >> sigmaError))
    {
      std::cerr
        << "[ReadTBTOffsets] Invalid line "
        << lineNumber
        << ": "
        << line
        << std::endl;

      continue;
    }

    if(barID < 0 || barID > 15)
    {
      std::cerr
        << "[ReadTBTOffsets] Invalid bar ID at line "
        << lineNumber
        << ": "
        << barID
        << std::endl;

      continue;
    }

    if(side != "L" && side != "R")
    {
      std::cerr
        << "[ReadTBTOffsets] Invalid side at line "
        << lineNumber
        << ": "
        << side
        << std::endl;

      continue;
    }

    if(!std::isfinite(mean))
    {
      std::cerr
        << "[ReadTBTOffsets] Non-finite Gaussian mean at line "
        << lineNumber
        << std::endl;

      continue;
    }

    const std::pair<int,std::string> key =
      std::make_pair(barID,side);

    if(offsetMap.count(key))
    {
      std::cerr
        << "[ReadTBTOffsets] Duplicate entry for bar "
        << barID
        << ", side "
        << side
        << ". The latest value will be used."
        << std::endl;
    }

    offsetMap[key] = mean;
  }

  inputFile.close();

  if(offsetMap.empty())
  {
    std::cerr
      << "[ReadTBTOffsets] No valid offsets found in: "
      << fileName
      << std::endl;

    return false;
  }

  std::cout
    << "[ReadTBTOffsets] Loaded "
    << offsetMap.size()
    << " TBT offsets from: "
    << fileName
    << std::endl;

  return true;
}




// ==========================================================
// Read slope-vs-energy lookup parameters
// ==========================================================

bool ReadSlopeLookupParameters(
    const std::string& fileName,
    SlopeLookupMap& slopeLookupMap
)
{
  slopeLookupMap.clear();

  std::ifstream inputFile(fileName);

  if(!inputFile.is_open())
  {
    std::cerr
      << "[ReadSlopeLookupParameters] ERROR: cannot open file:\n"
      << fileName
      << std::endl;

    return false;
  }


  std::string line;

  int nLoaded = 0;


  while(std::getline(inputFile,line))
  {
    // Skip empty lines
    if(line.empty())
      continue;

    // Skip comments
    if(line[0] == '#')
      continue;

    // Skip header
    if(line.rfind("bar",0) == 0)
      continue;


    std::istringstream ss(line);


    int barID;
    std::string side;
    int ith2;
    double Vov;
    int energyBin;
    int nPoints;

    double fitEmin;
    double fitEmax;

    double p0;
    double p0Error;

    double p1;
    double p1Error;

    double chi2;
    double ndf;
    double chi2ndf;


    if(!(ss
         >> barID
         >> side
         >> ith2
         >> Vov
         >> energyBin
         >> nPoints
         >> fitEmin
         >> fitEmax
         >> p0
         >> p0Error
         >> p1
         >> p1Error
         >> chi2
         >> ndf
         >> chi2ndf))
    {
      std::cerr
        << "[ReadSlopeLookupParameters] WARNING: corrupted line:\n"
        << line
        << std::endl;

      continue;
    }


    if(side != "L" && side != "R")
    {
      std::cerr
        << "[ReadSlopeLookupParameters] WARNING: invalid side "
        << side
        << " for bar "
        << barID
        << std::endl;

      continue;
    }


    if(!std::isfinite(p0) || !std::isfinite(p1))
    {
      std::cerr
        << "[ReadSlopeLookupParameters] WARNING: invalid fit parameters "
        << "for bar "
        << barID
        << " side "
        << side
        << " ith2 "
        << ith2
        << std::endl;

      continue;
    }


    const int Vov100 =
      static_cast<int>(
        std::lround(100.*Vov)
      );


    const SlopeLookupKey key =
      std::make_tuple(
        barID,
        side,
        ith2,
        Vov100,
        energyBin
      );


    SlopeLookupParameters parameters;

    parameters.nPoints = nPoints;

    parameters.fitEmin = fitEmin;
    parameters.fitEmax = fitEmax;

    parameters.p0 = p0;
    parameters.p0Error = p0Error;

    parameters.p1 = p1;
    parameters.p1Error = p1Error;

    parameters.chi2 = chi2;
    parameters.ndf = ndf;
    parameters.chi2ndf = chi2ndf;


    if(slopeLookupMap.count(key))
    {
      std::cerr
        << "[ReadSlopeLookupParameters] WARNING: duplicate entry for "
        << "bar " << barID
        << " side " << side
        << " ith2 " << ith2
        << " Vov " << Vov
        << " energyBin " << energyBin
        << " -> replacing previous entry"
        << std::endl;
    }


    slopeLookupMap[key] = parameters;

    ++nLoaded;
  }


  inputFile.close();


  std::cout
    << "[ReadSlopeLookupParameters] Loaded "
    << nLoaded
    << " slope lookup parametrizations from:\n"
    << fileName
    << std::endl;


  return (nLoaded > 0);
}



// ==========================================================
// Retrieve slope-vs-energy lookup parameters
// ==========================================================

bool GetSlopeLookupParameters(
    const SlopeLookupMap& slopeLookupMap,
    int barID,
    const std::string& side,
    int ith2,
    double Vov,
    int energyBin,
    SlopeLookupParameters& parameters
)
{
  const int Vov100 =
    static_cast<int>(
      std::lround(100.*Vov)
    );


  const SlopeLookupKey key =
    std::make_tuple(
      barID,
      side,
      ith2,
      Vov100,
      energyBin
    );


  const auto iterator =
    slopeLookupMap.find(key);


  if(iterator == slopeLookupMap.end())
    return false;


  parameters = iterator->second;

  return true;
}







bool ReadRefinedAWCMeanPayload(
    const std::string& fileName,
    const std::vector<int>& selectedBars,
    RefinedAWCMeanMap& meanMap)
{
  meanMap.clear();

  std::ifstream inputFile(fileName);

  if(!inputFile.is_open())
  {
    std::cerr
      << "[ReadRefinedAWCMeanPayload] Cannot open file: "
      << fileName
      << std::endl;

    return false;
  }


  struct Accumulator
  {
    double sumAll = 0.;
    double sumL = 0.;
    double sumR = 0.;

    int nAll = 0;
    int nL = 0;
    int nR = 0;
  };


  std::map<RefinedAWCMeanKey,Accumulator> accumulators;

  std::string line;


  while(std::getline(inputFile,line))
  {
    if(line.empty())
      continue;

    if(line.front() == '#')
      continue;

    if(line.rfind("bar",0) == 0)
      continue;


    std::istringstream stream(line);

    int barID = -1;
    std::string side;
    int ith2 = -1;
    double Vov = 0.;
    int energyBin = -1;
    double refinedAWC = 0.;


    // Only the first six columns are needed.
    if(!(stream
         >> barID
         >> side
         >> ith2
         >> Vov
         >> energyBin
         >> refinedAWC))
    {
      continue;
    }


    bool selectedBar = false;

    for(const int bar : selectedBars)
    {
      if(bar == barID)
      {
        selectedBar = true;
        break;
      }
    }

    if(!selectedBar)
      continue;


    if(side != "L" && side != "R")
      continue;

    if(!std::isfinite(refinedAWC))
      continue;


    const int Vov100 =
      static_cast<int>(
        std::lround(100.*Vov)
      );


    const RefinedAWCMeanKey key =
      std::make_tuple(
        ith2,
        Vov100,
        energyBin
      );


    Accumulator& acc =
      accumulators[key];


    acc.sumAll += refinedAWC;
    ++acc.nAll;


    if(side == "L")
    {
      acc.sumL += refinedAWC;
      ++acc.nL;
    }
    else
    {
      acc.sumR += refinedAWC;
      ++acc.nR;
    }
  }


  for(const auto& item : accumulators)
  {
    RefinedAWCMeanInfo info;

    const Accumulator& acc =
      item.second;


    info.nAll = acc.nAll;
    info.nL = acc.nL;
    info.nR = acc.nR;


    if(acc.nAll > 0)
      info.meanAll = acc.sumAll/acc.nAll;

    if(acc.nL > 0)
      info.meanL = acc.sumL/acc.nL;

    if(acc.nR > 0)
      info.meanR = acc.sumR/acc.nR;


    meanMap[item.first] = info;


    const int ith2 =
      std::get<0>(item.first);

    const int Vov100 =
      std::get<1>(item.first);

    const int energyBin =
      std::get<2>(item.first);


    std::cout
      << "[Refined AWC] ith2=" << ith2
      << " Vov=" << Vov100/100.
      << " energyBin=" << energyBin
      << " N=" << info.nAll
      << " meanAll=" << info.meanAll << " uA"
      << " meanL=" << info.meanL << " uA"
      << " meanR=" << info.meanR << " uA"
      << std::endl;
  }


  return !meanMap.empty();
}


bool GetRefinedAWCMeanInfo(
    const RefinedAWCMeanMap& meanMap,
    const int ith2,
    const double Vov,
    const int energyBin,
    RefinedAWCMeanInfo& info)
{
  const int Vov100 =
    static_cast<int>(
      std::lround(100.*Vov)
    );


  const RefinedAWCMeanKey key =
    std::make_tuple(
      ith2,
      Vov100,
      energyBin
    );


  const auto iterator =
    meanMap.find(key);


  if(iterator == meanMap.end())
    return false;


  info = iterator->second;

  return true;
}


/*


// ============================================================================
// White-inspired ENERGY-ONLY amplitude-walk fit
//
// Target functional family:
//
//   DeltaT_raw(E) = q0 + A/(E + E0)
//
// Directly fitting (q0,A,E0) is numerically ill-conditioned when the measured
// profile is close to linear, because the linear limit corresponds to
// |E0| -> infinity.
//
// We therefore fit the EXACTLY EQUIVALENT pivot parametrization:
//
//   f(E) = yP + mP*(E-EP)/(1 + kappa*(E-EP))
//
// with:
//
//   kappa = 1/(EP + E0)
//   E0    = 1/kappa - EP
//   A     = -mP/kappa^2
//   q0    = yP + mP/kappa
//
// The advantage is that kappa -> 0 is a perfectly regular limit:
//   f(E) -> yP + mP*(E-EP)
//
// so a nearly-linear DeltaT(E) profile does not make MINUIT chase E0 -> infinity.
//
// No slope or slope-LUT information is used.
// ============================================================================

TF1* FitAndSaveAmplitudeWalkProfile_WhiteEnergy(TFile* outFile,TProfile* prof,const std::string& plotdirectory,double energyMin,int minEntriesPerBin,double outlierNSigma,int saveFlag)
{
  if(!prof) { std::cerr << "[SKIP] Profile null" << std::endl; return nullptr; }
  if(prof->GetEntries() < 10) { std::cerr << "[SKIP] Few entries: " << prof->GetName() << std::endl; return nullptr; }

  std::vector<double> vx;
  std::vector<double> vy;
  std::vector<double> vex;
  std::vector<double> vey;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) < minEntriesPerBin) continue;
    const double x = prof->GetBinCenter(i);
    if(x < energyMin) continue;
    const double y = prof->GetBinContent(i);
    const double ey = prof->GetBinError(i);
    if(!std::isfinite(y) || !std::isfinite(ey) || ey <= 0.) continue;
    vx.push_back(x);
    vy.push_back(y);
    vex.push_back(0.);
    vey.push_back(ey);
  }

  if(vx.size() < 5) { std::cerr << "[SKIP] Too few good bins: " << prof->GetName() << std::endl; return nullptr; }

  TGraphErrors* gr = new TGraphErrors(vx.size(),vx.data(),vy.data(),vex.data(),vey.data());

  const double xminProfile = prof->GetXaxis()->GetXmin();
  const double xmaxProfile = prof->GetXaxis()->GetXmax();
  const double fitXMinFirst = *std::min_element(vx.begin(),vx.end());
  const double fitXMaxFirst = *std::max_element(vx.begin(),vx.end());

  auto FitStableWhiteModel = [&](TGraphErrors* graph,const std::string& fitName,double fitXMin,double fitXMax)->TF1*
  {
    if(!graph || graph->GetN() < 5) return nullptr;

    double ePivot = 0.;
    for(int i = 0; i < graph->GetN(); ++i) { double x = 0.; double y = 0.; graph->GetPoint(i,x,y); ePivot += x; }
    ePivot /= static_cast<double>(graph->GetN());

    TF1 fLinear(Form("%s_linearSeed",fitName.c_str()),"pol1",fitXMin,fitXMax);
    TFitResultPtr linearResult = graph->Fit(&fLinear,"QRSN");

    double mSeed = fLinear.GetParameter(1);
    double yPivotSeed = fLinear.Eval(ePivot);

    if(!std::isfinite(mSeed)) mSeed = 0.;
    if(!std::isfinite(yPivotSeed))
    {
      double ySum = 0.;
      for(int i = 0; i < graph->GetN(); ++i) { double x = 0.; double y = 0.; graph->GetPoint(i,x,y); ySum += y; }
      yPivotSeed = ySum/static_cast<double>(graph->GetN());
    }

    const double dMin = fitXMin-ePivot;
    const double dMax = fitXMax-ePivot;
    const double kappaMin = (dMax > 0.) ? -0.95/dMax : -1.e-3;
    const double kappaMax = (dMin < 0.) ? 0.95/(-dMin) : 1.e-3;

    std::vector<double> kappaSeeds;
    kappaSeeds.push_back(0.);
    kappaSeeds.push_back(0.20*kappaMax);
    kappaSeeds.push_back(0.50*kappaMax);
    kappaSeeds.push_back(0.80*kappaMax);
    kappaSeeds.push_back(0.20*kappaMin);
    kappaSeeds.push_back(0.50*kappaMin);
    kappaSeeds.push_back(0.80*kappaMin);

    TF1* bestFit = nullptr;
    double bestChi2Ndf = std::numeric_limits<double>::max();
    int bestStatus = 999;
    int bestCovStatus = -1;

    for(size_t iSeed = 0; iSeed < kappaSeeds.size(); ++iSeed)
    {
      TF1* candidate = new TF1(Form("%s_try%zu",fitName.c_str(),iSeed),"[0]+[1]*(x-[3])/(1.+[2]*(x-[3]))",fitXMin,fitXMax);
      candidate->SetParNames("yPivot","mPivot","kappa","EPivot");
      candidate->SetParameters(yPivotSeed,mSeed,kappaSeeds[iSeed],ePivot);
      candidate->FixParameter(3,ePivot);
      candidate->SetParLimits(2,kappaMin,kappaMax);

      TFitResultPtr result = graph->Fit(candidate,"QRSN");
      const int status = static_cast<int>(result);
      const int covStatus = result.Get() ? result->CovMatrixStatus() : -1;
      const int ndf = candidate->GetNDF();
      const double chi2 = candidate->GetChisquare();
      const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : std::numeric_limits<double>::max();
      const bool finiteParameters = std::isfinite(candidate->GetParameter(0)) && std::isfinite(candidate->GetParameter(1)) && std::isfinite(candidate->GetParameter(2));
      const bool usableFit = ndf > 0 && std::isfinite(chi2Ndf) && finiteParameters;

      if(usableFit && status == 0 && chi2Ndf < bestChi2Ndf)
      {
        if(bestFit) delete bestFit;
        bestFit = candidate;
        bestChi2Ndf = chi2Ndf;
        bestStatus = status;
        bestCovStatus = covStatus;
      }
      else
      {
        delete candidate;
      }
    }

    if(!bestFit)
    {
      std::cerr << "[WhiteEnergyFit] No converged multi-start solution for " << graph->GetName() << " in [" << fitXMin << "," << fitXMax << "] ADC" << std::endl;
      return nullptr;
    }

    TF1* outputFit = dynamic_cast<TF1*>(bestFit->Clone(fitName.c_str()));
    delete bestFit;

    TFitResultPtr finalResult = graph->Fit(outputFit,"QRSN");
    const int finalStatus = static_cast<int>(finalResult);
    const int finalCovStatus = finalResult.Get() ? finalResult->CovMatrixStatus() : -1;

    std::cout << "[WhiteEnergyFit] " << fitName << " : status = " << finalStatus << ", covStatus = " << finalCovStatus << ", seed status = " << bestStatus << ", seed covStatus = " << bestCovStatus << std::endl;

    return outputFit;
  };

  TF1* f1 = FitStableWhiteModel(gr,Form("f1_whiteEnergy_%s",prof->GetName()),fitXMinFirst,fitXMaxFirst);
  if(!f1) { std::cerr << "[SKIP] First White-energy fit failed: " << prof->GetName() << std::endl; delete gr; return nullptr; }

  std::vector<double> residuals;
  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    residuals.push_back(y-f1->Eval(x));
  }

  double meanRes = 0.;
  for(const auto& residual : residuals) meanRes += residual;
  meanRes /= static_cast<double>(residuals.size());

  double rmsRes = 0.;
  for(const auto& residual : residuals) rmsRes += (residual-meanRes)*(residual-meanRes);
  rmsRes /= static_cast<double>(residuals.size());
  rmsRes = std::sqrt(std::max(0.,rmsRes));

  std::vector<double> vxClean;
  std::vector<double> vyClean;
  std::vector<double> vexClean;
  std::vector<double> veyClean;

  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    const double residual = y-f1->Eval(x);
    const bool keep = rmsRes <= 0. || std::abs(residual-meanRes) <= outlierNSigma*rmsRes;
    if(!keep) continue;
    vxClean.push_back(x);
    vyClean.push_back(y);
    vexClean.push_back(0.);
    veyClean.push_back(gr->GetErrorY(i));
  }

  if(vxClean.size() < 5) { std::cerr << "[SKIP] Too many outliers removed: " << prof->GetName() << std::endl; delete f1; delete gr; return nullptr; }

  TGraphErrors* grClean = new TGraphErrors(vxClean.size(),vxClean.data(),vyClean.data(),vexClean.data(),veyClean.data());

  const double fitXMin = *std::min_element(vxClean.begin(),vxClean.end());
  const double fitXMax = *std::max_element(vxClean.begin(),vxClean.end());

  TF1* fFinal = FitStableWhiteModel(grClean,Form("f_whiteEnergy_%s",prof->GetName()),fitXMin,fitXMax);
  if(!fFinal) { std::cerr << "[SKIP] Final White-energy fit failed: " << prof->GetName() << std::endl; delete grClean; delete f1; delete gr; return nullptr; }

  TFitResultPtr finalResult = grClean->Fit(fFinal,"QRSN");
  const int finalStatus = static_cast<int>(finalResult);
  const int covStatus = finalResult.Get() ? finalResult->CovMatrixStatus() : -1;

  const double yPivot = fFinal->GetParameter(0);
  const double mPivot = fFinal->GetParameter(1);
  const double kappa = fFinal->GetParameter(2);
  const double ePivot = fFinal->GetParameter(3);
  const double yPivotErr = fFinal->GetParError(0);
  const double mPivotErr = fFinal->GetParError(1);
  const double kappaErr = fFinal->GetParError(2);
  const double chi2 = fFinal->GetChisquare();
  const int ndf = fFinal->GetNDF();
  const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : 0.;
  const double rhoMKappa = finalResult.Get() ? finalResult->Correlation(1,2) : 0.;

  const bool canonicalParametersWellDefined = std::abs(kappa) > 1.e-12 && std::abs(kappa) > 2.*std::abs(kappaErr);

  double q0 = 0.;
  double A = 0.;
  double E0 = 0.;

  if(std::abs(kappa) > 1.e-12)
  {
    E0 = 1./kappa-ePivot;
    A = -mPivot/(kappa*kappa);
    q0 = yPivot+mPivot/kappa;
  }

  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);

  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  grClean->SetMarkerStyle(20);
  grClean->SetMarkerSize(1.2);
  grClean->SetMarkerColor(kRed);
  grClean->SetLineColor(kRed);

  fFinal->SetLineColor(kBlue+1);
  fFinal->SetLineWidth(3);

  double ymin = 1.e9;
  double ymax = -1.e9;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) <= 0) continue;
    const double y = prof->GetBinContent(i);
    ymin = std::min(ymin,y);
    ymax = std::max(ymax,y);
  }

  double margin = 0.15*(ymax-ymin);
  if(margin <= 0.) margin = 1.;

  TCanvas* c = new TCanvas(Form("c_whiteEnergy_%s",prof->GetName()),prof->GetName(),1280,720);
  TH1F* frame = c->DrawFrame(xminProfile,ymin-margin,xmaxProfile,ymax+margin);
  frame->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

  prof->Draw("PE SAME");
  grClean->Draw("P SAME");
  fFinal->Draw("SAME");
  DrawHeaderLabel(prof->GetName());

  TLegend* leg = new TLegend(0.52,0.70,0.88,0.85);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.030);
  leg->AddEntry(prof,"TProfile (all bins)","p");
  leg->AddEntry(grClean,"Used in fit","p");
  leg->AddEntry(fFinal,"White-inspired energy-only fit","l");
  leg->Draw();

  TPaveText* pt = new TPaveText(0.50,0.40,0.90,0.66,"NDC");
  pt->SetBorderSize(0);
  pt->SetFillColor(0);
  pt->SetFillStyle(0);
  pt->SetTextFont(42);
  pt->SetTextSize(0.026);
  pt->SetTextAlign(12);
  pt->AddText(Form("E_{P} = %.2f ADC",ePivot));
  pt->AddText(Form("y_{P} = %.4g #pm %.2g ps",yPivot,yPivotErr));
  pt->AddText(Form("m_{P} = %.4g #pm %.2g ps/ADC",mPivot,mPivotErr));
  pt->AddText(Form("#kappa = %.4g #pm %.2g ADC^{-1}",kappa,kappaErr));
  pt->AddText(Form("#rho(m_{P},#kappa) = %.3f",rhoMKappa));
  pt->AddText(Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf,chi2Ndf));

  if(canonicalParametersWellDefined)
  {
    pt->AddText(Form("q_{0} = %.4g ps",q0));
    pt->AddText(Form("A = %.4g ps #upoint ADC",A));
    pt->AddText(Form("E_{0} = %.4g ADC",E0));
  }
  else
  {
    pt->AddText("#kappa compatible with 0: near-linear limit");
  }

  pt->Draw();

  CMS_lumi(c,0,11);
  c->Modified();
  c->Update();
  c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));

  if(saveFlag)
  {
    outFile->cd();
    prof->Write();
    gr->Write(Form("grAll_whiteEnergy_%s",prof->GetName()));
    grClean->Write(Form("grFit_whiteEnergy_%s",prof->GetName()));
    fFinal->Write();
  }

  std::cout << "[WhiteEnergyFit FINAL] " << prof->GetName() << " : status = " << finalStatus << ", covStatus = " << covStatus << ", yPivot = " << yPivot << " ps, mPivot = " << mPivot << " ps/ADC, kappa = " << kappa << " +/- " << kappaErr << " 1/ADC, rho(m,kappa) = " << rhoMKappa << ", chi2/ndf = " << chi2Ndf << std::endl;

  if(canonicalParametersWellDefined) std::cout << "  -> equivalent q0 = " << q0 << " ps, A = " << A << " ps*ADC, E0 = " << E0 << " ADC" << std::endl;
  else std::cout << "  -> kappa is compatible with zero: q0, A and E0 are not separately well determined; the fitted function is close to the linear limit." << std::endl;

  delete pt;
  delete leg;
  delete c;
  delete grClean;
  delete f1;
  delete gr;

  return fFinal;
}
*/




// ============================================================================
// Direct White-inspired ENERGY-ONLY fit:
//
//   DeltaT_raw(E) = q0 + A/(E+E0)
//
// Seeds only:
//   E0_seed = a/b
//   A_seed  = q1_seed/b
//
// where a,b come from the slope-LUT TSV and q1_seed is obtained from a seed
// AWC value through q1_seed = 1000 * AWC_seed because DeltaT is in ps.
//
// IMPORTANT: a and b are used ONLY to initialize the minimizer.
// They are NOT fixed and do not enter the final fitted function.
// ============================================================================
/*
TF1* FitAndSaveAmplitudeWalkProfile_WhiteEnergySeeded(TFile* outFile,TProfile* prof,const std::string& plotdirectory,double energyMin,double aSeed,double bSeed,int minEntriesPerBin,double outlierNSigma,int saveFlag)
{
  if(!prof) { std::cerr << "[SKIP] Profile null" << std::endl; return nullptr; }
  if(prof->GetEntries() < 10) { std::cerr << "[SKIP] Few entries: " << prof->GetName() << std::endl; return nullptr; }
  if(!std::isfinite(aSeed) || !std::isfinite(bSeed) || std::abs(bSeed) < 1.e-12) { std::cerr << "[SKIP] Invalid slope-LUT seeds for " << prof->GetName() << " : a = " << aSeed << ", b = " << bSeed << std::endl; return nullptr; }

  std::vector<double> vx;
  std::vector<double> vy;
  std::vector<double> vex;
  std::vector<double> vey;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) < minEntriesPerBin) continue;
    const double x = prof->GetBinCenter(i);
    if(x < energyMin) continue;
    const double y = prof->GetBinContent(i);
    const double ey = prof->GetBinError(i);
    if(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(ey) || ey <= 0.) continue;
    vx.push_back(x);
    vy.push_back(y);
    vex.push_back(0.);
    vey.push_back(ey);
  }

  if(vx.size() < 5) { std::cerr << "[SKIP] Too few good bins: " << prof->GetName() << std::endl; return nullptr; }

  TGraphErrors* gr = new TGraphErrors(vx.size(),vx.data(),vy.data(),vex.data(),vey.data());

  const double xminProfile = prof->GetXaxis()->GetXmin();
  const double xmaxProfile = prof->GetXaxis()->GetXmax();
  const double fitXMinFirst = *std::min_element(vx.begin(),vx.end());
  const double fitXMaxFirst = *std::max_element(vx.begin(),vx.end());

  auto FitDirectWhiteModel = [&](TGraphErrors* graph,const std::string& fitName,double fitXMin,double fitXMax)->TF1*
  {
    if(!graph || graph->GetN() < 5) return nullptr;

    const double e0Nominal = aSeed/bSeed;
    const std::vector<double> awcSeedValues_uA = {25.,33.,40.};
    const std::vector<double> e0ScaleFactors = {0.70,1.00,1.30};

    TF1* bestFit = nullptr;
    double bestChi2Ndf = std::numeric_limits<double>::max();
    int bestStatus = 999;
    int bestCovStatus = -1;
    double bestAWCSeed = 0.;
    double bestE0Seed = 0.;

    for(const double awcSeed_uA : awcSeedValues_uA)
    {
      const double q1Seed = 1000.*awcSeed_uA;
      const double ASeedNominal = q1Seed/bSeed;

      for(const double e0Scale : e0ScaleFactors)
      {
        double E0Seed = e0Nominal*e0Scale;
        if(std::abs(e0Nominal) < 1.e-9) E0Seed = e0Nominal + (e0Scale-1.)*0.25*(fitXMax-fitXMin);

        const double pole = -E0Seed;
        const double poleSafety = std::max(1.,0.02*(fitXMax-fitXMin));
        if(pole > fitXMin-poleSafety && pole < fitXMax+poleSafety) continue;

        const double ASeed = ASeedNominal;
        double q0Numerator = 0.;
        double q0Denominator = 0.;

        for(int i = 0; i < graph->GetN(); ++i)
        {
          double x = 0.;
          double y = 0.;
          graph->GetPoint(i,x,y);
          const double ey = graph->GetErrorY(i);
          const double denominator = x+E0Seed;
          if(!std::isfinite(ey) || ey <= 0. || std::abs(denominator) < 1.e-9) continue;
          const double q0Point = y-ASeed/denominator;
          const double weight = 1./(ey*ey);
          q0Numerator += weight*q0Point;
          q0Denominator += weight;
        }

        if(q0Denominator <= 0.) continue;
        const double q0Seed = q0Numerator/q0Denominator;

        TF1* candidate = new TF1(Form("%s_try_AWC%.0f_E0x%.2f",fitName.c_str(),awcSeed_uA,e0Scale),"[0]+[1]/(x+[2])",fitXMin,fitXMax);
        candidate->SetParNames("q0","A","E0");
        candidate->SetParameters(q0Seed,ASeed,E0Seed);

        const double hugeLimit = 1.e7;
        if(fitXMin+E0Seed > 0.) candidate->SetParLimits(2,-fitXMin+poleSafety,hugeLimit);
        else if(fitXMax+E0Seed < 0.) candidate->SetParLimits(2,-hugeLimit,-fitXMax-poleSafety);

        TFitResultPtr result = graph->Fit(candidate,"QRSN");
        const int status = static_cast<int>(result);
        const int covStatus = result.Get() ? result->CovMatrixStatus() : -1;
        const int ndf = candidate->GetNDF();
        const double chi2 = candidate->GetChisquare();
        const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : std::numeric_limits<double>::max();
        const double q0Fit = candidate->GetParameter(0);
        const double AFit = candidate->GetParameter(1);
        const double E0Fit = candidate->GetParameter(2);
        const double fittedPole = -E0Fit;
        const bool poleSafe = !(fittedPole > fitXMin-poleSafety && fittedPole < fitXMax+poleSafety);
        const bool validFit = status == 0 && ndf > 0 && std::isfinite(chi2Ndf) && std::isfinite(q0Fit) && std::isfinite(AFit) && std::isfinite(E0Fit) && poleSafe;

        if(validFit && chi2Ndf < bestChi2Ndf)
        {
          if(bestFit) delete bestFit;
          bestFit = candidate;
          bestChi2Ndf = chi2Ndf;
          bestStatus = status;
          bestCovStatus = covStatus;
          bestAWCSeed = awcSeed_uA;
          bestE0Seed = E0Seed;
        }
        else
        {
          delete candidate;
        }
      }
    }

    if(!bestFit)
    {
      std::cerr << "[WhiteEnergySeeded] No converged direct-fit solution for " << fitName << std::endl;
      std::cerr << "  LUT seeds: a = " << aSeed << ", b = " << bSeed << ", nominal E0 = a/b = " << e0Nominal << " ADC" << std::endl;
      return nullptr;
    }

    TF1* outputFit = dynamic_cast<TF1*>(bestFit->Clone(fitName.c_str()));
    delete bestFit;

    TFitResultPtr finalResult = graph->Fit(outputFit,"QRSN");
    const int finalStatus = static_cast<int>(finalResult);
    const int finalCovStatus = finalResult.Get() ? finalResult->CovMatrixStatus() : -1;

    std::cout << "[WhiteEnergySeeded] " << fitName << " : best initial AWC = " << bestAWCSeed << " uA, best initial E0 = " << bestE0Seed << " ADC, status = " << finalStatus << ", covStatus = " << finalCovStatus << ", pre-final status = " << bestStatus << ", pre-final covStatus = " << bestCovStatus << std::endl;

    return outputFit;
  };

  TF1* f1 = FitDirectWhiteModel(gr,Form("f1_whiteEnergySeeded_%s",prof->GetName()),fitXMinFirst,fitXMaxFirst);
  if(!f1) { std::cerr << "[SKIP] First seeded White-energy fit failed: " << prof->GetName() << std::endl; delete gr; return nullptr; }

  std::vector<double> residuals;
  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    residuals.push_back(y-f1->Eval(x));
  }

  double meanRes = 0.;
  for(const auto& residual : residuals) meanRes += residual;
  meanRes /= static_cast<double>(residuals.size());

  double rmsRes = 0.;
  for(const auto& residual : residuals) rmsRes += (residual-meanRes)*(residual-meanRes);
  rmsRes /= static_cast<double>(residuals.size());
  rmsRes = std::sqrt(std::max(0.,rmsRes));

  std::vector<double> vxClean;
  std::vector<double> vyClean;
  std::vector<double> vexClean;
  std::vector<double> veyClean;

  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    const double residual = y-f1->Eval(x);
    const bool keep = rmsRes <= 0. || std::abs(residual-meanRes) <= outlierNSigma*rmsRes;
    if(!keep) continue;
    vxClean.push_back(x);
    vyClean.push_back(y);
    vexClean.push_back(0.);
    veyClean.push_back(gr->GetErrorY(i));
  }

  if(vxClean.size() < 5) { std::cerr << "[SKIP] Too many outliers removed: " << prof->GetName() << std::endl; delete f1; delete gr; return nullptr; }

  TGraphErrors* grClean = new TGraphErrors(vxClean.size(),vxClean.data(),vyClean.data(),vexClean.data(),veyClean.data());

  const double fitXMin = *std::min_element(vxClean.begin(),vxClean.end());
  const double fitXMax = *std::max_element(vxClean.begin(),vxClean.end());

  TF1* fFinal = FitDirectWhiteModel(grClean,Form("f_whiteEnergySeeded_%s",prof->GetName()),fitXMin,fitXMax);
  if(!fFinal) { std::cerr << "[SKIP] Final seeded White-energy fit failed: " << prof->GetName() << std::endl; delete grClean; delete f1; delete gr; return nullptr; }

  TFitResultPtr finalResult = grClean->Fit(fFinal,"QRSN");
  const int fitStatus = static_cast<int>(finalResult);
  const int covStatus = finalResult.Get() ? finalResult->CovMatrixStatus() : -1;

  const double q0 = fFinal->GetParameter(0);
  const double A = fFinal->GetParameter(1);
  const double E0 = fFinal->GetParameter(2);
  const double q0Err = fFinal->GetParError(0);
  const double AErr = fFinal->GetParError(1);
  const double E0Err = fFinal->GetParError(2);
  const double chi2 = fFinal->GetChisquare();
  const int ndf = fFinal->GetNDF();
  const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : 0.;
  const double rhoAE0 = finalResult.Get() ? finalResult->Correlation(1,2) : 0.;

  const double E0SeedNominal = aSeed/bSeed;
  const double q1SeedNominal = 1000.*33.;
  const double ASeedNominal = q1SeedNominal/bSeed;

  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);

  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  grClean->SetMarkerStyle(20);
  grClean->SetMarkerSize(1.2);
  grClean->SetMarkerColor(kRed);
  grClean->SetLineColor(kRed);

  fFinal->SetLineColor(kBlue+1);
  fFinal->SetLineWidth(3);

  double ymin = 1.e9;
  double ymax = -1.e9;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) <= 0) continue;
    const double y = prof->GetBinContent(i);
    ymin = std::min(ymin,y);
    ymax = std::max(ymax,y);
  }

  double margin = 0.15*(ymax-ymin);
  if(margin <= 0.) margin = 1.;

  TCanvas* c = new TCanvas(Form("c_whiteEnergySeeded_%s",prof->GetName()),prof->GetName(),1280,720);
  TH1F* frame = c->DrawFrame(xminProfile,ymin-margin,xmaxProfile,ymax+margin);
  frame->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

  prof->Draw("PE SAME");
  grClean->Draw("P SAME");
  fFinal->Draw("SAME");
  DrawHeaderLabel(prof->GetName());

  TLegend* leg = new TLegend(0.52,0.70,0.88,0.85);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.030);
  leg->AddEntry(prof,"TProfile (all bins)","p");
  leg->AddEntry(grClean,"Used in fit","p");
  leg->AddEntry(fFinal,"Fit: q_{0} + A/(E+E_{0})","l");
  leg->Draw();

  TPaveText* pt = new TPaveText(0.50,0.39,0.90,0.66,"NDC");
  pt->SetBorderSize(0);
  pt->SetFillColor(0);
  pt->SetFillStyle(0);
  pt->SetTextFont(42);
  pt->SetTextSize(0.026);
  pt->SetTextAlign(12);
  pt->AddText(Form("q_{0} = %.4g #pm %.2g ps",q0,q0Err));
  pt->AddText(Form("A = %.4g #pm %.2g ps #upoint ADC",A,AErr));
  pt->AddText(Form("E_{0} = %.4g #pm %.2g ADC",E0,E0Err));
  pt->AddText(Form("#rho(A,E_{0}) = %.3f",rhoAE0));
  pt->AddText(Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf,chi2Ndf));
  pt->AddText(Form("seed: E_{0}=a/b=%.3g ADC",E0SeedNominal));
  pt->AddText(Form("seed: A=(1000#times33 #muA)/b=%.3g ps #upoint ADC",ASeedNominal));
  pt->Draw();

  CMS_lumi(c,0,11);
  c->Modified();
  c->Update();
  c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));

  if(saveFlag)
  {
    outFile->cd();
    prof->Write();
    gr->Write(Form("grAll_whiteEnergySeeded_%s",prof->GetName()));
    grClean->Write(Form("grFit_whiteEnergySeeded_%s",prof->GetName()));
    fFinal->Write();
  }

  std::cout << "[WhiteEnergySeeded FINAL] " << prof->GetName() << " : status = " << fitStatus << ", covStatus = " << covStatus << ", LUT a = " << aSeed << ", LUT b = " << bSeed << ", q0 = " << q0 << " +/- " << q0Err << " ps, A = " << A << " +/- " << AErr << " ps*ADC, E0 = " << E0 << " +/- " << E0Err << " ADC, rho(A,E0) = " << rhoAE0 << ", chi2/ndf = " << chi2Ndf << std::endl;

  delete pt;
  delete leg;
  delete c;
  delete grClean;
  delete f1;
  delete gr;

  return fFinal;
}


// ============================================================================
// 3) Step-2 integration
//
// The slope TSV is ALREADY loaded once at startup through:
//
//   ReadSlopeLookupParameters(slopeLookupFileName,slopeLookupMap)
//
// so do NOT reopen the TSV once per channel.
// Retrieve a=p0 and b=p1 from the existing map and use them only as seeds.
// ============================================================================
*/


/*

TF1* FitAndSaveAmplitudeWalkProfile_WhiteEnergySeededScaled(TFile* outFile,TProfile* prof,const std::string& plotdirectory,double energyMin,double aSeed,double bSeed,int minEntriesPerBin,double outlierNSigma,int saveFlag)
{
  if(!prof) { std::cerr << "[SKIP] Profile null" << std::endl; return nullptr; }
  if(prof->GetEntries() < 10) { std::cerr << "[SKIP] Few entries: " << prof->GetName() << std::endl; return nullptr; }
  if(!std::isfinite(aSeed) || !std::isfinite(bSeed) || std::abs(bSeed) < 1.e-12) { std::cerr << "[SKIP] Invalid LUT seeds for " << prof->GetName() << " : a = " << aSeed << ", b = " << bSeed << std::endl; return nullptr; }

  std::vector<double> vx;
  std::vector<double> vy;
  std::vector<double> vex;
  std::vector<double> vey;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) < minEntriesPerBin) continue;
    const double x = prof->GetBinCenter(i);
    if(x < energyMin) continue;
    const double y = prof->GetBinContent(i);
    const double ey = prof->GetBinError(i);
    if(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(ey) || ey <= 0.) continue;
    vx.push_back(x);
    vy.push_back(y);
    vex.push_back(0.);
    vey.push_back(ey);
  }

  if(vx.size() < 5) { std::cerr << "[SKIP] Too few good bins: " << prof->GetName() << std::endl; return nullptr; }

  TGraphErrors* gr = new TGraphErrors(vx.size(),vx.data(),vy.data(),vex.data(),vey.data());

  const double xminProfile = prof->GetXaxis()->GetXmin();
  const double xmaxProfile = prof->GetXaxis()->GetXmax();
  const double fitXMinFirst = *std::min_element(vx.begin(),vx.end());
  const double fitXMaxFirst = *std::max_element(vx.begin(),vx.end());

  struct DirectWhiteFitResult
  {
    TF1* canonicalFit = nullptr;
    int status = 999;
    int covStatus = -1;
    double chi2Ndf = std::numeric_limits<double>::max();
    double rhoQ0A = 0.;
    double rhoQ0E0 = 0.;
    double rhoAE0 = 0.;
    double bestAWCSeed = 0.;
    double bestE0Seed = 0.;
  };

  auto FitDirectWhiteModel = [&](TGraphErrors* graph,const std::string& fitName,double fitXMin,double fitXMax)->DirectWhiteFitResult
  {
    DirectWhiteFitResult output;
    if(!graph || graph->GetN() < 5) return output;

    const double E0Nominal = aSeed/bSeed;
    const std::vector<double> awcSeedValues_uA = {25.,33.,40.};
    const std::vector<double> e0ScaleFactors = {0.50,0.75,1.00,1.25,1.50,2.00};

    TF1* bestScaledFit = nullptr;
    TFitResultPtr bestResult;
    double bestChi2Ndf = std::numeric_limits<double>::max();
    double bestAWCSeed = 0.;
    double bestE0Seed = 0.;

    const double poleSafety = std::max(1.,0.02*(fitXMax-fitXMin));

    for(const double awcSeed_uA : awcSeedValues_uA)
    {
      const double q1Seed = 1000.*awcSeed_uA;
      const double ASeedNominal = q1Seed/bSeed;

      for(const double e0Scale : e0ScaleFactors)
      {
        const double E0Seed = E0Nominal*e0Scale;
        if(!std::isfinite(E0Seed) || !std::isfinite(ASeedNominal)) continue;
        if(-E0Seed > fitXMin-poleSafety && -E0Seed < fitXMax+poleSafety) continue;

        double q0Numerator = 0.;
        double q0Denominator = 0.;

        for(int i = 0; i < graph->GetN(); ++i)
        {
          double x = 0.;
          double y = 0.;
          graph->GetPoint(i,x,y);
          const double ey = graph->GetErrorY(i);
          const double denominator = x+E0Seed;
          if(!std::isfinite(ey) || ey <= 0. || std::abs(denominator) < 1.e-9) continue;
          const double q0Point = y-ASeedNominal/denominator;
          const double weight = 1./(ey*ey);
          q0Numerator += weight*q0Point;
          q0Denominator += weight;
        }

        if(q0Denominator <= 0.) continue;

        const double q0Seed = q0Numerator/q0Denominator;
        const double p0Seed = q0Seed/1000.;
        const double p1Seed = ASeedNominal/1.e6;
        const double p2Seed = E0Seed/1000.;

        TF1* candidate = new TF1(Form("%s_try_AWC%.0f_E0x%.2f",fitName.c_str(),awcSeed_uA,e0Scale),"1000.*[0] + 1.e6*[1]/(x + 1000.*[2])",fitXMin,fitXMax);
        candidate->SetParNames("q0_scaled","A_scaled","E0_scaled");
        candidate->SetParameters(p0Seed,p1Seed,p2Seed);

        if(E0Seed > 0.) candidate->SetParLimits(2,1.e-6,100.);
        else candidate->SetParLimits(2,-100.,(-fitXMax-poleSafety)/1000.);

        TFitResultPtr result = graph->Fit(candidate,"QRSN");
        const int status = static_cast<int>(result);
        const int ndf = candidate->GetNDF();
        const double chi2Ndf = (ndf > 0) ? candidate->GetChisquare()/static_cast<double>(ndf) : std::numeric_limits<double>::max();
        const double E0Fit = 1000.*candidate->GetParameter(2);
        const bool poleSafe = !(-E0Fit > fitXMin-poleSafety && -E0Fit < fitXMax+poleSafety);
        const bool finiteFit = std::isfinite(candidate->GetParameter(0)) && std::isfinite(candidate->GetParameter(1)) && std::isfinite(candidate->GetParameter(2)) && std::isfinite(chi2Ndf);

        if(status == 0 && ndf > 0 && finiteFit && poleSafe && chi2Ndf < bestChi2Ndf)
        {
          if(bestScaledFit) delete bestScaledFit;
          bestScaledFit = candidate;
          bestResult = result;
          bestChi2Ndf = chi2Ndf;
          bestAWCSeed = awcSeed_uA;
          bestE0Seed = E0Seed;
        }
        else
        {
          delete candidate;
        }
      }
    }

    if(!bestScaledFit) return output;

    const double q0 = 1000.*bestScaledFit->GetParameter(0);
    const double A = 1.e6*bestScaledFit->GetParameter(1);
    const double E0 = 1000.*bestScaledFit->GetParameter(2);

    const double q0Err = 1000.*bestScaledFit->GetParError(0);
    const double AErr = 1.e6*bestScaledFit->GetParError(1);
    const double E0Err = 1000.*bestScaledFit->GetParError(2);

    TF1* canonicalFit = new TF1(fitName.c_str(),"[0]+[1]/(x+[2])",fitXMin,fitXMax);
    canonicalFit->SetParNames("q0","A","E0");
    canonicalFit->SetParameters(q0,A,E0);
    canonicalFit->SetParError(0,q0Err);
    canonicalFit->SetParError(1,AErr);
    canonicalFit->SetParError(2,E0Err);
    canonicalFit->SetChisquare(bestScaledFit->GetChisquare());
    canonicalFit->SetNDF(bestScaledFit->GetNDF());

    output.canonicalFit = canonicalFit;
    output.status = 0;
    output.covStatus = bestResult.Get() ? bestResult->CovMatrixStatus() : -1;
    output.chi2Ndf = bestChi2Ndf;
    output.rhoQ0A = bestResult.Get() ? bestResult->Correlation(0,1) : 0.;
    output.rhoQ0E0 = bestResult.Get() ? bestResult->Correlation(0,2) : 0.;
    output.rhoAE0 = bestResult.Get() ? bestResult->Correlation(1,2) : 0.;
    output.bestAWCSeed = bestAWCSeed;
    output.bestE0Seed = bestE0Seed;

    delete bestScaledFit;
    return output;
  };

  DirectWhiteFitResult firstFit = FitDirectWhiteModel(gr,Form("f1_whiteEnergySeededScaled_%s",prof->GetName()),fitXMinFirst,fitXMaxFirst);
  if(!firstFit.canonicalFit) { std::cerr << "[SKIP] First scaled direct White-energy fit failed: " << prof->GetName() << std::endl; delete gr; return nullptr; }

  TF1* f1 = firstFit.canonicalFit;

  std::vector<double> residuals;
  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    residuals.push_back(y-f1->Eval(x));
  }

  double meanRes = 0.;
  for(const auto& residual : residuals) meanRes += residual;
  meanRes /= static_cast<double>(residuals.size());

  double rmsRes = 0.;
  for(const auto& residual : residuals) rmsRes += (residual-meanRes)*(residual-meanRes);
  rmsRes /= static_cast<double>(residuals.size());
  rmsRes = std::sqrt(std::max(0.,rmsRes));

  std::vector<double> vxClean;
  std::vector<double> vyClean;
  std::vector<double> vexClean;
  std::vector<double> veyClean;

  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);
    const double residual = y-f1->Eval(x);
    const bool keep = rmsRes <= 0. || std::abs(residual-meanRes) <= outlierNSigma*rmsRes;
    if(!keep) continue;
    vxClean.push_back(x);
    vyClean.push_back(y);
    vexClean.push_back(0.);
    veyClean.push_back(gr->GetErrorY(i));
  }

  if(vxClean.size() < 5) { std::cerr << "[SKIP] Too many outliers removed: " << prof->GetName() << std::endl; delete f1; delete gr; return nullptr; }

  TGraphErrors* grClean = new TGraphErrors(vxClean.size(),vxClean.data(),vyClean.data(),vexClean.data(),veyClean.data());

  const double fitXMin = *std::min_element(vxClean.begin(),vxClean.end());
  const double fitXMax = *std::max_element(vxClean.begin(),vxClean.end());

  DirectWhiteFitResult finalFit = FitDirectWhiteModel(grClean,Form("f_whiteEnergySeededScaled_%s",prof->GetName()),fitXMin,fitXMax);
  if(!finalFit.canonicalFit) { std::cerr << "[SKIP] Final scaled direct White-energy fit failed: " << prof->GetName() << std::endl; delete grClean; delete f1; delete gr; return nullptr; }

  TF1* fFinal = finalFit.canonicalFit;

  const double q0 = fFinal->GetParameter(0);
  const double A = fFinal->GetParameter(1);
  const double E0 = fFinal->GetParameter(2);
  const double q0Err = fFinal->GetParError(0);
  const double AErr = fFinal->GetParError(1);
  const double E0Err = fFinal->GetParError(2);
  const double chi2 = fFinal->GetChisquare();
  const int ndf = fFinal->GetNDF();
  const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : 0.;

  const double E0SeedNominal = aSeed/bSeed;
  const double ASeedNominal = (1000.*33.)/bSeed;

  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);

  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  grClean->SetMarkerStyle(20);
  grClean->SetMarkerSize(1.2);
  grClean->SetMarkerColor(kRed);
  grClean->SetLineColor(kRed);

  fFinal->SetLineColor(kBlue+1);
  fFinal->SetLineWidth(3);

  double ymin = 1.e9;
  double ymax = -1.e9;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) <= 0) continue;
    const double y = prof->GetBinContent(i);
    ymin = std::min(ymin,y);
    ymax = std::max(ymax,y);
  }

  double margin = 0.15*(ymax-ymin);
  if(margin <= 0.) margin = 1.;

  TCanvas* c = new TCanvas(Form("c_whiteEnergySeededScaled_%s",prof->GetName()),prof->GetName(),1280,720);
  TH1F* frame = c->DrawFrame(xminProfile,ymin-margin,xmaxProfile,ymax+margin);
  frame->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

  prof->Draw("PE SAME");
  grClean->Draw("P SAME");
  fFinal->Draw("SAME");
  DrawHeaderLabel(prof->GetName());

  TLegend* leg = new TLegend(0.52,0.70,0.88,0.85);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.030);
  leg->AddEntry(prof,"TProfile (all bins)","p");
  leg->AddEntry(grClean,"Used in fit","p");
  leg->AddEntry(fFinal,"Fit: q_{0} + A/(E+E_{0})","l");
  leg->Draw();

  TPaveText* pt = new TPaveText(0.49,0.35,0.91,0.66,"NDC");
  pt->SetBorderSize(0);
  pt->SetFillColor(0);
  pt->SetFillStyle(0);
  pt->SetTextFont(42);
  pt->SetTextSize(0.025);
  pt->SetTextAlign(12);
  pt->AddText(Form("q_{0} = %.4g #pm %.2g ps",q0,q0Err));
  pt->AddText(Form("A = %.4g #pm %.2g ps #upoint ADC",A,AErr));
  pt->AddText(Form("E_{0} = %.4g #pm %.2g ADC",E0,E0Err));
  pt->AddText(Form("#rho(q_{0},A) = %.3f",finalFit.rhoQ0A));
  pt->AddText(Form("#rho(q_{0},E_{0}) = %.3f",finalFit.rhoQ0E0));
  pt->AddText(Form("#rho(A,E_{0}) = %.3f",finalFit.rhoAE0));
  pt->AddText(Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf,chi2Ndf));
  pt->AddText(Form("seed: E_{0}=a/b=%.3g ADC",E0SeedNominal));
  pt->AddText(Form("seed: A=(1000#times33 #muA)/b=%.3g ps #upoint ADC",ASeedNominal));
  pt->Draw();

  CMS_lumi(c,0,11);
  c->Modified();
  c->Update();
  c->SaveAs(Form("%s/%s.png",plotdirectory.c_str(),c->GetName()));

  if(saveFlag)
  {
    outFile->cd();
    prof->Write();
    gr->Write(Form("grAll_whiteEnergySeededScaled_%s",prof->GetName()));
    grClean->Write(Form("grFit_whiteEnergySeededScaled_%s",prof->GetName()));
    fFinal->Write();
  }

  std::cout << "[WhiteEnergySeededScaled FINAL] " << prof->GetName() << " : covStatus = " << finalFit.covStatus << ", best AWC seed = " << finalFit.bestAWCSeed << " uA, best E0 seed = " << finalFit.bestE0Seed << " ADC, LUT a = " << aSeed << ", LUT b = " << bSeed << ", q0 = " << q0 << " +/- " << q0Err << " ps, A = " << A << " +/- " << AErr << " ps*ADC, E0 = " << E0 << " +/- " << E0Err << " ADC, rho(A,E0) = " << finalFit.rhoAE0 << ", chi2/ndf = " << chi2Ndf << std::endl;

  delete pt;
  delete leg;
  delete c;
  delete grClean;
  delete f1;
  delete gr;

  return fFinal;
}
*/



// ============================================================================
// Four-parameter White-inspired fit:
//
//   DeltaT_raw(E) = q0 + q1/(a + b E)
//
// Seeds:
//   a_seed  = p0 from slope LUT
//   b_seed  = p1 from slope LUT
//   q1_seed = 1000 * AWC_seed
//
// with AWC_seed scanned around 33 microA.
//
// IMPORTANT:
//   (q1,a,b) -> lambda*(q1,a,b) leaves the function unchanged.
//   Therefore the fit is EXACTLY degenerate.
//   This helper is intended as a diagnostic study of that degeneracy.
//   a and b are NOT fixed.
// ============================================================================

TF1* FitAndSaveAmplitudeWalkProfile_White4ParSeeded(
    TFile* outFile,
    TProfile* prof,
    const std::string& plotdirectory,
    double energyMin,
    double aSeed,
    double bSeed,
    int minEntriesPerBin,
    double outlierNSigma,
    int saveFlag)
{
  if(!prof)
  {
    std::cerr << "[SKIP] Profile null" << std::endl;
    return nullptr;
  }

  if(prof->GetEntries() < 10)
  {
    std::cerr << "[SKIP] Few entries: " << prof->GetName() << std::endl;
    return nullptr;
  }

  if(!std::isfinite(aSeed) || !std::isfinite(bSeed) || std::abs(bSeed) < 1.e-12)
  {
    std::cerr << "[SKIP] Invalid LUT seeds for " << prof->GetName()
              << " : a = " << aSeed
              << ", b = " << bSeed
              << std::endl;
    return nullptr;
  }

  // =====================================================
  // Build graph from profile
  // =====================================================

  std::vector<double> vx;
  std::vector<double> vy;
  std::vector<double> vex;
  std::vector<double> vey;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) < minEntriesPerBin) continue;

    const double x = prof->GetBinCenter(i);
    if(x < energyMin) continue;

    const double y = prof->GetBinContent(i);
    const double ey = prof->GetBinError(i);

    if(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(ey) || ey <= 0.) continue;

    vx.push_back(x);
    vy.push_back(y);
    vex.push_back(0.);
    vey.push_back(ey);
  }

  if(vx.size() < 6)
  {
    std::cerr << "[SKIP] Too few good bins for 4-parameter fit: "
              << prof->GetName()
              << std::endl;
    return nullptr;
  }

  TGraphErrors* gr = new TGraphErrors(vx.size(),vx.data(),vy.data(),vex.data(),vey.data());

  const double xminProfile = prof->GetXaxis()->GetXmin();
  const double xmaxProfile = prof->GetXaxis()->GetXmax();
  const double fitXMinFirst = *std::min_element(vx.begin(),vx.end());
  const double fitXMaxFirst = *std::max_element(vx.begin(),vx.end());

  // =====================================================
  // Internal fit helper
  // =====================================================

  auto FitWhite4Par = [&](TGraphErrors* graph,const std::string& fitName,double fitXMin,double fitXMax)->TF1*
  {
    if(!graph || graph->GetN() < 6) return nullptr;

    const std::vector<double> awcSeeds_uA = {25.,33.,40.};
    const std::vector<double> ratioScaleSeeds = {0.80,1.00,1.20};

    TF1* bestFit = nullptr;
    double bestScore = std::numeric_limits<double>::max();
    int bestStatus = 999;
    int bestCovStatus = -1;
    double bestAWCSeed = 0.;
    double bestAScale = 1.;
    double bestBScale = 1.;

    for(const double awcSeed_uA : awcSeeds_uA)
    {
      const double q1Seed = 1000.*awcSeed_uA;

      for(const double aScale : ratioScaleSeeds)
      {
        for(const double bScale : ratioScaleSeeds)
        {
          const double a0 = aSeed*aScale;
          const double b0 = bSeed*bScale;

          double q0Numerator = 0.;
          double q0Denominator = 0.;

          for(int i = 0; i < graph->GetN(); ++i)
          {
            double x = 0.;
            double y = 0.;
            graph->GetPoint(i,x,y);

            const double ey = graph->GetErrorY(i);
            const double denominator = a0+b0*x;

            if(!std::isfinite(ey) || ey <= 0. || std::abs(denominator) < 1.e-9) continue;

            const double q0Point = y-q1Seed/denominator;
            const double weight = 1./(ey*ey);

            q0Numerator += weight*q0Point;
            q0Denominator += weight;
          }

          if(q0Denominator <= 0.) continue;

          const double q0Seed = q0Numerator/q0Denominator;

          TF1* candidate = new TF1(
              Form("%s_try_AWC%.0f_a%.2f_b%.2f",fitName.c_str(),awcSeed_uA,aScale,bScale),
              "[0]+[1]/([2]+[3]*x)",
              fitXMin,
              fitXMax);

          candidate->SetParNames("q0","q1","a","b");
          candidate->SetParameters(q0Seed,q1Seed,a0,b0);

          TFitResultPtr result = graph->Fit(candidate,"QRSN");

          const int status = static_cast<int>(result);
          const int covStatus = result.Get() ? result->CovMatrixStatus() : -1;
          const int ndf = candidate->GetNDF();
          const double chi2 = candidate->GetChisquare();
          const double chi2Ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : std::numeric_limits<double>::max();

          const double q0 = candidate->GetParameter(0);
          const double q1 = candidate->GetParameter(1);
          const double a = candidate->GetParameter(2);
          const double b = candidate->GetParameter(3);

          bool denominatorSafe = true;

          for(int i = 0; i < graph->GetN(); ++i)
          {
            double x = 0.;
            double y = 0.;
            graph->GetPoint(i,x,y);

            if(std::abs(a+b*x) < 1.e-6)
            {
              denominatorSafe = false;
              break;
            }
          }

          const bool finiteFit =
              std::isfinite(q0) &&
              std::isfinite(q1) &&
              std::isfinite(a) &&
              std::isfinite(b) &&
              std::isfinite(chi2Ndf) &&
              denominatorSafe;

          if(!finiteFit)
          {
            delete candidate;
            continue;
          }

          // Prefer fully converged solutions, but keep finite non-zero-status
          // solutions as diagnostic fallbacks because the exact scale
          // degeneracy may prevent a proper covariance matrix.
          double score = chi2Ndf;
          if(status != 0) score += 1.e3;
          if(covStatus < 2) score += 100.;

          if(score < bestScore)
          {
            if(bestFit) delete bestFit;

            bestFit = candidate;
            bestScore = score;
            bestStatus = status;
            bestCovStatus = covStatus;
            bestAWCSeed = awcSeed_uA;
            bestAScale = aScale;
            bestBScale = bScale;
          }
          else
          {
            delete candidate;
          }
        }
      }
    }

    if(!bestFit)
    {
      std::cerr << "[White4Par] No finite solution for "
                << fitName
                << std::endl;
      return nullptr;
    }

    TF1* outputFit = dynamic_cast<TF1*>(bestFit->Clone(fitName.c_str()));

    std::cout << "[White4Par] " << fitName
              << " : best seed AWC = " << bestAWCSeed << " uA"
              << ", a-scale = " << bestAScale
              << ", b-scale = " << bestBScale
              << ", fitStatus = " << bestStatus
              << ", covStatus = " << bestCovStatus
              << std::endl;

    delete bestFit;
    return outputFit;
  };

  // =====================================================
  // First fit
  // =====================================================

  TF1* f1 = FitWhite4Par(
      gr,
      Form("f1_white4Par_%s",prof->GetName()),
      fitXMinFirst,
      fitXMaxFirst);

  if(!f1)
  {
    std::cerr << "[SKIP] First White 4-parameter fit failed: "
              << prof->GetName()
              << std::endl;

    delete gr;
    return nullptr;
  }

  // =====================================================
  // Residual-based cleaning
  // =====================================================

  std::vector<double> residuals;

  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);

    residuals.push_back(y-f1->Eval(x));
  }

  double meanRes = 0.;

  for(const auto& residual : residuals)
    meanRes += residual;

  meanRes /= static_cast<double>(residuals.size());

  double rmsRes = 0.;

  for(const auto& residual : residuals)
    rmsRes += (residual-meanRes)*(residual-meanRes);

  rmsRes /= static_cast<double>(residuals.size());
  rmsRes = std::sqrt(std::max(0.,rmsRes));

  std::vector<double> vxClean;
  std::vector<double> vyClean;
  std::vector<double> vexClean;
  std::vector<double> veyClean;

  for(int i = 0; i < gr->GetN(); ++i)
  {
    double x = 0.;
    double y = 0.;
    gr->GetPoint(i,x,y);

    const double residual = y-f1->Eval(x);

    const bool keep =
        rmsRes <= 0. ||
        std::abs(residual-meanRes) <= outlierNSigma*rmsRes;

    if(!keep) continue;

    vxClean.push_back(x);
    vyClean.push_back(y);
    vexClean.push_back(0.);
    veyClean.push_back(gr->GetErrorY(i));
  }

  if(vxClean.size() < 6)
  {
    std::cerr << "[SKIP] Too many outliers removed: "
              << prof->GetName()
              << std::endl;

    delete f1;
    delete gr;
    return nullptr;
  }

  TGraphErrors* grClean = new TGraphErrors(
      vxClean.size(),
      vxClean.data(),
      vyClean.data(),
      vexClean.data(),
      veyClean.data());

  const double fitXMin =
      *std::min_element(vxClean.begin(),vxClean.end());

  const double fitXMax =
      *std::max_element(vxClean.begin(),vxClean.end());

  // =====================================================
  // Final fit
  // =====================================================

  TF1* fFinal = FitWhite4Par(
      grClean,
      Form("f_white4Par_%s",prof->GetName()),
      fitXMin,
      fitXMax);

  if(!fFinal)
  {
    std::cerr << "[SKIP] Final White 4-parameter fit failed: "
              << prof->GetName()
              << std::endl;

    delete grClean;
    delete f1;
    delete gr;
    return nullptr;
  }

  TFitResultPtr finalResult = grClean->Fit(fFinal,"QRSN");

  const int fitStatus = static_cast<int>(finalResult);
  const int covStatus =
      finalResult.Get() ? finalResult->CovMatrixStatus() : -1;

  const double q0 = fFinal->GetParameter(0);
  const double q1 = fFinal->GetParameter(1);
  const double a = fFinal->GetParameter(2);
  const double b = fFinal->GetParameter(3);

  const double q0Err = fFinal->GetParError(0);
  const double q1Err = fFinal->GetParError(1);
  const double aErr = fFinal->GetParError(2);
  const double bErr = fFinal->GetParError(3);

  const double chi2 = fFinal->GetChisquare();
  const int ndf = fFinal->GetNDF();
  const double chi2Ndf =
      (ndf > 0) ? chi2/static_cast<double>(ndf) : 0.;

  const double rhoQ1A =
      finalResult.Get() ? finalResult->Correlation(1,2) : 0.;

  const double rhoQ1B =
      finalResult.Get() ? finalResult->Correlation(1,3) : 0.;

  const double rhoAB =
      finalResult.Get() ? finalResult->Correlation(2,3) : 0.;

  const double fittedAWC_uA = q1/1000.;
  const double fittedE0 = (std::abs(b) > 1.e-12) ? a/b : std::numeric_limits<double>::quiet_NaN();
  const double fittedA = (std::abs(b) > 1.e-12) ? q1/b : std::numeric_limits<double>::quiet_NaN();

  // =====================================================
  // Style
  // =====================================================

  gStyle->SetOptFit(0);
  gStyle->SetOptStat(0);

  prof->SetMarkerStyle(20);
  prof->SetMarkerSize(0.8);
  prof->SetMarkerColor(kBlack);
  prof->SetLineColor(kBlack);

  grClean->SetMarkerStyle(20);
  grClean->SetMarkerSize(1.2);
  grClean->SetMarkerColor(kRed);
  grClean->SetLineColor(kRed);

  fFinal->SetLineColor(kBlue+1);
  fFinal->SetLineWidth(3);

  double ymin = 1.e9;
  double ymax = -1.e9;

  for(int i = 1; i <= prof->GetNbinsX(); ++i)
  {
    if(prof->GetBinEntries(i) <= 0) continue;

    const double y = prof->GetBinContent(i);

    ymin = std::min(ymin,y);
    ymax = std::max(ymax,y);
  }

  double margin = 0.15*(ymax-ymin);

  if(margin <= 0.) margin = 1.;

  // =====================================================
  // Canvas
  // =====================================================

  TCanvas* c = new TCanvas(
      Form("c_white4Par_%s",prof->GetName()),
      prof->GetName(),
      1280,
      720);

  TH1F* frame = c->DrawFrame(
      xminProfile,
      ymin-margin,
      xmaxProfile,
      ymax+margin);

  frame->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
  frame->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

  prof->Draw("PE SAME");
  grClean->Draw("P SAME");
  fFinal->Draw("SAME");

  DrawHeaderLabel(prof->GetName());

  TLegend* leg = new TLegend(0.50,0.72,0.89,0.86);

  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.029);

  leg->AddEntry(prof,"TProfile (all bins)","p");
  leg->AddEntry(grClean,"Used in fit","p");
  leg->AddEntry(fFinal,"Fit: q_{0}+q_{1}/(a+bE)","l");

  leg->Draw();

  TPaveText* pt = new TPaveText(0.48,0.35,0.91,0.69,"NDC");

  pt->SetBorderSize(0);
  pt->SetFillColor(0);
  pt->SetFillStyle(0);
  pt->SetTextFont(42);
  pt->SetTextSize(0.024);
  pt->SetTextAlign(12);

  pt->AddText(Form("q_{0} = %.4g #pm %.2g ps",q0,q0Err));
  pt->AddText(Form("q_{1} = %.4g #pm %.2g",q1,q1Err));
  pt->AddText(Form("a = %.4g #pm %.2g #muA/ns",a,aErr));
  pt->AddText(Form("b = %.4g #pm %.2g #muA/(ns #upoint ADC)",b,bErr));
  pt->AddText(Form("q_{1}/1000 = %.3f #muA",fittedAWC_uA));
  pt->AddText(Form("a/b = %.3f ADC",fittedE0));
  pt->AddText(Form("q_{1}/b = %.3g ps #upoint ADC",fittedA));
  pt->AddText(Form("#rho(q_{1},a) = %.3f",rhoQ1A));
  pt->AddText(Form("#rho(q_{1},b) = %.3f",rhoQ1B));
  pt->AddText(Form("#rho(a,b) = %.3f",rhoAB));
  pt->AddText(Form("status = %d, covStatus = %d",fitStatus,covStatus));
  pt->AddText(Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf,chi2Ndf));

  pt->Draw();

  CMS_lumi(c,0,11);

  c->Modified();
  c->Update();

  c->SaveAs(
      Form("%s/%s.png",
           plotdirectory.c_str(),
           c->GetName()));

  // =====================================================
  // Save
  // =====================================================

  if(saveFlag)
  {
    outFile->cd();

    prof->Write();

    gr->Write(
        Form("grAll_white4Par_%s",
             prof->GetName()));

    grClean->Write(
        Form("grFit_white4Par_%s",
             prof->GetName()));

    fFinal->Write();
  }

  // =====================================================
  // Terminal summary
  // =====================================================

  std::cout
      << "[White4Par FINAL] "
      << prof->GetName()
      << "\n  seed a          = " << aSeed
      << "\n  seed b          = " << bSeed
      << "\n  fitStatus       = " << fitStatus
      << "\n  covStatus       = " << covStatus
      << "\n  q0              = " << q0 << " +/- " << q0Err
      << "\n  q1              = " << q1 << " +/- " << q1Err
      << "\n  a               = " << a << " +/- " << aErr
      << "\n  b               = " << b << " +/- " << bErr
      << "\n  q1/1000 [uA]    = " << fittedAWC_uA
      << "\n  a/b [ADC]       = " << fittedE0
      << "\n  q1/b [ps*ADC]   = " << fittedA
      << "\n  rho(q1,a)       = " << rhoQ1A
      << "\n  rho(q1,b)       = " << rhoQ1B
      << "\n  rho(a,b)        = " << rhoAB
      << "\n  chi2/ndf        = " << chi2Ndf
      << std::endl;

  delete pt;
  delete leg;
  delete c;
  delete grClean;
  delete f1;
  delete gr;

  return fFinal;
}

