#include "interface/referenceCharacterization_helper.h"
#include "macros/CMS_lumi.h"


#include <algorithm>
#include <cmath>
#include <limits>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

SigmaResult ilTriangoloNo(float sigma12, float sigma23, float sigma13, float sigmaCorr) {
  SigmaResult res;
  res.sRef = sqrt(0.5 * (sigma12*sigma12 + sigma13*sigma13 - sigma23*sigma23 - sigmaCorr*sigmaCorr));
  res.sL = sqrt(0.5 * (sigma12*sigma12 + sigma23*sigma23 - sigma13*sigma13 - sigmaCorr*sigmaCorr));
  res.sR = sqrt(0.5 * (sigma13*sigma13 + sigma23*sigma23 - sigma12*sigma12) - sigmaCorr*sigmaCorr);
  return res;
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
void SaveProfileOverlayToCanvas(
    TFile* outFile,
    TH2* histo2,
    TProfile* prof,
    const std::string& plotdirectory,
    TF1* fit,
    int saveFlag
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
/*
    TLegend* leg = new TLegend(0.15,0.75,0.40,0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(prof,"TProfile","pl");

    if (fit) leg->AddEntry(fit,"Fit","l");

    leg->Draw();
*/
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
