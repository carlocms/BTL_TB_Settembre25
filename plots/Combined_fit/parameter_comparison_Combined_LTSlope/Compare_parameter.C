// compareCombinedWhiteVsSlopeLUT.C
#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TH1F.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

struct SlopeLUTRecord {
  int bar=-1;
  std::string side;
  int ith2=-1;
  double Vov=0.;
  int energyBin=-1;
  double p0=0.,p0Err=0.,p1=0.,p1Err=0.;
};

struct CombinedLUTPoint {
  int bar=-1;
  std::string side;

  double q1Comb=0.,q1CombErr=0.;
  double q1Comb_uA=0.,q1Comb_uAErr=0.;

  double bComb=0.,bCombErr=0.;
  double invBComb=0.,invBCombErr=0.;

  double bLUT=0.,bLUTErr=0.;
  double invBLUT=0.,invBLUTErr=0.;

  double awcRaw=0.,awcRawErr=0.;
};

using SlopeKey = std::tuple<int,std::string,int,int,int>;

bool ReadSlopeLUTTSV(const std::string& fileName,std::map<SlopeKey,SlopeLUTRecord>& records)
{
  std::ifstream input(fileName);
  if(!input.is_open()) {
    std::cerr << "[ERROR] Cannot open slope-LUT TSV: " << fileName << std::endl;
    return false;
  }

  std::string line;
  while(std::getline(input,line)) {
    if(line.empty() || line[0]=='#') continue;
    if(line.find("bar")==0) continue;

    std::stringstream ss(line);

    int bar=-1,ith2=-1,energyBin=-1,nPoints=0;
    std::string side;
    double Vov=0.,fitEmin=0.,fitEmax=0.,p0=0.,p0Err=0.,p1=0.,p1Err=0.,chi2=0.,ndf=0.,chi2ndf=0.;

    if(!(ss>>bar>>side>>ith2>>Vov>>energyBin>>nPoints>>fitEmin>>fitEmax>>p0>>p0Err>>p1>>p1Err>>chi2>>ndf>>chi2ndf)) continue;

    SlopeLUTRecord r;
    r.bar=bar; r.side=side; r.ith2=ith2; r.Vov=Vov; r.energyBin=energyBin;
    r.p0=p0; r.p0Err=p0Err; r.p1=p1; r.p1Err=p1Err;

    const int Vov100=static_cast<int>(std::lround(100.*Vov));
    records[std::make_tuple(bar,side,ith2,Vov100,energyBin)]=r;
  }

  std::cout << "[INFO] Loaded " << records.size() << " slope-LUT records" << std::endl;
  return !records.empty();
}

double Pearson(const std::vector<double>& x,const std::vector<double>& y)
{
  if(x.size()!=y.size() || x.size()<2) return 0.;

  double mx=0.,my=0.;
  for(size_t i=0;i<x.size();++i) { mx+=x[i]; my+=y[i]; }
  mx/=x.size(); my/=y.size();

  double cov=0.,vx=0.,vy=0.;
  for(size_t i=0;i<x.size();++i) {
    const double dx=x[i]-mx;
    const double dy=y[i]-my;
    cov+=dx*dy;
    vx+=dx*dx;
    vy+=dy*dy;
  }

  if(vx<=0. || vy<=0.) return 0.;
  return cov/std::sqrt(vx*vy);
}

void GetRange(const std::vector<double>& values,const std::vector<double>& errors,double& lo,double& hi,double margin=0.18)
{
  lo=std::numeric_limits<double>::max();
  hi=-std::numeric_limits<double>::max();

  for(size_t i=0;i<values.size();++i) {
    const double e=(i<errors.size())?std::abs(errors[i]):0.;
    lo=std::min(lo,values[i]-e);
    hi=std::max(hi,values[i]+e);
  }

  if(!(hi>lo)) { lo-=1.; hi+=1.; return; }

  const double w=hi-lo;
  lo-=margin*w;
  hi+=margin*w;
}

void ExtractXY(const CombinedLUTPoint& p,int xMode,int yMode,double& x,double& ex,double& y,double& ey)
{
  if(xMode==0) { x=p.invBComb; ex=p.invBCombErr; }
  if(xMode==1) { x=p.invBLUT; ex=p.invBLUTErr; }
  if(xMode==2) { x=p.awcRaw; ex=p.awcRawErr; }
  if(xMode==3) { x=p.bLUT; ex=p.bLUTErr; }

  if(yMode==0) { y=p.q1Comb_uA; ey=p.q1Comb_uAErr; }
  if(yMode==1) { y=p.bComb; ey=p.bCombErr; }
}

TGraphErrors* BuildGraph(const std::vector<CombinedLUTPoint>& points,const std::string& sideSelection,int xMode,int yMode,const std::string& name)
{
  std::vector<double> x,y,ex,ey;

  for(const auto& p:points) {
    if(sideSelection!="ALL" && p.side!=sideSelection) continue;

    double xv=0.,yv=0.,exv=0.,eyv=0.;
    ExtractXY(p,xMode,yMode,xv,exv,yv,eyv);

    if(!std::isfinite(xv) || !std::isfinite(yv) || !std::isfinite(exv) || !std::isfinite(eyv)) continue;

    x.push_back(xv);
    y.push_back(yv);
    ex.push_back(exv);
    ey.push_back(eyv);
  }

  TGraphErrors* g=new TGraphErrors(static_cast<int>(x.size()),x.data(),y.data(),ex.data(),ey.data());
  g->SetName(name.c_str());
  return g;
}

void DrawCorrelationPlot(const std::vector<CombinedLUTPoint>& points,int xMode,int yMode,const std::string& xTitle,const std::string& yTitle,const std::string& canvasName,const std::string& outputDir,bool drawIdentity=false)
{
  TGraphErrors* gL=BuildGraph(points,"L",xMode,yMode,canvasName+"_L");
  TGraphErrors* gR=BuildGraph(points,"R",xMode,yMode,canvasName+"_R");

  std::vector<double> allX,allY,allEX,allEY,lX,lY,rX,rY;

  for(const auto& p:points) {
    double x=0.,y=0.,ex=0.,ey=0.;
    ExtractXY(p,xMode,yMode,x,ex,y,ey);

    allX.push_back(x); allY.push_back(y); allEX.push_back(ex); allEY.push_back(ey);

    if(p.side=="L") { lX.push_back(x); lY.push_back(y); }
    if(p.side=="R") { rX.push_back(x); rY.push_back(y); }
  }

  if(allX.empty()) {
    delete gL;
    delete gR;
    return;
  }

  double xmin=0.,xmax=0.,ymin=0.,ymax=0.;
  GetRange(allX,allEX,xmin,xmax);
  GetRange(allY,allEY,ymin,ymax);

  if(drawIdentity) {
    const double commonMin=std::min(xmin,ymin);
    const double commonMax=std::max(xmax,ymax);
    xmin=ymin=commonMin;
    xmax=ymax=commonMax;
  }

  TCanvas* c=new TCanvas(canvasName.c_str(),canvasName.c_str(),900,780);
  c->SetGridx();
  c->SetGridy();

  TH1F* frame=c->DrawFrame(xmin,ymin,xmax,ymax);
  frame->SetTitle("");
  frame->GetXaxis()->SetTitle(xTitle.c_str());
  frame->GetYaxis()->SetTitle(yTitle.c_str());
  frame->GetXaxis()->SetTitleSize(0.050);
  frame->GetYaxis()->SetTitleSize(0.050);
  frame->GetXaxis()->SetLabelSize(0.042);
  frame->GetYaxis()->SetLabelSize(0.042);
  frame->GetYaxis()->SetTitleOffset(1.25);

  gL->SetMarkerStyle(20);
  gL->SetMarkerSize(1.2);
  gL->SetMarkerColor(kBlue+1);
  gL->SetLineColor(kBlue+1);

  gR->SetMarkerStyle(21);
  gR->SetMarkerSize(1.2);
  gR->SetMarkerColor(kRed+1);
  gR->SetLineColor(kRed+1);

  gL->Draw("PE SAME");
  gR->Draw("PE SAME");

  TLine* identity=nullptr;
  if(drawIdentity) {
    identity=new TLine(xmin,xmin,xmax,xmax);
    identity->SetLineStyle(2);
    identity->SetLineWidth(2);
    identity->SetLineColor(kGray+2);
    identity->Draw("SAME");
  }

  const double rAll=Pearson(allX,allY);
  const double rL=Pearson(lX,lY);
  const double rR=Pearson(rX,rY);

  TLegend* leg=new TLegend(0.16,0.69,0.54,0.88);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->SetTextSize(0.030);
  leg->AddEntry(gL,Form("Side L   (#rho = %.3f)",rL),"pe");
  leg->AddEntry(gR,Form("Side R   (#rho = %.3f)",rR),"pe");
  leg->AddEntry((TObject*)0,Form("All channels: #rho = %.3f",rAll),"");
  if(identity) leg->AddEntry(identity,"y = x","l");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextFont(42);
  latex.SetTextSize(0.040);
  latex.DrawLatex(0.16,0.94,"CMS #it{Private work}");
  latex.SetTextSize(0.034);
  latex.DrawLatex(0.64,0.94,"BTL Test Beam");

  c->Modified();
  c->Update();

  c->SaveAs(Form("%s/%s.png",outputDir.c_str(),canvasName.c_str()));
  c->SaveAs(Form("%s/%s.pdf",outputDir.c_str(),canvasName.c_str()));

  std::cout << "[PLOT] " << canvasName
            << " : rho(all)=" << rAll
            << ", rho(L)=" << rL
            << ", rho(R)=" << rR
            << std::endl;

  delete leg;
  if(identity) delete identity;
  delete frame;
  delete c;
  delete gL;
  delete gR;
}

void compareCombinedWhiteVsSlopeLUT(
    const char* combinedRootFileName,
    const char* slopeLookupTSV,
    const char* awcRootFileName="",
    const char* outputDirectory="./combined_vs_slopeLUT",
    int selectedIth2=32,
    double selectedVov=3.00,
    int selectedEnergyBin=1,
    int firstBar=3,
    int lastBar=12)
{
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);

  const std::string outputDir=outputDirectory;
  gSystem->mkdir(outputDir.c_str(),kTRUE);

  TFile* combinedFile=TFile::Open(combinedRootFileName,"READ");
  if(!combinedFile || combinedFile->IsZombie()) {
    std::cerr << "[ERROR] Cannot open combined ROOT file: " << combinedRootFileName << std::endl;
    return;
  }

  TFile* awcFile=combinedFile;
  bool separateAWCFile=false;

  if(awcRootFileName && std::string(awcRootFileName).size()>0) {
    awcFile=TFile::Open(awcRootFileName,"READ");
    separateAWCFile=true;

    if(!awcFile || awcFile->IsZombie()) {
      std::cerr << "[ERROR] Cannot open AWC ROOT file: " << awcRootFileName << std::endl;
      combinedFile->Close();
      delete combinedFile;
      return;
    }
  }

  std::map<SlopeKey,SlopeLUTRecord> slopeRecords;
  if(!ReadSlopeLUTTSV(slopeLookupTSV,slopeRecords)) {
    if(separateAWCFile) { awcFile->Close(); delete awcFile; }
    combinedFile->Close();
    delete combinedFile;
    return;
  }

  const int selectedVov100=static_cast<int>(std::lround(100.*selectedVov));
  std::vector<CombinedLUTPoint> points;

  for(int bar=firstBar;bar<=lastBar;++bar) {
    for(const std::string side:{"L","R"}) {
      const std::string profileName=(side=="L")
        ? Form("p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,selectedVov,selectedIth2,selectedEnergyBin)
        : Form("p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,selectedVov,selectedIth2,selectedEnergyBin);

      const std::string combinedFitName=Form("f_white4Par_%s",profileName.c_str());
      TF1* combinedFit=dynamic_cast<TF1*>(combinedFile->Get(combinedFitName.c_str()));

      if(!combinedFit) {
        std::cerr << "[MISSING] Combined fit: " << combinedFitName << std::endl;
        continue;
      }

      const SlopeKey key=std::make_tuple(bar,side,selectedIth2,selectedVov100,selectedEnergyBin);
      auto slopeIt=slopeRecords.find(key);

      if(slopeIt==slopeRecords.end()) {
        std::cerr << "[MISSING] Slope-LUT TSV entry: bar " << bar << " " << side << std::endl;
        continue;
      }

      const std::string awcFitName=Form("f_AWClookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",bar,side.c_str(),selectedVov,selectedIth2,selectedEnergyBin);
      TF1* awcFit=dynamic_cast<TF1*>(awcFile->Get(awcFitName.c_str()));

      if(!awcFit) {
        std::cerr << "[MISSING] Raw AWC fit: " << awcFitName << std::endl;
        continue;
      }

      const double q1Comb=combinedFit->GetParameter(1);
      const double q1CombErr=std::abs(combinedFit->GetParError(1));
      const double bComb=combinedFit->GetParameter(3);
      const double bCombErr=std::abs(combinedFit->GetParError(3));

      if(!std::isfinite(q1Comb) || !std::isfinite(q1CombErr) || !std::isfinite(bComb) || !std::isfinite(bCombErr) || std::abs(bComb)<1.e-15) continue;

      const double q1Comb_uA=q1Comb/1000.;
      const double q1Comb_uAErr=q1CombErr/1000.;
      const double invBComb=1./bComb;
      const double invBCombErr=bCombErr/(bComb*bComb);

      const double bLUT=slopeIt->second.p1;
      const double bLUTErr=std::abs(slopeIt->second.p1Err);

      if(!std::isfinite(bLUT) || !std::isfinite(bLUTErr) || std::abs(bLUT)<1.e-15) continue;

      const double invBLUT=1./bLUT;
      const double invBLUTErr=bLUTErr/(bLUT*bLUT);

      const double awcRaw=awcFit->GetParameter(1)/1000.;
      const double awcRawErr=std::abs(awcFit->GetParError(1))/1000.;

      CombinedLUTPoint p;
      p.bar=bar;
      p.side=side;
      p.q1Comb=q1Comb;
      p.q1CombErr=q1CombErr;
      p.q1Comb_uA=q1Comb_uA;
      p.q1Comb_uAErr=q1Comb_uAErr;
      p.bComb=bComb;
      p.bCombErr=bCombErr;
      p.invBComb=invBComb;
      p.invBCombErr=std::abs(invBCombErr);
      p.bLUT=bLUT;
      p.bLUTErr=bLUTErr;
      p.invBLUT=invBLUT;
      p.invBLUTErr=std::abs(invBLUTErr);
      p.awcRaw=awcRaw;
      p.awcRawErr=awcRawErr;

      points.push_back(p);

      std::cout << "[CHANNEL] bar " << bar << " " << side
                << " : q1_comb/1000=" << q1Comb_uA
                << " uA, b_comb=" << bComb
                << ", AWC_raw=" << awcRaw
                << " uA, b_LUT=" << bLUT
                << std::endl;
    }
  }

  if(points.empty()) {
    std::cerr << "[ERROR] No valid channel points collected." << std::endl;
    if(separateAWCFile) { awcFile->Close(); delete awcFile; }
    combinedFile->Close();
    delete combinedFile;
    return;
  }

  const std::string tsvName=outputDir+"/combined_vs_slopeLUT_parameters.tsv";
  std::ofstream out(tsvName);

  out << "bar\tside\tq1Comb\tq1CombErr\tq1Comb_uA\tq1Comb_uAErr\tbComb\tbCombErr\tinvBComb\tinvBCombErr\tbLUT\tbLUTErr\tinvBLUT\tinvBLUTErr\tawcRaw_uA\tawcRawErr_uA\n";
  out << std::setprecision(12);

  for(const auto& p:points) {
    out << p.bar << "\t" << p.side << "\t"
        << p.q1Comb << "\t" << p.q1CombErr << "\t"
        << p.q1Comb_uA << "\t" << p.q1Comb_uAErr << "\t"
        << p.bComb << "\t" << p.bCombErr << "\t"
        << p.invBComb << "\t" << p.invBCombErr << "\t"
        << p.bLUT << "\t" << p.bLUTErr << "\t"
        << p.invBLUT << "\t" << p.invBLUTErr << "\t"
        << p.awcRaw << "\t" << p.awcRawErr << "\n";
  }

  out.close();

  DrawCorrelationPlot(points,0,0,"1/b_{comb}  [ns #upoint ADC / #muA]","q_{1}^{comb}/1000  [#muA]","q1Comb_vs_invBComb",outputDir,false);
  DrawCorrelationPlot(points,1,0,"1/b_{LUT}  [ns #upoint ADC / #muA]","q_{1}^{comb}/1000  [#muA]","q1Comb_vs_invBLUT",outputDir,false);
  DrawCorrelationPlot(points,2,0,"AWC_{raw}^{Slope-LUT}  [#muA]","q_{1}^{comb}/1000  [#muA]","q1Comb_vs_rawAWC",outputDir,true);
  DrawCorrelationPlot(points,3,1,"b_{LUT}  [#muA/(ns #upoint ADC)]","b_{comb}  [#muA/(ns #upoint ADC)]","bComb_vs_bLUT",outputDir,true);

  if(separateAWCFile) {
    awcFile->Close();
    delete awcFile;
  }

  combinedFile->Close();
  delete combinedFile;

  std::cout << "\n============================================================\n"
            << "Combined White-fit vs Slope-LUT comparison completed\n"
            << "  valid channels = " << points.size() << "\n"
            << "  TSV            = " << tsvName << "\n"
            << "  plots          = " << outputDir << "\n"
            << "============================================================"
            << std::endl;
}
