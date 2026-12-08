// DN-26-014 -- threshold scan of the DUT-REF Gaussian means.
// From Lab5015Analysis, after source scripts/setup.sh:
//   root -l -b
//   gInterpreter->AddIncludePath(gSystem->WorkingDirectory());
//   .L src/SetTDRStyle.cc
//   .L plots/Offset_studies/plotDeltaTThresholdScan_AN.C
//   plotDeltaTThresholdScan_AN()
// The input ROOT file is READ-only. No fit is repeated.
#include "../../interface/SetTDRStyle.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TBox.h"
#include "TColor.h"
#include "TStyle.h"
#include "TString.h"
#include "TSystem.h"
#include "TAxis.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <vector>
#include <utility>

namespace threshold_scan_an {
constexpr int nBars = 16;
struct Channel {
    bool valid = false;
    double mean = 0., error = 0., sigma = 0., sigmaError = 0., chi2 = 0.;
    int ndf = 0;
};
using Side = std::array<Channel,nBars>;
using Row = std::array<Side,2>;
using Scan = std::map<int,Row>;
struct Stats {
    int n = 0;
    double mean = 0., rms = 0., min = 0., max = 0., rmsZero = 0., maxAbs = 0.;
};


struct RmsVsThresholdResult
{
  std::array<double,16> rmsL{};
  std::array<double,16> rmsR{};
  std::array<double,16> errL{};
  std::array<double,16> errR{};
  std::array<int,16>    nL{};
  std::array<int,16>    nR{};
};



RmsVsThresholdResult computeRmsVsThresholdPerBar(
    const std::vector<int>& thresholds,
    const std::map<int,std::array<double,16>>& meanLMap,
    const std::map<int,std::array<double,16>>& meanRMap,
    const std::map<int,std::array<bool,16>>& validLMap,
    const std::map<int,std::array<bool,16>>& validRMap)
{
  RmsVsThresholdResult out;

  for(int bar = 0; bar < 16; ++bar)
  {
    // --- L side
    std::vector<double> valsL;
    for(const auto& th : thresholds)
    {
      if(validLMap.at(th)[bar]) valsL.push_back(meanLMap.at(th)[bar]);
    }

    out.nL[bar] = valsL.size();
    if(valsL.size() >= 2)
    {
      double mean = 0.;
      for(const auto& v : valsL) mean += v;
      mean /= valsL.size();

      double s2 = 0.;
      for(const auto& v : valsL) s2 += (v-mean)*(v-mean);
      s2 /= valsL.size();

      out.rmsL[bar] = std::sqrt(s2);

      // stima approssimata dell'errore sul RMS
      out.errL[bar] = out.rmsL[bar] / std::sqrt(2.*(valsL.size()-1));
    }
    else
    {
      out.rmsL[bar] = 0.;
      out.errL[bar] = 0.;
    }

    // --- R side
    std::vector<double> valsR;
    for(const auto& th : thresholds)
    {
      if(validRMap.at(th)[bar]) valsR.push_back(meanRMap.at(th)[bar]);
    }

    out.nR[bar] = valsR.size();
    if(valsR.size() >= 2)
    {
      double mean = 0.;
      for(const auto& v : valsR) mean += v;
      mean /= valsR.size();

      double s2 = 0.;
      for(const auto& v : valsR) s2 += (v-mean)*(v-mean);
      s2 /= valsR.size();

      out.rmsR[bar] = std::sqrt(s2);
      out.errR[bar] = out.rmsR[bar] / std::sqrt(2.*(valsR.size()-1));
    }
    else
    {
      out.rmsR[bar] = 0.;
      out.errR[bar] = 0.;
    }
  }

  return out;
}


Stats summarize(const std::vector<double>& v) {
    Stats s; s.n = static_cast<int>(v.size());
    if (v.empty()) return s;
    s.min = *std::min_element(v.begin(),v.end());
    s.max = *std::max_element(v.begin(),v.end());
    for (double x : v) { s.mean += x; s.rmsZero += x*x; }
    s.mean /= s.n;
    s.rmsZero = std::sqrt(s.rmsZero/s.n);
    for (double x : v) s.rms += (x-s.mean)*(x-s.mean);
    s.rms = std::sqrt(s.rms/s.n);
    s.maxAbs = std::max(std::abs(s.min),std::abs(s.max));
    return s;
}
std::vector<double> means(const Side& side) {
    std::vector<double> v;
    for (const auto& ch : side) if (ch.valid) v.push_back(ch.mean);
    return v;
}
std::vector<double> differences(const Side& side, const Side& base) {
    std::vector<double> v;
    for (int i=0;i<nBars;++i)
        if (side[i].valid && base[i].valid) v.push_back(side[i].mean-base[i].mean);
    return v;
}
Channel read(TFile& file, int bar, int side, int th, double vov, int energyBin) {
    Channel ch;
    TString key = Form("f_h1_deltaT_t%c_tAveRefCor_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
                       side==0?'L':'R',bar,vov,th,energyBin);
    TF1* f = nullptr;
    file.GetObject(key.Data(),f);
    if (!f || f->GetNpar()!=3) {
        std::cerr << "[MISSING] " << key << '\n'; return ch;
    }
    ch.mean=f->GetParameter(1); ch.error=f->GetParError(1);
    ch.sigma=f->GetParameter(2); ch.sigmaError=f->GetParError(2);
    ch.chi2=f->GetChisquare(); ch.ndf=f->GetNDF();
    ch.valid=std::isfinite(ch.mean) && std::isfinite(ch.error) && ch.error>0.
        && std::isfinite(ch.sigma) && ch.sigma>0. && std::isfinite(ch.sigmaError)
        && ch.sigmaError>=0. && std::isfinite(ch.chi2) && ch.chi2>=0. && ch.ndf>0;
    if (!ch.valid) std::cerr << "[INVALID] " << key << '\n';
    return ch;
}
void canvasStyle(TCanvas& c, bool map) {
    c.SetLeftMargin(0.15); c.SetRightMargin(map?0.20:0.05);
    c.SetBottomMargin(0.13); c.SetTopMargin(0.08);
    c.SetTicks(1,1); c.SetGridx(false); c.SetGridy(false);
}
// Separate TLatex calls: independent of global CMS_lumi variables.
void header(TCanvas& c, const TString& info, bool map) {
    c.cd(); TLatex t; t.SetNDC(); t.SetTextColor(kBlack);
    const double l=c.GetLeftMargin(), r=c.GetRightMargin(), top=1.-c.GetTopMargin();
    // Same vertical spacing for graphs and heatmaps.
    const double y=top+0.0096;
    t.SetTextAlign(11); t.SetTextFont(61); t.SetTextSize(0.0576);
    t.DrawLatex(l,y,"CMS");
    t.SetTextFont(52); t.SetTextSize(0.0438);
    t.DrawLatex(l+0.10,y,"Private Work");
    t.SetTextAlign(31); t.SetTextFont(42); t.SetTextSize(0.040);
    t.DrawLatex(map?0.80:1.-r,y,"BTL Test Beam");
    // Heatmaps keep only the CMS / Private Work / BTL Test Beam header.
    if (map) return;
    t.SetTextAlign(22); t.SetTextFont(62); t.SetTextColor(kRed+1);
    t.SetTextSize(0.030);
    t.DrawLatex(0.5*(l+1.-r),0.86,info);
}
void save(TCanvas& c, const TString& stem) {
    c.Modified(); c.Update(); c.SaveAs(stem+".pdf"); c.SaveAs(stem+".png");
}
void graph(const Row& row, int th, int refBar, double vov, int energyBin,
           bool useSigma, double ymin, double ymax, const TString& stem) {
    TGraphErrors gr[2];
    for (int s=0;s<2;++s) {
        for (int i=0;i<nBars;++i) {
            const auto& ch=row[s][i];
            if (!ch.valid) continue;
            int p=gr[s].GetN();
            gr[s].SetPoint(p,i,ch.mean); gr[s].SetPointError(p,0.,useSigma?ch.sigma:ch.error);
        }
        gr[s].SetMarkerStyle(s==0?20:21); gr[s].SetMarkerSize(1.1);
        gr[s].SetMarkerColor(s==0?kRed+1:kBlue+1); gr[s].SetLineColor(s==0?kRed+1:kBlue+1);
        gr[s].SetLineWidth(2);
    }
    TH1F frame("threshold_scan_frame",";DUT bar index;Mean #Delta t [ps]",17,-1.,16.);
    frame.SetDirectory(nullptr); frame.SetStats(false);
    frame.SetMinimum(ymin); frame.SetMaximum(ymax);
    frame.GetXaxis()->SetNdivisions(17,kFALSE);
    frame.GetXaxis()->ChangeLabel(1,-1,0.); frame.GetXaxis()->ChangeLabel(-1,-1,0.);
    frame.GetXaxis()->SetLabelSize(0.040); frame.GetYaxis()->SetTitleOffset(1.40);
    TCanvas c("c_threshold_scan_graph","",1000,700); canvasStyle(c,false);
    frame.Draw("AXIS");
    // Do not connect across missing channels.
    for (int s=0;s<2;++s) gr[s].Draw(gr[s].GetN()==nBars?"LP SAME":"P SAME");
    TLegend leg(0.19,0.710,0.91,0.815);
    leg.SetFillStyle(0); leg.SetBorderSize(0); leg.SetTextFont(42); leg.SetTextSize(0.031);
    for (int s=0;s<2;++s) {
        Stats st=summarize(means(row[s]));
        TString label = st.n==nBars ? TString::Format("%c channels: #LT#mu#GT = %.1f ps, RMS = %.1f ps",s==0?'L':'R',st.mean,st.rms)
                                     : TString::Format("%c channels: %d/16 valid fits",s==0?'L':'R',st.n);
        leg.AddEntry(&gr[s],label,gr[s].GetN()==nBars?"lep":"ep");
    }
    leg.Draw();
    header(c,Form("PKU AA (FE4587) | V_{OV} = %.2f V | th = %d DAC | REF bar %d",vov,th,refBar),false);
    if (energyBin!=1) {
        TLatex t; t.SetNDC(); t.SetTextSize(0.022); t.SetTextAlign(22); t.SetTextColor(kRed+1);
        t.DrawLatex(0.55,0.835,Form("Energy bin %02d",energyBin));
    }
    save(c,stem);
}
void palette(bool relative) {
    if (!relative) { gStyle->SetPalette(kBird); gStyle->SetNumberContours(50); return; }
    // Blue (negative), near-white (zero), red (positive), symmetric limits.
    constexpr int n=101;
    static int first=-1;
    if (first<0) {
        double stop[]={0.,0.5,1.};
        double red[]={0.13,0.97,0.70}, green[]={0.32,0.97,0.12}, blue[]={0.70,0.97,0.16};
        first=TColor::CreateGradientColorTable(3,stop,red,green,blue,n);
    }
    int colors[n]; for (int i=0;i<n;++i) colors[i]=first+i;
    gStyle->SetPalette(n,colors); gStyle->SetNumberContours(n);
}
void heatmap(const Scan& scan, const Row& base, int side, bool relative, int nominal,
             int refBar, double vov, int energyBin, double zmin, double zmax, const TString& stem) {
    palette(relative);
    const int nt=static_cast<int>(scan.size());
    TH2D h("threshold_scan_map","",nBars,-0.5,15.5,nt,0.5,nt+0.5);
    h.SetDirectory(nullptr); h.SetStats(false);
    h.GetXaxis()->SetTitle("DUT bar index"); h.GetYaxis()->SetTitle("i_{th2} [DAC]");
    h.GetZaxis()->SetTitle(relative?"#delta#mu [ps]":"Mean #Delta t [ps]");
    h.GetXaxis()->SetLabelSize(0.042); h.GetYaxis()->SetLabelSize(0.042);
    h.GetZaxis()->SetLabelSize(0.033); h.GetZaxis()->SetTitleSize(0.040);
    h.GetYaxis()->SetTitleOffset(1.25); h.GetZaxis()->SetTitleOffset(1.25);
    h.GetXaxis()->SetNdivisions(nBars,kFALSE); h.GetYaxis()->SetNdivisions(nt,kFALSE);
    for (int i=0;i<nBars;++i) h.GetXaxis()->SetBinLabel(i+1,Form("%d",i));
    std::vector<std::pair<int,int>> missing;
    int j=0;
    for (const auto& item:scan) {
        ++j; h.GetYaxis()->SetBinLabel(j,Form("%d",item.first));
        for (int i=0;i<nBars;++i) {
            const auto& ch=item.second[side][i];
            if (!ch.valid || (relative && !base[side][i].valid)) { missing.emplace_back(i,j); continue; }
            h.SetBinContent(i+1,j,relative?ch.mean-base[side][i].mean:ch.mean);
            // For absolute maps retain mean uncertainty; relative maps are
            // point estimates only (no independence assumption for the baseline).
            if (!relative) h.SetBinError(i+1,j,ch.error);
        }
    }
    h.SetMinimum(zmin); h.SetMaximum(zmax);
    TCanvas c("c_threshold_scan_map","",1000,700); canvasStyle(c,true);
    h.Draw("COLZ"); c.Update();
    TBox box; box.SetFillColor(kGray+1); box.SetFillStyle(1001); box.SetLineColor(kGray+1);
    for (const auto& cell:missing)
        box.DrawBox(cell.first-0.5,cell.second-0.5,cell.first+0.5,cell.second+0.5);
    // Draw axes on top of the mask; zero in a relative map is a valid colour.
    c.RedrawAxis();
    TString info=Form("PKU AA (FE4587) | V_{OV} = %.2f V | REF bar %d | %c channels",vov,refBar,side==0?'L':'R');
    if (relative) info+=Form(" | baseline %d DAC",nominal);
    header(c,info,true);
    if (!missing.empty() || energyBin!=1) {
        TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.026); t.SetTextAlign(11);
        TString note;
        if (!missing.empty()) note="Grey cells: missing/invalid fit";
        if (energyBin!=1) { if (!note.IsNull()) note+=" | "; note+=Form("Energy bin %02d",energyBin); }
        t.DrawLatex(0.15,0.025,note);
    }
    save(c,stem);
}
} // namespace threshold_scan_an

void plotDeltaTThresholdScan_AN(
    const char* inputFile="plots/PKU_AA_83/refCharacterization/Offset_studies/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    int refBar=7, int nominal=12,
    const char* outDir="plots/Offset_studies/AN_time_calib/threshold_scan",
    bool useSigma=true, double vov=3.0, int energyBin=1,
    int exampleA=10, int exampleB=18,
    std::vector<int> thresholds={7,8,9,10,11,12,13,18,25,32}) {
    using namespace threshold_scan_an;
    if (!inputFile || !*inputFile || !outDir || !*outDir || refBar<0 || refBar>=nBars ||
        !std::isfinite(vov) || vov<=0. || energyBin<1 || thresholds.empty()) {
        std::cerr<<"[ERROR] Invalid arguments\n"; return;
    }
    std::sort(thresholds.begin(),thresholds.end());
    thresholds.erase(std::unique(thresholds.begin(),thresholds.end()),thresholds.end());
    if (thresholds.front()<0 || !std::binary_search(thresholds.begin(),thresholds.end(),nominal)) {
        std::cerr<<"[ERROR] Threshold list must be non-negative and contain the baseline\n"; return;
    }
    std::unique_ptr<TFile> f(TFile::Open(inputFile,"READ"));
    if (!f || f->IsZombie()) { std::cerr<<"[ERROR] Cannot open "<<inputFile<<'\n'; return; }
    Scan scan;
    int count=0;
    for (int th:thresholds) {
        Row& row=scan[th];
        for (int s=0;s<2;++s) for (int i=0;i<nBars;++i) {
            row[s][i]=read(*f,i,s,th,vov,energyBin); count+=row[s][i].valid;
        }
    }
    f->Close();
    const Row& base=scan.at(nominal);
    if (!count) { std::cerr<<"[ERROR] No valid fits. No output written.\n"; return; }
    if (gSystem->mkdir(outDir,kTRUE)!=0 && gSystem->AccessPathName(outDir)) {
        std::cerr<<"[ERROR] Cannot create "<<outDir<<'\n'; return;
    }
    const TString stem=Form("%s/threshold_scan_REF_%d_Vov%.2f_energyBin%02d_base%02d",outDir,refBar,vov,energyBin,nominal);
    std::ofstream csv((stem+"_channels.csv").Data()), stats((stem+"_summary.csv").Data()), meta((stem+"_info.txt").Data());
    if (!csv || !stats || !meta) { std::cerr<<"[ERROR] Cannot open output files\n"; return; }
    csv<<std::setprecision(12)<<"threshold_DAC,bar,side,valid,mean_ps,mean_error_ps,sigma_ps,sigma_error_ps,chi2,ndf,delta_mu_ps\n";
    stats<<std::setprecision(12)<<"threshold_DAC,side,N_valid,mean_ps,RMS_ps,min_ps,max_ps,peak_to_peak_ps,N_paired,mean_delta_ps,RMS_delta_centered_ps,RMS_delta_about_zero_ps,max_abs_delta_ps\n";
    meta<<"Input: "<<inputFile<<"\nDUT: PKU AA (FE4587), config 83\nREF bar (user-supplied, verify provenance): "<<refBar
        <<"\nVov [V]: "<<vov<<"\nEnergy bin: "<<energyBin<<"\nBaseline [DAC]: "<<nominal
        <<"\nGraph vertical bars: "<<(useSigma?"Gaussian sigma":"mean fit error")<<"\nThreshold rows are equally spaced categories.\n";
    double amin=std::numeric_limits<double>::infinity(), amax=-amin, dmax=0.;
    int paired=0;
    for (const auto& item:scan) for (int s=0;s<2;++s) {
        int th=item.first; const Side& side=item.second[s]; char name=s==0?'L':'R';
        Stats a=summarize(means(side)), d=summarize(differences(side,base[s]));
        paired+=d.n;
        stats<<th<<','<<name<<','<<a.n<<',';
        if (a.n) { stats<<a.mean<<','<<a.rms<<','<<a.min<<','<<a.max<<','<<a.max-a.min; amin=std::min(amin,a.min); amax=std::max(amax,a.max); }
        else stats<<",,,,";
        stats<<','<<d.n<<',';
        if (d.n) { stats<<d.mean<<','<<d.rms<<','<<d.rmsZero<<','<<d.maxAbs; dmax=std::max(dmax,d.maxAbs); }
        else stats<<",,,";
        stats<<'\n';
        std::cout<<"th="<<th<<" "<<name<<" N="<<a.n<<"/16";
        if (a.n) std::cout<<" mean="<<a.mean<<" RMS="<<a.rms;
        if (d.n) std::cout<<" Npaired="<<d.n<<" meanDelta="<<d.mean<<" maxAbsDelta="<<d.maxAbs;
        std::cout<<'\n';
        for (int i=0;i<nBars;++i) {
            const Channel& ch=side[i];
            csv<<th<<','<<i<<','<<name<<','<<ch.valid<<',';
            if (ch.valid) csv<<ch.mean<<','<<ch.error<<','<<ch.sigma<<','<<ch.sigmaError<<','<<ch.chi2<<','<<ch.ndf;
            else csv<<",,,,,";
            csv<<',';
            if (ch.valid && base[s][i].valid) csv<<ch.mean-base[s][i].mean;
            csv<<'\n';
        }
    }
    const double zlo=100.*std::floor(amin/100.), zhi=std::max(zlo+100.,100.*std::ceil(amax/100.));
    const double dz=std::max(5.,5.*std::ceil(dmax/5.));
    meta<<"Threshold settings [DAC]:";
    for (int th:thresholds) meta<<' '<<th;
    meta<<'\n';
    meta<<"Valid fits: "<<count<<'/'<<2*nBars*scan.size()<<"\nAbsolute Z range [ps]: "<<zlo<<" to "<<zhi
        <<"\nRelative Z range [ps]: "<<-dz<<" to "<<dz<<"\nStatistics with N<16 refer to incomplete sets; compare only matched channels.\n";
    csv.close(); stats.close(); meta.close();
    if (!csv || !stats || !meta) { std::cerr<<"[ERROR] Writing numerical output failed\n"; return; }
    setTDRStyle(); gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetEndErrorSize(3);
    // Example graphs must share a range including all displayed error bars.
    double lo=std::numeric_limits<double>::infinity(), hi=-lo;
    bool completeExamples=true;
    for (int th:{exampleA,exampleB}) {
        auto it=scan.find(th);
        if (it==scan.end()) { completeExamples=false; continue; }
        for (const Side& side:it->second) for (const Channel& ch:side) {
            if (!ch.valid) { completeExamples=false; continue; }
            const double e=useSigma?ch.sigma:ch.error;
            lo=std::min(lo,ch.mean-e); hi=std::max(hi,ch.mean+e);
        }
    }
    if (completeExamples) {
        const double span=std::max(hi-lo,100.);
        const double ymin=100.*std::floor((lo-0.08*span)/100.);
        const double ymax=100.*std::ceil((hi+0.48*span)/100.);
        for (int th:{exampleA,exampleB})
            graph(scan.at(th),th,refBar,vov,energyBin,useSigma,ymin,ymax,
                stem+Form("_example_th%02d%s",th,useSigma?"":"_meanErrors"));
    } else std::cerr<<"[WARNING] Example pair incomplete: neither example graph regenerated.\n";
    for (int s=0;s<2;++s) heatmap(scan,base,s,false,nominal,refBar,vov,energyBin,zlo,zhi,stem+Form("_absolute_%c",s==0?'L':'R'));
    if (paired) for (int s=0;s<2;++s) heatmap(scan,base,s,true,nominal,refBar,vov,energyBin,-dz,dz,stem+Form("_relative_%c",s==0?'L':'R'));
    else std::cerr<<"[WARNING] No valid baseline channels: relative maps skipped.\n";
    palette(false);
    std::cout<<"[INFO] Valid fits: "<<count<<'/'<<2*nBars*scan.size()<<"\n[INFO] Output stem: "<<stem<<'\n';
    if (count!=static_cast<int>(2*nBars*scan.size()))
        std::cerr<<"[WARNING] Incomplete scan. Grey cells are not zero offsets. Check the CSV before using in the note.\n";
}

