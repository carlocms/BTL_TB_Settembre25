// DN-26-014: REF-bar scan at fixed threshold. All ROOT inputs READ-only.
// Run from the repository root after source scripts/setup.sh:
//   root -l -b
//   gInterpreter->AddIncludePath(gSystem->WorkingDirectory());
//   .L src/SetTDRStyle.cc
//   .L plots/Offset_studies/plotDeltaTReferenceScan_AN.C
//   plotDeltaTReferenceScan_AN()
// REF 07 uses the original file outside REF_07. Verify provenance in CFG/logs.
#include "../../interface/SetTDRStyle.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1F.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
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

#include <string>
#include <set>

namespace reference_scan_an {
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

// Global statistics and recentered comparisons require all 16 DUT bars.
struct Result {
    Stats absolute;
    bool complete=false, comparable=false;
    double shift=0., residualRms=0., residualMax=0.;
};
Result compare(const Side& side, const Side& baseline) {
    Result r;
    r.absolute=summarize(means(side));
    r.complete=(r.absolute.n==nBars);
    const Stats b=summarize(means(baseline));
    r.comparable=r.complete && b.n==nBars;
    if (r.comparable) {
        r.shift=r.absolute.mean-b.mean;
        std::vector<double> residuals;
        for (int i=0;i<nBars;++i)
            residuals.push_back((side[i].mean-r.absolute.mean)-(baseline[i].mean-b.mean));
        const Stats st=summarize(residuals);
        r.residualRms=st.rmsZero;
        r.residualMax=st.maxAbs;
    }
    return r;
}
using Results=std::map<int,std::array<Result,2>>;
TString pathForRef(const TString& dir,int ref) {
    const char* base="moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C";
    if (ref==7) return TString::Format("%s/%s.root",dir.Data(),base);
    return TString::Format("%s/REF_%02d/%s_REF_%02d.root",dir.Data(),ref,base,ref);
}
struct Range {
    double lo=std::numeric_limits<double>::infinity(), hi=-lo;
    void add(double y,double e=0.) {lo=std::min(lo,y-e);hi=std::max(hi,y+e);}
    bool valid() const {return std::isfinite(lo)&&std::isfinite(hi)&&hi>=lo;}
};
std::pair<double,double> limits(const Range& r,bool nonnegative=false,double head=0.48) {
    if (!r.valid()) return {0.,1.};
    const double span=std::max(r.hi-(nonnegative?0.:r.lo),1.);
    // Round to a convenient step without clipping the data or error bars.
    const double step=std::pow(10.,std::floor(std::log10(span))-1.);
    double lo=step*std::floor((r.lo-0.08*span)/step);
    double hi=step*std::ceil((r.hi+head*span)/step);
    if (nonnegative) lo=0.;
    if (hi<=lo) hi=lo+step;
    return {lo,hi};
}
struct Series {
    TGraphErrors g;
    TString label;
    int color=kBlack,marker=20,line=1;
    bool errors=false;
};
void point(Series& s,int x,double y,double ey=0.) {
    const int n=s.g.GetN(); s.g.SetPoint(n,x,y);s.g.SetPointError(n,0.,ey);
    s.errors=s.errors || ey>0.;
}
void draw(std::vector<Series>& series, const char* xTitle,const char* yTitle,
          int xmin,int xmax,double ymin,double ymax,const TString& info,const TString& stem,
          bool zeroLine=false) {
    bool any=false;for (const auto& s:series) any=any||s.g.GetN()>0;
    if (!any) {std::cerr<<"[WARNING] No valid points: "<<stem<<'\n';return;}
    TH1F frame("ref_scan_frame",Form(";%s;%s",xTitle,yTitle),xmax-xmin+2,xmin-1.,xmax+1.);
    frame.SetDirectory(nullptr);frame.SetStats(false);frame.SetMinimum(ymin);frame.SetMaximum(ymax);
    frame.GetXaxis()->SetNdivisions(xmax-xmin+2,kFALSE);
    frame.GetXaxis()->ChangeLabel(1,-1,0.);frame.GetXaxis()->ChangeLabel(-1,-1,0.);
    frame.GetXaxis()->SetLabelSize(0.040);frame.GetYaxis()->SetTitleOffset(1.40);
    TCanvas c("c_reference_scan","",1000,700);canvasStyle(c,false);
    frame.Draw("AXIS");
    TLine zero;
    if (zeroLine && ymin<0. && ymax>0.) {zero.SetLineColor(kGray+2);zero.SetLineStyle(2);zero.DrawLine(xmin-1.,0.,xmax+1.,0.);}
    int nSeries=0;for(const auto& s:series) if(s.g.GetN()) ++nSeries;
    const double top=0.815;
    const double height=std::min(0.20,0.052*nSeries);
    TLegend leg(0.19,top-height,0.91,top);
    leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextFont(42);leg.SetTextSize(0.031);
    for (auto& s:series) {
        if (!s.g.GetN()) continue;
        s.g.SetMarkerStyle(s.marker);s.g.SetMarkerSize(1.1);
        s.g.SetMarkerColor(s.color);s.g.SetLineColor(s.color);s.g.SetLineWidth(2);s.g.SetLineStyle(s.line);
        // Never draw lines across missing bars / REF selections.
        const bool contiguous=s.g.GetN()==xmax-xmin+1;
        s.g.Draw(contiguous?"LP SAME":"P SAME");
        leg.AddEntry(&s.g,s.label,contiguous?(s.errors?"lep":"lp"):(s.errors?"ep":"p"));
    }
    leg.Draw();header(c,info,false);save(c,stem);
}
std::vector<Series> twoSides() {
    std::vector<Series> v(2);
    v[0].color=kRed+1;v[0].marker=20;v[0].label="L channels";
    v[1].color=kBlue+1;v[1].marker=21;v[1].label="R channels";
    return v;
}
} // namespace reference_scan_an

void plotDeltaTReferenceScan_AN(
    const char* baseDir="plots/PKU_AA_83/refCharacterization/Offset_studies",
    int threshold=12, int baselineRef=7,
    const char* outDir="plots/Offset_studies/AN_time_calib/reference_scan",
    bool useSigma=true, double vov=3.0, int energyBin=1,
    std::vector<int> overlayRefs={4,7,11}) {
    using namespace reference_scan_an;
    if (!baseDir||!*baseDir||!outDir||!*outDir||baselineRef<0||baselineRef>=nBars||
        threshold<0||!std::isfinite(vov)||vov<=0.||energyBin<1) {
        std::cerr<<"[ERROR] Invalid arguments\n";return;
    }
    // The filenames encode the actual acquisition Vov, not the requested fit Vov.
    // This macro is dedicated to the supplied PKU AA config83 file layout.
    if (std::abs(vov-3.0)>1.e-9) {
        std::cerr<<"[ERROR] This input layout is for Vov3.00 only. Adapt pathForRef for other datasets.\n";return;
    }
    std::sort(overlayRefs.begin(),overlayRefs.end());
    overlayRefs.erase(std::unique(overlayRefs.begin(),overlayRefs.end()),overlayRefs.end());
    if (overlayRefs.size()>3 || overlayRefs.empty()) {std::cerr<<"[ERROR] Choose 1 to 3 overlay REF bars.\n";return;}
    for(int j:overlayRefs) if(j<0||j>=nBars){std::cerr<<"[ERROR] Invalid overlay REF bar\n";return;}
    Scan scan;std::map<int,bool> opened;int nValid=0;
    Range absoluteRange;
    for(int j=0;j<nBars;++j){
        Row& row=scan[j];const TString fileName=pathForRef(baseDir,j);
        std::cout<<"[INPUT] REF "<<j<<": "<<fileName<<'\n';
        std::unique_ptr<TFile> f(TFile::Open(fileName,"READ"));
        opened[j]=f && !f->IsZombie();
        if(!opened[j]){std::cerr<<"[WARNING] Cannot open REF "<<j<<'\n';continue;}
        for(int s=0;s<2;++s)for(int i=0;i<nBars;++i){
            auto& ch=row[s][i];ch=read(*f,i,s,threshold,vov,energyBin);
            if(ch.valid){++nValid;absoluteRange.add(ch.mean,useSigma?ch.sigma:ch.error);}
        }
    }
    if(!nValid){std::cerr<<"[ERROR] No valid fits; no output written.\n";return;}
    if(gSystem->mkdir(outDir,kTRUE)!=0&&gSystem->AccessPathName(outDir)){
        std::cerr<<"[ERROR] Cannot create "<<outDir<<'\n';return;
    }
    const TString stem=Form("%s/reference_scan_th%02d_Vov%.2f_energyBin%02d_baseREF%02d%s",outDir,threshold,vov,energyBin,baselineRef,useSigma?"":"_meanErrors");
    const Row& base=scan.at(baselineRef);
    Results results;
    for(const auto& item:scan)for(int s=0;s<2;++s)results[item.first][s]=compare(item.second[s],base[s]);
    std::ofstream csv((stem+"_channels.csv").Data()),summary((stem+"_summary.csv").Data()),geometry((stem+"_commonDifferential.csv").Data()),info((stem+"_info.txt").Data());
    if(!csv||!summary||!geometry||!info){std::cerr<<"[ERROR] Cannot write output files\n";return;}
    csv<<std::setprecision(12)<<"REF_bar,DUT_bar,side,valid,mean_ps,mean_error_ps,sigma_ps,sigma_error_ps,chi2,ndf,centered_mean_ps,centered_residual_vs_baseline_ps\n";
    summary<<std::setprecision(12)<<"REF_bar,side,file_open,N_valid,complete,mean_ps,RMS_ps,min_ps,max_ps,peak_to_peak_ps,mean_shift_vs_baseline_ps,centered_residual_RMS_ps,max_abs_centered_residual_ps\n";
    geometry<<std::setprecision(12)<<"REF_bar,common_ps,half_L_minus_R_ps,common_shift_vs_baseline_ps,differential_shift_vs_baseline_ps\n";
    info<<"DUT PKU AA (FE4587), config 83\nThreshold [DAC]: "<<threshold<<"\nVov [V]: "<<vov<<"\nEnergy bin: "<<energyBin<<"\nBaseline REF: "<<baselineRef<<"\nValid fits: "<<nValid<<"/512\nREF 07 uses the original file outside REF_07. Verify selection provenance.\n"
        <<"Global statistics and centered overlays require all 16 channels of the relevant side. Centered residuals require complete baseline and comparison sides. Blank CSV fields denote unavailable quantities.\n"
        <<"Absolute graph vertical bars: "<<(useSigma?"Gaussian sigma":"fit uncertainty on mean")<<". Other graphs show descriptive estimates without error bars.\n"
        <<"Common/differential are combinations of fitted means, not separate fits to event-level sums/differences. Common includes reference electronics and geometry.\n";
    for(const auto& item:scan){
        const int j=item.first;info<<"REF "<<j<<" file: "<<pathForRef(baseDir,j)<<" open="<<opened[j]<<'\n';
        for(int s=0;s<2;++s){
            const Result& r=results.at(j)[s];const Stats& a=r.absolute;
            summary<<j<<','<<(s?'R':'L')<<','<<opened[j]<<','<<a.n<<','<<r.complete;
            if(r.complete) summary<<','<<a.mean<<','<<a.rms<<','<<a.min<<','<<a.max<<','<<a.max-a.min;
            else summary<<",,,,,";
            if(r.comparable) summary<<','<<r.shift<<','<<r.residualRms<<','<<r.residualMax;
            else summary<<",,,";
            summary<<'\n';
            std::cout<<"REF "<<j<<' '<<(s?'R':'L')<<" N="<<a.n<<"/16";
            if(r.complete)std::cout<<" mean="<<a.mean<<" RMS="<<a.rms;
            if(r.comparable)std::cout<<" centered residual RMS="<<r.residualRms;
            std::cout<<'\n';
            for(int i=0;i<nBars;++i){
                const Channel& ch=item.second[s][i];
                csv<<j<<','<<i<<','<<(s?'R':'L')<<','<<ch.valid;
                if(ch.valid)csv<<','<<ch.mean<<','<<ch.error<<','<<ch.sigma<<','<<ch.sigmaError<<','<<ch.chi2<<','<<ch.ndf;
                else csv<<",,,,,,";
                csv<<',';if(r.complete)csv<<ch.mean-a.mean;
                csv<<',';if(r.comparable)csv<<(ch.mean-a.mean)-(base[s][i].mean-results.at(baselineRef)[s].absolute.mean);
                csv<<'\n';
            }
        }
        const auto& r=results.at(j);geometry<<j;
        if(r[0].complete&&r[1].complete)geometry<<','<<0.5*(r[0].absolute.mean+r[1].absolute.mean)<<','<<0.5*(r[0].absolute.mean-r[1].absolute.mean);
        else geometry<<",,";
        if(r[0].comparable&&r[1].comparable)geometry<<','<<0.5*(r[0].shift+r[1].shift)<<','<<0.5*(r[0].shift-r[1].shift);
        else geometry<<",,";
        geometry<<'\n';
    }
    csv.close();summary.close();geometry.close();info.close();
    if(!csv||!summary||!geometry||!info){std::cerr<<"[ERROR] Failed writing numerical outputs\n";return;}
    setTDRStyle();gStyle->SetOptStat(0);gStyle->SetOptFit(0);gStyle->SetEndErrorSize(3);
    const TString config=Form("PKU AA (FE4587) | V_{OV} = %.2f V | th = %d DAC",vov,threshold);
    const TString suffix=energyBin==1?TString(""):TString::Format(" | bin %02d",energyBin);
    // 16 absolute plots with ONE common vertical range, including all error bars.
    const auto absLim=limits(absoluteRange);
    for(const auto& item:scan){
        int j=item.first;auto series=twoSides();
        for(int s=0;s<2;++s){
            const auto& a=results.at(j)[s].absolute;
            series[s].label=a.n==nBars?TString::Format("%c channels: #LT#mu#GT = %.1f ps, RMS = %.1f ps",s?'R':'L',a.mean,a.rms):TString::Format("%c channels: %d/16 valid fits",s?'R':'L',a.n);
            for(int i=0;i<nBars;++i){const auto& ch=item.second[s][i];if(ch.valid)point(series[s],i,ch.mean,useSigma?ch.sigma:ch.error);}
        }
        draw(series,"DUT bar index","Mean #Delta t [ps]",0,15,absLim.first,absLim.second,config+Form(" | REF bar %d",j)+suffix,stem+Form("_absolute_REF%02d",j));
    }
    // Centered overlays: same 16 DUT bars and common y range, no error bars.
    Range centerRange;std::array<std::vector<Series>,2> centered;
    const int colors[]={kAzure+2,kRed+1,kGreen+2};const int markers[]={20,24,21};
    for(int s=0;s<2;++s){
        for(size_t k=0;k<overlayRefs.size();++k){
            int j=overlayRefs[k];const Result& r=results.at(j)[s];
            if(!r.complete){std::cerr<<"[WARNING] Centered overlay omitted: REF "<<j<<' '<<(s?'R':'L')<<'\n';continue;}
            centered[s].emplace_back();Series& g=centered[s].back();
            g.color=colors[k];g.marker=markers[k];g.line=static_cast<int>(k)+1;g.label=Form("REF bar %d",j);
            for(int i=0;i<nBars;++i){double y=scan.at(j)[s][i].mean-r.absolute.mean;point(g,i,y);centerRange.add(y);}
        }
    }
    const auto centerLim=limits(centerRange,false,0.65);
    for(int s=0;s<2;++s)draw(centered[s],"DUT bar index","Recentered mean #Delta t [ps]",0,15,centerLim.first,centerLim.second,config+Form(" | %c channels",s?'R':'L')+suffix,stem+Form("_centered_%c",s?'R':'L'),true);
    // Summary graphs over all REF selections, with incomplete sides omitted.
    auto avg=twoSides(),rms=twoSides(),residual=twoSides();Range aRange,rRange,dRange;
    for(const auto& item:results)for(int s=0;s<2;++s){
        const auto& r=item.second[s];int j=item.first;
        if(r.complete){point(avg[s],j,r.absolute.mean);aRange.add(r.absolute.mean);point(rms[s],j,r.absolute.rms);rRange.add(r.absolute.rms);}
        if(r.comparable){point(residual[s],j,r.residualRms);dRange.add(r.residualRms);}
    }
    const auto aLim=limits(aRange),rLim=limits(rRange,true),dLim=limits(dRange,true);
    draw(avg,"REF bar index","Average of Gaussian means [ps]",0,15,aLim.first,aLim.second,config+suffix,stem+"_meanVsREF");
    draw(rms,"REF bar index","Channel-to-channel RMS [ps]",0,15,rLim.first,rLim.second,config+suffix,stem+"_rmsVsREF");
    draw(residual,"REF bar index","RMS of recentered residuals [ps]",0,15,dLim.first,dLim.second,config+Form(" | baseline REF %d",baselineRef)+suffix,stem+"_centeredResidualRmsVsREF");
    // Complementary geometry diagnostic: common and differential shifts relative to baselineRef.
    std::vector<Series> cd(2);cd[0].label="Common shift (L+R)/2";cd[0].color=kBlack;
    cd[1].label="Differential shift (L-R)/2";cd[1].color=kMagenta+2;cd[1].marker=21;
    Range cdRange;
    for(const auto& item:results){const auto& r=item.second;if(!r[0].comparable||!r[1].comparable)continue;
        for(int s=0;s<2;++s){double y=0.5*(r[0].shift+(s?-1.:1.)*r[1].shift);point(cd[s],item.first,y);cdRange.add(y);}}
    const auto cdLim=limits(cdRange);
    draw(cd,"REF bar index","Shift relative to baseline [ps]",0,15,cdLim.first,cdLim.second,config+Form(" | baseline REF %d",baselineRef)+suffix,stem+"_commonDifferentialVsREF",true);
    std::cout<<"[INFO] Valid fits "<<nValid<<"/512. Output stem: "<<stem<<'\n';
    if(nValid!=512)std::cerr<<"[WARNING] Incomplete scan; inspect valid counts before using plots in AN. Older outputs are not automatically removed.\n";
}

