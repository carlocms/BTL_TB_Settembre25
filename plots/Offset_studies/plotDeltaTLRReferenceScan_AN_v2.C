// DN-26-014: internal DUT time difference, raw tL - tR.
// Run from Lab5015Analysis after source scripts/setup.sh:
// root -l -b; then .L src/SetTDRStyle.cc and .L plots/Offset_studies/plotDeltaTLRReferenceScan_AN.C
// plotDeltaTLRReferenceScan_AN()
// All ROOT inputs opened READ only; no Gaussian fits repeated.
#include "../../interface/SetTDRStyle.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1F.h"
#include "TH1.h"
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

namespace lr_reference_scan_an {
constexpr int nBars=16;
struct Channel {
    bool valid=false;
    double mean=0.,error=0.,sigma=0.,sigmaError=0.,chi2=0.;
    int ndf=0;
    double entries=std::numeric_limits<double>::quiet_NaN();
    double flow=std::numeric_limits<double>::quiet_NaN();
};
using Row=std::array<Channel,nBars>;
using Scan=std::map<int,Row>;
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
std::vector<double> means(const Row& side) {
    std::vector<double> v;
    for (const auto& ch : side) if (ch.valid) v.push_back(ch.mean);
    return v;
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
std::pair<double,double> limits(const Range& r,bool nonnegative=false,double head=0.52) {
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
    const int columns=nSeries>4?4:1;
    const double height=0.044*((nSeries+columns-1)/columns);
    TLegend leg(0.19,top-height,0.91,top);
    leg.SetNColumns(columns);
    leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextFont(42);leg.SetTextSize(nSeries>4?0.028:0.031);
    for (auto& s:series) {
        if (!s.g.GetN()) continue;
        s.g.SetMarkerStyle(s.marker);s.g.SetMarkerSize(nSeries>4?0.8:1.1);
        s.g.SetMarkerColor(s.color);s.g.SetLineColor(s.color);s.g.SetLineWidth(2);s.g.SetLineStyle(s.line);
        // Never draw lines across missing bars / REF selections.
        const bool contiguous=s.g.GetN()==xmax-xmin+1;
        s.g.Draw(contiguous?"LP SAME":"P SAME");
        leg.AddEntry(&s.g,s.label,contiguous?(s.errors?"lep":"lp"):(s.errors?"ep":"p"));
    }
    leg.Draw();header(c,info,false);save(c,stem);
}

// A TF1 saved by FitAndSaveHisto is a numerical result, not a saved fit status.
// Retain chi2/NDF and histogram statistics for quality checks.
Channel read(TFile& file,int bar,int th,double vov,int bin) {
    Channel ch;
    const TString hist=Form("h1_deltaT_tL_tR_bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,vov,th,bin);
    const TString key=TString("f_")+hist+"_gaus";
    TH1* h=nullptr; file.GetObject(hist.Data(),h);
    if(h){
        ch.entries=h->GetEntries();
        const double total=h->Integral(0,h->GetNbinsX()+1);
        if(total>0.) ch.flow=(h->GetBinContent(0)+h->GetBinContent(h->GetNbinsX()+1))/total;
    }
    TF1* f=nullptr; file.GetObject(key.Data(),f);
    if(!f||f->GetNpar()!=3){std::cerr<<"[MISSING] "<<key<<'\n';return ch;}
    ch.mean=f->GetParameter(1);ch.error=f->GetParError(1);
    ch.sigma=f->GetParameter(2);ch.sigmaError=f->GetParError(2);
    ch.chi2=f->GetChisquare();ch.ndf=f->GetNDF();
    ch.valid=std::isfinite(ch.mean)&&std::isfinite(ch.error)&&ch.error>0.
        &&std::isfinite(ch.sigma)&&ch.sigma>0.&&std::isfinite(ch.sigmaError)&&ch.sigmaError>=0.
        &&std::isfinite(ch.chi2)&&ch.chi2>=0.&&ch.ndf>0
        &&std::isfinite(f->GetParameter(0))&&f->GetParameter(0)>0.;
    if(!ch.valid)std::cerr<<"[INVALID] "<<key<<'\n';
    if(std::isfinite(ch.flow)&&ch.flow>0.01)std::cerr<<"[CHECK FLOW] "<<hist<<" fraction="<<ch.flow<<'\n';
    return ch;
}
// Weighted least squares for y = a + b*(REF-baseline).
// Errors on the fitted Gaussian means are used as independent known uncertainties.
// No chi2 rescaling; chi2/NDF is exported to diagnose model/uncertainty adequacy.
struct LinearResult {
    int n=0,ndf=0; bool valid=false;
    double a=0.,b=0.,ea=0.,eb=0.,cov=0.,chi2=0.;
};
LinearResult linear(const Scan& scan,int bar,int first,int last,int baseline){
    LinearResult r;
    double sw=0.,sx=0.,sy=0.;
    for(int j=first;j<=last;++j){
        const Channel& ch=scan.at(j)[bar];if(!ch.valid)continue;
        const double w=1./(ch.error*ch.error),x=j-baseline;
        sw+=w;sx+=w*x;sy+=w*ch.mean;++r.n;
    }
    // Require identical REF selections for all bars in the slope comparison.
    if(r.n!=last-first+1||r.n<3||!std::isfinite(sw)||sw<=0.)return r;
    const double xb=sx/sw,yb=sy/sw;
    double sxx=0.,sxy=0.;
    for(int j=first;j<=last;++j){const auto& ch=scan.at(j)[bar];
        const double w=1./(ch.error*ch.error),dx=j-baseline-xb;
        sxx+=w*dx*dx;sxy+=w*dx*(ch.mean-yb);}
    if(!std::isfinite(sxx)||sxx<=0.)return r;
    r.b=sxy/sxx;r.a=yb-r.b*xb;r.eb=std::sqrt(1./sxx);
    r.ea=std::sqrt(1./sw+xb*xb/sxx);r.cov=-xb/sxx;r.ndf=r.n-2;
    for(int j=first;j<=last;++j){const auto& ch=scan.at(j)[bar];
        const double z=(ch.mean-r.a-r.b*(j-baseline))/ch.error;r.chi2+=z*z;}
    r.valid=std::isfinite(r.a)&&std::isfinite(r.b)&&std::isfinite(r.ea)&&std::isfinite(r.eb)&&std::isfinite(r.cov)&&std::isfinite(r.chi2);
    return r;
}
std::vector<Series> barSeries(){
    // Distinct colours plus markers and line styles for 16 DUT bars.
    const int colors[]={kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+2,kOrange+7,kCyan+2,kViolet+1,
                        kGray+2,kRed+3,kAzure+7,kTeal+3,kPink+7,kOrange+2,kSpring+5,kBlue+3};
    const int markers[]={20,21,22,23,24,25,26,27,28,30,33,34,32,29,46,47};
    std::vector<Series> s(nBars);
    for(int i=0;i<nBars;++i){s[i].color=colors[i];s[i].marker=markers[i];s[i].line=i<8?1:2;s[i].label=Form("DUT bar %02d",i);}
    return s;
}
} // namespace lr_reference_scan_an

void plotDeltaTLRReferenceScan_AN(
    const char* baseDir="plots/PKU_AA_83/refCharacterization/Offset_studies",
    int threshold=12,int baselineRef=7,
    const char* outDir="plots/Offset_studies/AN_time_calib/lr_reference_scan",
    int fitFirst=3,int fitLast=11,
    bool scanMeanErrors=true,double vov=3.0,int energyBin=1){
    using namespace lr_reference_scan_an;
    if(!baseDir||!*baseDir||!outDir||!*outDir||baselineRef<0||baselineRef>=nBars||threshold<0||energyBin<1||
       fitFirst<0||fitLast>=nBars||fitLast-fitFirst<2||!std::isfinite(vov)||std::abs(vov-3.)>1.e-9){
        std::cerr<<"[ERROR] Invalid arguments; input filenames are specific to Vov 3.00.\n";return;
    }
    Scan scan;std::array<bool,nBars> opened{};int nValid=0;
    for(int j=0;j<nBars;++j){
        Row& row=scan[j];const TString name=pathForRef(baseDir,j);
        std::cout<<"[INPUT] REF "<<j<<": "<<name<<'\n';
        std::unique_ptr<TFile> f(TFile::Open(name.Data(),"READ"));
        opened[j]=f&&!f->IsZombie();
        if(!opened[j]){std::cerr<<"[WARNING] Cannot open REF "<<j<<'\n';continue;}
        for(int i=0;i<nBars;++i){row[i]=read(*f,i,threshold,vov,energyBin);if(row[i].valid)++nValid;}
    }
    if(!nValid){std::cerr<<"[ERROR] No valid Gaussian fits.\n";return;}
    if(gSystem->mkdir(outDir,kTRUE)!=0&&gSystem->AccessPathName(outDir)){
        std::cerr<<"[ERROR] Cannot create output directory\n";return;}
    const TString stem=Form("%s/lr_reference_scan_th%02d_Vov%.2f_energyBin%02d_baseREF%02d",outDir,threshold,vov,energyBin,baselineRef);
    const TString fitTag=Form("_fitREF%02d_%02d",fitFirst,fitLast);
    const TString cfg=Form("PKU AA (FE4587) | V_{OV} = %.2f V | th = %d DAC",vov,threshold);
    const Row& base=scan.at(baselineRef);
    std::array<Stats,nBars> stat;
    std::array<LinearResult,nBars> fits;
    std::vector<double> slopes;
    std::ofstream channels((stem+"_channels.csv").Data()),summary((stem+"_summary.csv").Data()),
                  lin((stem+fitTag+"_slopes.csv").Data()),info((stem+fitTag+"_info.txt").Data());
    if(!channels||!summary||!lin||!info){std::cerr<<"[ERROR] Cannot write numerical outputs\n";return;}
    channels<<std::setprecision(12)<<"REF_bar,DUT_bar,valid,mean_ps,mean_error_ps,sigma_ps,sigma_error_ps,chi2,ndf,entries,flow_fraction,shift_vs_baseline_ps\n";
    summary<<std::setprecision(12)<<"REF_bar,file_open,N_valid,complete,mean_ps,RMS_ps,min_ps,max_ps,peak_to_peak_ps\n";
    lin<<std::setprecision(12)<<"DUT_bar,fit_REF_first,fit_REF_last,N_valid,valid,intercept_at_baseline_ps,intercept_error_ps,slope_ps_per_REF_bar,slope_error_ps_per_REF_bar,cov_intercept_slope,chi2,ndf\n";
    info<<std::setprecision(12)<<"PKU AA (FE4587), config 83; uncorrected DUT tL-tR fits\nThreshold: "<<threshold<<" DAC\nVov: "<<vov<<" V\nEnergy bin: "<<energyBin<<"\nBaseline REF: "<<baselineRef<<"\nValid fits: "<<nValid<<"/256\n"
        <<"REF 07 input is the original file outside REF_07; verify provenance.\n"
        <<"Nominal DUT graph: vertical bars = Gaussian sigma. REF scan: "<<(scanMeanErrors?"mean fit errors":"Gaussian sigma")<<".\n"
        <<"Slope fits use inverse variance weights from Gaussian mean errors, assume independence, no chi2 rescaling. Identical complete fit ranges required; numerical validity does not certify fit quality.\n"
        <<"Centered graph subtracts each DUT bar's baseline mean; no error bars (shared baseline correlations).\n"
        <<"RMS across DUT bars uses denominator 16, complete REF rows only. Blank fields mean unavailable.\n";
    for(int j=0;j<nBars;++j){
        const Row& row=scan.at(j);stat[j]=summarize(means(row));const Stats& st=stat[j];
        info<<"REF "<<j<<": "<<pathForRef(baseDir,j)<<", valid="<<st.n<<"/16\n";
        summary<<j<<','<<opened[j]<<','<<st.n<<','<<(st.n==nBars);
        if(st.n==nBars)summary<<','<<st.mean<<','<<st.rms<<','<<st.min<<','<<st.max<<','<<st.max-st.min;
        else summary<<",,,,,";
        summary<<'\n';
        std::cout<<"REF "<<j<<" N="<<st.n<<"/16";
        if(st.n==nBars)std::cout<<" mean="<<st.mean<<" RMS="<<st.rms<<" peak-to-peak="<<st.max-st.min;
        std::cout<<'\n';
        for(int i=0;i<nBars;++i){const auto& ch=row[i];channels<<j<<','<<i<<','<<ch.valid;
            if(ch.valid)channels<<','<<ch.mean<<','<<ch.error<<','<<ch.sigma<<','<<ch.sigmaError<<','<<ch.chi2<<','<<ch.ndf;
            else channels<<",,,,,,";
            channels<<',';if(std::isfinite(ch.entries))channels<<ch.entries;
            channels<<',';if(std::isfinite(ch.flow))channels<<ch.flow;
            channels<<',';if(ch.valid&&base[i].valid)channels<<ch.mean-base[i].mean;
            channels<<'\n';}
    }
    for(int i=0;i<nBars;++i){
        auto& r=fits[i];r=linear(scan,i,fitFirst,fitLast,baselineRef);
        lin<<i<<','<<fitFirst<<','<<fitLast<<','<<r.n<<','<<r.valid;
        if(r.valid){lin<<','<<r.a<<','<<r.ea<<','<<r.b<<','<<r.eb<<','<<r.cov<<','<<r.chi2<<','<<r.ndf;slopes.push_back(r.b);
            std::cout<<"DUT "<<i<<" slope="<<r.b<<" +/- "<<r.eb<<" ps/REF bar; chi2/ndf="<<r.chi2<<'/'<<r.ndf<<'\n';}
        else lin<<",,,,,,,";
        lin<<'\n';
    }
    const Stats slopeStats=summarize(slopes);
    if(stat[baselineRef].n==nBars){const auto& st=stat[baselineRef];info<<"Baseline mean [ps]: "<<st.mean<<"\nBaseline RMS [ps]: "<<st.rms<<"\nBaseline peak-to-peak [ps]: "<<st.max-st.min<<'\n';}
    info<<"Valid slopes: "<<slopeStats.n<<"/16\n";
    if(slopeStats.n==nBars)info<<"Mean slope [ps/REF bar]: "<<slopeStats.mean<<"\nSlope RMS [ps/REF bar]: "<<slopeStats.rms<<"\nSlope min/max: "<<slopeStats.min<<' '<<slopeStats.max<<'\n';
    if(stat[4].n==nBars&&stat[11].n==nBars)info<<"Direct LR mean shift REF 11 - REF 4 [ps]: "<<stat[11].mean-stat[4].mean<<"\n";
    channels.close();summary.close();lin.close();info.close();
    if(!channels||!summary||!lin||!info){std::cerr<<"[ERROR] Numerical output write failed\n";return;}
    setTDRStyle();gStyle->SetOptStat(0);gStyle->SetOptFit(0);gStyle->SetEndErrorSize(3);
    // Main AN figure: single REF selection, Gaussian sigma bars.
    std::vector<Series> nominal(1);Range nomRange;
    const auto& st=stat[baselineRef];
    nominal[0].label=st.n==nBars?TString::Format("L-R: #LT#mu#GT = %.1f ps, RMS = %.1f ps",st.mean,st.rms):TString::Format("L-R: %d/16 valid fits",st.n);
    for(int i=0;i<nBars;++i)if(base[i].valid){point(nominal[0],i,base[i].mean,base[i].sigma);nomRange.add(base[i].mean,base[i].sigma);}
    auto lim=limits(nomRange);draw(nominal,"DUT bar index","Mean (t_{L}-t_{R}) [ps]",0,15,lim.first,lim.second,cfg+Form(" | REF bar %d",baselineRef),stem+"_meanVsDUTBar",true);
    // Main AN figure: 16 curves, full scan, with statistical mean errors by default.
    auto absolute=barSeries(),centered=barSeries();Range ar,cr;
    for(int i=0;i<nBars;++i)for(int j=0;j<nBars;++j){const auto& ch=scan.at(j)[i];if(!ch.valid)continue;
        const double e=scanMeanErrors?ch.error:ch.sigma;
        point(absolute[i],j,ch.mean,e);ar.add(ch.mean,e);
        if(base[i].valid){const double y=ch.mean-base[i].mean;point(centered[i],j,y);cr.add(y);}}
    lim=limits(ar,false,0.85);draw(absolute,"REF bar index","Mean (t_{L}-t_{R}) [ps]",0,15,lim.first,lim.second,cfg,stem+(scanMeanErrors?"_meanVsREF":"_meanVsREF_sigmaBars"),true);
    lim=limits(cr,false,0.85);draw(centered,"REF bar index","Shift of mean (t_{L}-t_{R}) [ps]",0,15,lim.first,lim.second,cfg+Form(" | baseline REF %d",baselineRef),stem+"_centeredVsREF",true);
    // Additional AN figure: only the REF interval used for the slope fits.
    // Preserve the full scan above for diagnostics; no fit or selection is changed.
    auto central=barSeries(); Range centralRange;
    for(int i=0;i<nBars;++i)for(int j=fitFirst;j<=fitLast;++j){
        const auto& ch=scan.at(j)[i];if(!ch.valid)continue;
        const double e=scanMeanErrors?ch.error:ch.sigma;
        point(central[i],j,ch.mean,e);centralRange.add(ch.mean,e);
    }
    lim=limits(centralRange,false,0.85);
    draw(central,"REF bar index","Mean (t_{L}-t_{R}) [ps]",
         fitFirst,fitLast,lim.first,lim.second,cfg,
         stem+fitTag+(scanMeanErrors?"_meanVsREF":"_meanVsREF_sigmaBars"),true);
    // Diagnostics: slope and global RMS. No refit of any Gaussian distribution.
    std::vector<Series> slope(1),rms(1);Range sr,rr;
    slope[0].label=slopeStats.n==nBars?TString::Format("#LTb#GT = %.2f, RMS = %.2f ps/REF bar",slopeStats.mean,slopeStats.rms):TString::Format("%d/16 valid slopes",slopeStats.n);
    for(int i=0;i<nBars;++i)if(fits[i].valid){point(slope[0],i,fits[i].b,fits[i].eb);sr.add(fits[i].b,fits[i].eb);}
    lim=limits(sr);draw(slope,"DUT bar index","Fitted slope [ps/REF bar]",0,15,lim.first,lim.second,cfg+Form(" | fit REF %d-%d",fitFirst,fitLast),stem+fitTag+"_slopeVsDUTBar");
    rms[0].label="L-R channel-to-channel spread";
    for(int j=0;j<nBars;++j)if(stat[j].n==nBars){point(rms[0],j,stat[j].rms);rr.add(stat[j].rms);}
    lim=limits(rr,true);draw(rms,"REF bar index","RMS of Gaussian means [ps]",0,15,lim.first,lim.second,cfg,stem+"_rmsVsREF");
    std::cout<<"[INFO] Valid fits "<<nValid<<"/256; slopes "<<slopeStats.n<<"/16. Output: "<<stem<<'\n';
    if(nValid!=256||slopeStats.n!=16)std::cerr<<"[WARNING] Incomplete results; inspect CSVs. Older plots are not automatically deleted.\n";
}

