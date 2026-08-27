#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"
#include "interface/TDCScanUtils.h"

/*

gInterpreter->AddIncludePath(
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis"
);

.L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
.L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/TDCScanUtils.cc
.L scanAllBars_timeLminusR_linearBias.C

scanAllBars_timeLminusR_linearBias();
*/

namespace TDCLRLinearBiasStudy
{
using namespace TDCScanByT1fine;

// This toy isolates ONLY the global bias introduced by the channel-dependent
// linear post-correction qCorr = scale*qBase + offset.
// The BASE qT1 time scale is taken as the reference/true time scale.
// Therefore Delta t_LR(base) is constant by construction.
// No t1fine and no alternative TDC correction model are used.

struct ChannelState
{
    int Tcoarse=0;
    double qBase=0.;
    double qCorr=0.;
    double timeBasePs=0.;
    double timeCorrPs=0.;
};

struct LRResults
{
    std::vector<double> scanIndex;
    std::vector<double> TcoarseL,TcoarseR;
    std::vector<double> qBaseL,qBaseR;
    std::vector<double> qCorrL,qCorrR;
    std::vector<double> deltaTrue,deltaBase,deltaCorr;
    std::vector<double> residualBase,residualCorr;

    // same-coarse subset
    std::vector<double> qBaseLSame;
    std::vector<double> deltaCorrSame;

    // different-coarse subset (diagnostic only)
    std::vector<double> scanDifferent;
    std::vector<double> deltaBaseDifferent;
    std::vector<double> deltaCorrDifferent;
};

struct BarSummary
{
    int barID=-1;
    double scaleL=1.,scaleR=1.;
    double expectedSlope=0.;
    double fittedSlope=0.;
    double fittedSlopeError=0.;
    int nDifferent=0;
    int nPoints=0;
};

void BasePhaseFromTime(const double timePs,
                       const TDCCalib& calibration,
                       int& Tcoarse,
                       double& qBase)
{
    const double u=timePs/kClockPeriodPs+calibration.t0;

    // Choose Tcoarse such that qBase belongs to [0.5,1.5).
    Tcoarse=static_cast<int>(std::ceil(u+0.5-1.e-12));
    qBase=static_cast<double>(Tcoarse)-u;

    if(qBase<0.5 && qBase>0.5-1.e-10) qBase=0.5;
    if(qBase>=1.5 && qBase<1.5+1.e-10)
        qBase=std::nextafter(1.5,0.5);

    if(qBase<0.5 || qBase>=1.5)
        throw std::runtime_error(Form("qBase=%.12f outside [0.5,1.5).",qBase));
}

ChannelState BuildChannelState(const double trueTimePs,
                               const TDCCalib& calibration,
                               const LinearCorrection& correction)
{
    ChannelState s;

    BasePhaseFromTime(trueTimePs,calibration,s.Tcoarse,s.qBase);

    s.qCorr=ApplyLinearCorrection(s.qBase,correction);

    s.timeBasePs=
        (static_cast<double>(s.Tcoarse)-s.qBase-calibration.t0)
        *kClockPeriodPs;

    s.timeCorrPs=
        (static_cast<double>(s.Tcoarse)-s.qCorr-calibration.t0)
        *kClockPeriodPs;

    return s;
}

LRResults RunLRScan(const TDCCalib& calibrationL,
                    const TDCCalib& calibrationR,
                    const LinearCorrection& correctionL,
                    const LinearCorrection& correctionR,
                    const double timeStepPs,
                    const int nCycles,
                    const double delayRminusLPs,
                    const double qStartBaseL,
                    const int coarseStartL)
{
    if(timeStepPs<=0.) throw std::runtime_error("timeStepPs must be > 0.");
    if(nCycles<=0) throw std::runtime_error("nCycles must be > 0.");
    if(qStartBaseL<0.5 || qStartBaseL>=1.5)
        throw std::runtime_error("qStartBaseL must be in [0.5,1.5).");

    LRResults r;

    const double timeStartL=
        (static_cast<double>(coarseStartL)-qStartBaseL-calibrationL.t0)
        *kClockPeriodPs;

    const double totalTime=nCycles*kClockPeriodPs;
    const int nIntervals=static_cast<int>(std::floor(totalTime/timeStepPs));

    for(int i=0;i<=nIntervals;++i)
    {
        const double timeL=timeStartL+i*timeStepPs;
        const double timeR=timeL+delayRminusLPs;

        const ChannelState L=BuildChannelState(timeL,calibrationL,correctionL);
        const ChannelState R=BuildChannelState(timeR,calibrationR,correctionR);

        const double dTrue=timeL-timeR;
        const double dBase=L.timeBasePs-R.timeBasePs;
        const double dCorr=L.timeCorrPs-R.timeCorrPs;

        r.scanIndex.push_back(i);
        r.TcoarseL.push_back(L.Tcoarse);
        r.TcoarseR.push_back(R.Tcoarse);
        r.qBaseL.push_back(L.qBase);
        r.qBaseR.push_back(R.qBase);
        r.qCorrL.push_back(L.qCorr);
        r.qCorrR.push_back(R.qCorr);
        r.deltaTrue.push_back(dTrue);
        r.deltaBase.push_back(dBase);
        r.deltaCorr.push_back(dCorr);
        r.residualBase.push_back(dBase-dTrue);
        r.residualCorr.push_back(dCorr-dTrue);

        if(L.Tcoarse==R.Tcoarse)
        {
            r.qBaseLSame.push_back(L.qBase);
            r.deltaCorrSame.push_back(dCorr);
        }
        else
        {
            r.scanDifferent.push_back(i);
            r.deltaBaseDifferent.push_back(dBase);
            r.deltaCorrDifferent.push_back(dCorr);
        }
    }

    return r;
}

void DrawStudyLabel(const int barID,const int tacID,
                    const double delay,const double timeStep)
{
    TLatex l;
    l.SetNDC();
    l.SetTextFont(42);
    l.SetTextSize(0.031);
    l.DrawLatex(0.17,0.84,
                Form("DUT Bar %02d - TAC ID %d, #Deltat_{R-L}^{true}=%.0f ps, step=%.0f ps",
                     barID,tacID,delay,timeStep));
}

void CommonYRange(TGraph* g1,TGraph* g2)
{
    double mn=TMath::MinElement(g1->GetN(),g1->GetY());
    double mx=TMath::MaxElement(g1->GetN(),g1->GetY());

    if(g2 && g2->GetN()>0)
    {
        mn=std::min(mn,TMath::MinElement(g2->GetN(),g2->GetY()));
        mx=std::max(mx,TMath::MaxElement(g2->GetN(),g2->GetY()));
    }

    double span=mx-mn;
    if(span<=0.) span=1.;

    g1->GetYaxis()->SetRangeUser(mn-0.10*span,mx+0.30*span);
}

void SaveDeltaVsScan(const LRResults& r,const std::string& out,
                     const int barID,const int tacID,
                     const double delay,const double step)
{
    if(r.scanIndex.empty()) return;

    TCanvas* c=new TCanvas(Form("cDelta_%02d",barID),"",1000,750);
    PrepareCanvas(c);

    TGraph* gBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaBase.data());
    TGraph* gCorr=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaCorr.data());

    gBase->SetTitle(";scan index i;t_{L}-t_{R} [ps]");
    StyleGraph(gBase,kRed+1,20,0.50);
    StyleGraph(gCorr,kBlue+1,24,0.50);
    CommonYRange(gBase,gCorr);

    gBase->Draw("APL");
    gCorr->Draw("PL SAME");

    TGraph* gDiffBase=nullptr;
    TGraph* gDiffCorr=nullptr;
    if(!r.scanDifferent.empty())
    {
        gDiffBase=new TGraph(r.scanDifferent.size(),
                             r.scanDifferent.data(),
                             r.deltaBaseDifferent.data());
        gDiffCorr=new TGraph(r.scanDifferent.size(),
                             r.scanDifferent.data(),
                             r.deltaCorrDifferent.data());

        StyleGraph(gDiffBase,kBlack,29,1.25);
        StyleGraph(gDiffCorr,kBlack,29,1.25);

        gDiffBase->Draw("P SAME");
        gDiffCorr->Draw("P SAME");
    }

    TLegend* leg=new TLegend(0.52,0.69,0.88,0.87);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);
    leg->AddEntry(gBase,"base time scale","lp");
    leg->AddEntry(gCorr,"linear qT1 post-correction","lp");
    if(gDiffBase) leg->AddEntry(gDiffBase,"T_{coarse,L} #neq T_{coarse,R}","p");
    leg->Draw();

    DrawStudyLabel(barID,tacID,delay,step);
    DrawCMSLabel();

    c->SaveAs(out.c_str());

    delete c;
    delete gBase;
    delete gCorr;
    if(gDiffBase) delete gDiffBase;
    if(gDiffCorr) delete gDiffCorr;
}

void SaveResidualVsScan(const LRResults& r,const std::string& out,
                        const int barID,const int tacID,
                        const double delay,const double step)
{
    if(r.scanIndex.empty()) return;

    TCanvas* c=new TCanvas(Form("cResidual_%02d",barID),"",1000,750);
    PrepareCanvas(c);

    TGraph* gBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualBase.data());
    TGraph* gCorr=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualCorr.data());

    gBase->SetTitle(";scan index i;#Delta t_{LR}^{reco}-#Delta t_{LR}^{true} [ps]");
    StyleGraph(gBase,kRed+1,20,0.50);
    StyleGraph(gCorr,kBlue+1,24,0.50);
    CommonYRange(gBase,gCorr);

    gBase->Draw("APL");
    gCorr->Draw("PL SAME");

    TLine* zero=new TLine(r.scanIndex.front(),0.,r.scanIndex.back(),0.);
    zero->SetLineStyle(2);
    zero->SetLineWidth(2);
    zero->SetLineColor(kGray+2);
    zero->Draw("SAME");

    TLegend* leg=new TLegend(0.52,0.73,0.88,0.87);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);
    leg->AddEntry(gBase,"base time scale","lp");
    leg->AddEntry(gCorr,"linear qT1 post-correction","lp");
    leg->Draw();

    DrawStudyLabel(barID,tacID,delay,step);
    DrawCMSLabel();

    c->SaveAs(out.c_str());

    delete c;
    delete gBase;
    delete gCorr;
    delete zero;
}

void SaveCorrectedVsQBaseL(const LRResults& r,const std::string& out,
                           const int barID,const int tacID,
                           const double delay,const double step,
                           const LinearCorrection& corrL,
                           const LinearCorrection& corrR)
{
    if(r.qBaseLSame.size()<3) return;

    TCanvas* c=new TCanvas(Form("cSlope_%02d",barID),"",1000,750);
    PrepareCanvas(c);

    TGraph* g=new TGraph(r.qBaseLSame.size(),
                         r.qBaseLSame.data(),
                         r.deltaCorrSame.data());

    g->SetTitle(";qT1_{L}^{base};t_{L}^{linear}-t_{R}^{linear} [ps]");
    StyleGraph(g,kBlue+1,20,0.60);
    g->Draw("AP");

    const double xmin=TMath::MinElement(g->GetN(),g->GetX());
    const double xmax=TMath::MaxElement(g->GetN(),g->GetX());

    TF1* fit=new TF1(Form("fSlope_%02d",barID),"pol1",xmin,xmax);
    fit->SetLineColor(kBlack);
    fit->SetLineWidth(2);
    g->Fit(fit,"QR");

    const double expected=kClockPeriodPs*(corrR.scale-corrL.scale);

    TF1* fExp=new TF1(Form("fExpected_%02d",barID),
                      Form("[0]+%.15g*x",expected),xmin,xmax);

    const double xmid=0.5*(xmin+xmax);
    fExp->SetParameter(0,fit->Eval(xmid)-expected*xmid);
    fExp->SetLineColor(kRed+1);
    fExp->SetLineStyle(2);
    fExp->SetLineWidth(2);
    fExp->Draw("SAME");

    TLegend* leg=new TLegend(0.18,0.68,0.58,0.87);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.031);
    leg->AddEntry(g,"same-T_{coarse} scan points","p");
    leg->AddEntry(fit,Form("fit slope = %.2f ps/qT1",fit->GetParameter(1)),"l");
    leg->AddEntry(fExp,Form("expected = %.2f ps/qT1",expected),"l");
    leg->Draw();

    DrawStudyLabel(barID,tacID,delay,step);
    DrawCMSLabel();

    c->SaveAs(out.c_str());

    delete c;
    delete g;
    delete fit;
    delete fExp;
}

BarSummary BuildSummary(const int barID,const LRResults& r,
                        const LinearCorrection& corrL,
                        const LinearCorrection& corrR)
{
    BarSummary s;
    s.barID=barID;
    s.scaleL=corrL.scale;
    s.scaleR=corrR.scale;
    s.expectedSlope=kClockPeriodPs*(corrR.scale-corrL.scale);
    s.nPoints=r.scanIndex.size();
    s.nDifferent=r.scanDifferent.size();

    if(r.qBaseLSame.size()>2)
    {
        TGraph g(r.qBaseLSame.size(),r.qBaseLSame.data(),r.deltaCorrSame.data());

        const double xmin=*std::min_element(r.qBaseLSame.begin(),r.qBaseLSame.end());
        const double xmax=*std::max_element(r.qBaseLSame.begin(),r.qBaseLSame.end());

        TF1 f(Form("fTmp_%02d",barID),"pol1",xmin,xmax);
        g.Fit(&f,"QNR");

        s.fittedSlope=f.GetParameter(1);
        s.fittedSlopeError=f.GetParError(1);
    }

    return s;
}

void SaveSlopeSummary(const std::vector<BarSummary>& summaries,
                      const std::string& out,const int tacID)
{
    if(summaries.empty()) return;

    std::vector<double> x,y,ex,ey;
    std::vector<int> bars;

    for(const auto& s:summaries)
    {
        x.push_back(s.expectedSlope);
        y.push_back(s.fittedSlope);
        ex.push_back(0.);
        ey.push_back(s.fittedSlopeError);
        bars.push_back(s.barID);
    }

    TCanvas* c=new TCanvas("cSlopeSummary","",1000,750);
    PrepareCanvas(c);

    TGraphErrors* g=new TGraphErrors(x.size(),x.data(),y.data(),ex.data(),ey.data());
    g->SetTitle(";6250#times(a_{R}-a_{L}) [ps/qT1];fitted #Delta t_{LR}^{linear} slope [ps/qT1]");
    StyleGraph(g,kBlack,20,1.10,1.25);
    g->Draw("AP");
    c->Update();

    double mn=std::min(*std::min_element(x.begin(),x.end()),
                       *std::min_element(y.begin(),y.end()));
    double mx=std::max(*std::max_element(x.begin(),x.end()),
                       *std::max_element(y.begin(),y.end()));
    double span=mx-mn;
    if(span<=0.) span=1.;
    mn-=0.15*span;
    mx+=0.20*span;

    g->GetXaxis()->SetLimits(mn,mx);
    g->GetYaxis()->SetRangeUser(mn,mx);

    TLine* diag=new TLine(mn,mn,mx,mx);
    diag->SetLineStyle(2);
    diag->SetLineWidth(2);
    diag->SetLineColor(kRed+1);
    diag->Draw("SAME");

    for(std::size_t i=0;i<x.size();++i)
    {
        TLatex* label=new TLatex(x[i],y[i],Form("%d",bars[i]));
        label->SetTextFont(42);
        label->SetTextSize(0.025);
        label->SetTextAlign(12);
        label->Draw("SAME");
    }

    TLegend* leg=new TLegend(0.18,0.75,0.50,0.87);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.033);
    leg->AddEntry(g,"DUT bars","pe");
    leg->AddEntry(diag,"fitted = expected","l");
    leg->Draw();

    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.035);
    info.DrawLatex(0.68,0.84,Form("TAC ID %d",tacID));

    DrawCMSLabel();
    c->SaveAs(out.c_str());

    delete c;
    delete g;
    delete diag;
}

void SaveScaleDifferenceVsBar(const std::vector<BarSummary>& summaries,
                              const std::string& out,const int tacID)
{
    if(summaries.empty()) return;

    std::vector<double> bar,diff;
    for(const auto& s:summaries)
    {
        bar.push_back(s.barID);
        diff.push_back(s.scaleR-s.scaleL);
    }

    TCanvas* c=new TCanvas("cScaleDiff","",1000,750);
    PrepareCanvas(c);

    TGraph* g=new TGraph(bar.size(),bar.data(),diff.data());
    g->SetTitle(";DUT bar ID;a_{R}-a_{L}");
    StyleGraph(g,kBlack,20,1.0);
    g->Draw("APL");
    g->GetXaxis()->SetLimits(-0.5,15.5);

    TLine* zero=new TLine(-0.5,0.,15.5,0.);
    zero->SetLineStyle(2);
    zero->SetLineWidth(2);
    zero->SetLineColor(kGray+2);
    zero->Draw("SAME");

    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.035);
    info.DrawLatex(0.68,0.84,Form("TAC ID %d",tacID));

    DrawCMSLabel();
    c->SaveAs(out.c_str());

    delete c;
    delete g;
    delete zero;
}

void MakePlots(const LRResults& r,const std::string& outDir,
               const int barID,const int tacID,const int threshold,
               const double delay,const double step,const int nCycles,
               const LinearCorrection& corrL,const LinearCorrection& corrR)
{
    const std::string suffix=
        Form("_bar%02d_TAC%02d_th%02d_delay%+.0fps_step%.0fps_nCycles%d.pdf",
             barID,tacID,threshold,delay,step,nCycles);

    const std::string dTime=outDir+"/deltaTLR";
    const std::string dRes=outDir+"/residuals";
    const std::string dBias=outDir+"/linear_bias";

    gSystem->mkdir(dTime.c_str(),true);
    gSystem->mkdir(dRes.c_str(),true);
    gSystem->mkdir(dBias.c_str(),true);

    SaveDeltaVsScan(r,dTime+"/deltaTLR_vs_scanIndex"+suffix,
                    barID,tacID,delay,step);

    SaveResidualVsScan(r,dRes+"/residual_vs_scanIndex"+suffix,
                       barID,tacID,delay,step);

    SaveCorrectedVsQBaseL(r,dBias+"/deltaTLR_linear_vs_qT1BaseL_sameCoarse"+suffix,
                          barID,tacID,delay,step,corrL,corrR);
}

} // namespace TDCLRLinearBiasStudy


void scanAllBars_timeLminusR_linearBias()
{
    using namespace TDCScanByT1fine;
    using namespace TDCLRLinearBiasStudy;

    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    // =========================================================================
    // USER PARAMETERS
    // =========================================================================
    const int tacID=1;
    const int threshold=10;
    const int chipID=7;
    const int branch=1;

    // Physical-time scan.
    const double timeStepPs=10.0;
    const int nCycles=5;

    // Proxy for a non-central impact: R arrives later than L.
    const double physicalDelayRminusLPs=80.0;

    // Initial phase of side L in the BASE/reference qT1 coordinate.
    const double qStartBaseL=1.0;
    const int coarseStartL=0;

    const bool makePerBarPlots=true;

    // =========================================================================
    // INPUT / OUTPUT
    // =========================================================================
    const std::string calibrationFile=
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";

    const std::string linearCorrectionFile=
        Form(
            "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
            "TDC_Calib/linear_transformation/linear_transformation_DUT/"
            "DUT_linearCorrection_th%02d.txt",
            threshold
        );

    const std::string outputDir=
        Form(
            "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/"
            "linearBias_timeLminusR/"
            "th%02d_TAC%02d_delay%+.0fps_step%.0fps",
            threshold,tacID,physicalDelayRminusLPs,timeStepPs
        );

    const std::string perBarDir=outputDir+"/per_bar";
    const std::string summaryDir=outputDir+"/summary";

    gSystem->mkdir(outputDir.c_str(),true);
    gSystem->mkdir(perBarDir.c_str(),true);
    gSystem->mkdir(summaryDir.c_str(),true);

    // =========================================================================
    // LOOP OVER ALL DUT BARS
    // =========================================================================
    std::vector<BarSummary> summaries;

    for(int barID=0;barID<16;++barID)
    {
        int channelIDL=-1;
        int channelIDR=-1;

        if(!GetChannelID(barID,"L",channelIDL) ||
           !GetChannelID(barID,"R",channelIDR))
        {
            std::cerr<<"[WARNING] channel mapping failed for bar "<<barID<<std::endl;
            continue;
        }

        TDCCalib calibrationL;
        TDCCalib calibrationR;
        LinearCorrection correctionL;
        LinearCorrection correctionR;

        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDL,tacID,branch,calibrationL))
            continue;

        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDR,tacID,branch,calibrationR))
            continue;

        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacID,correctionL))
            continue;

        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacID,correctionR))
            continue;

        LRResults result;

        try
        {
            result=RunLRScan(
                calibrationL,
                calibrationR,
                correctionL,
                correctionR,
                timeStepPs,
                nCycles,
                physicalDelayRminusLPs,
                qStartBaseL,
                coarseStartL
            );
        }
        catch(const std::exception& e)
        {
            std::cerr<<"[WARNING] bar "<<barID<<": "<<e.what()<<std::endl;
            continue;
        }

        const BarSummary summary=
            BuildSummary(barID,result,correctionL,correctionR);

        summaries.push_back(summary);

        std::cout
            <<"[BAR "<<barID<<"] "
            <<"aL="<<summary.scaleL
            <<" aR="<<summary.scaleR
            <<" aR-aL="<<(summary.scaleR-summary.scaleL)
            <<" | expected slope="<<summary.expectedSlope
            <<" ps/qT1"
            <<" | fitted slope="<<summary.fittedSlope
            <<" +/- "<<summary.fittedSlopeError
            <<" ps/qT1"
            <<" | different coarse="<<summary.nDifferent
            <<"/"<<summary.nPoints
            <<std::endl;

        if(makePerBarPlots)
        {
            const std::string thisBarDir=
                Form("%s/bar%02d_TAC%02d",perBarDir.c_str(),barID,tacID);

            gSystem->mkdir(thisBarDir.c_str(),true);

            MakePlots(
                result,
                thisBarDir,
                barID,
                tacID,
                threshold,
                physicalDelayRminusLPs,
                timeStepPs,
                nCycles,
                correctionL,
                correctionR
            );
        }
    }

    // =========================================================================
    // SUMMARY PLOTS
    // =========================================================================
    SaveSlopeSummary(
        summaries,
        summaryDir+
        Form("/fittedSlope_vs_expectedSlope_th%02d_TAC%02d.pdf",
             threshold,tacID),
        tacID
    );

    SaveScaleDifferenceVsBar(
        summaries,
        summaryDir+
        Form("/scaleDifference_aRminusAL_vs_barID_th%02d_TAC%02d.pdf",
             threshold,tacID),
        tacID
    );

    std::cout<<"\n[OK] Output saved in:\n"<<outputDir<<std::endl;
}
