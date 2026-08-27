#include <TFile.h>
#include <TProfile.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TF1.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TGraphErrors.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"
#include "interface/TDCScanUtils.h"

namespace TDCDataDrivenProfileSameCoarse
{
using namespace TDCScanByT1fine;

struct ProfileFitInfo
{
    double p0=0., p1=1.;
    double p0Err=0., p1Err=0.;
    double chi2=0.;
    int ndf=0;
    double t1fineLGenMin=0.;
    double t1fineLGenMax=0.;
    bool valid=false;
};

struct DataDrivenToyResults
{
    std::vector<double> eventIndex;
    std::vector<double> t1fineL,t1fineR;
    std::vector<double> qBaseL,qBaseR;
    std::vector<double> qCorrL,qCorrR;
    std::vector<double> deltaTBasePs,deltaTCorrPs;
    std::vector<double> biasPs;
};

struct BarSummary
{
    int barID=-1;

    double profileP1=0.;
    double chi2Ndf=0.;

    double meanBiasPs=0.;
    double rmsBiasPs=0.;

    // --- Mean values of the base qT1 distributions
    double meanQBaseL=0.;
    double meanQBaseR=0.;

    // --- Separation between corrected and base DeltaT distributions
    double toyMeanSeparationPs=0.;
    double predictedMeanSeparationPs=0.;

    // NEW: phase-dependent bias
    double toyBiasSlopePsPerADC=0.;
    double toyBiasSlopeErrorPsPerADC=0.;
    double predictedBiasSlopePsPerADC=0.;

};


struct BiasSlopeInfo
{
    double toySlope=0.;
    double toySlopeError=0.;

    double predictedSlope=0.;
};


std::string GetProfileName(const int barID,const double Vov,const int threshold,const int energyBin)
{
    return Form("p1_phaseL_vs_phaseR_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                barID,Vov,threshold,energyBin);
}

void MeanAndRMS(const std::vector<double>& v,double& mean,double& rms)
{
    mean=0.; rms=0.;
    if(v.empty()) return;
    mean=std::accumulate(v.begin(),v.end(),0.0)/v.size();
    double s2=0.;
    for(const double x:v) s2+=x*x;
    rms=std::sqrt(std::max(0.0,s2/v.size()-mean*mean));
}

ProfileFitInfo FitProfile(TProfile* p,const T1fineRange& rangeL,const double edgeExclusionFraction)
{
    if(!p) throw std::runtime_error("Null TProfile");
    if(edgeExclusionFraction<0. || edgeExclusionFraction>=0.5)
        throw std::runtime_error("edgeExclusionFraction must be in [0,0.5)");

    const double span=rangeL.t1fineMax-rangeL.t1fineMin;
    if(span<=0.) throw std::runtime_error("Invalid t1fine L range");

    ProfileFitInfo info;
    info.t1fineLGenMin=rangeL.t1fineMin+edgeExclusionFraction*span;
    info.t1fineLGenMax=rangeL.t1fineMax-edgeExclusionFraction*span;

    TF1 fit("fProfileLinear_tmp","pol1",info.t1fineLGenMin,info.t1fineLGenMax);
    const int status=p->Fit(&fit,"QNR");
    if(status!=0) std::cerr<<"[WARNING] profile fit status = "<<status<<std::endl;

    info.p0=fit.GetParameter(0);
    info.p1=fit.GetParameter(1);
    info.p0Err=fit.GetParError(0);
    info.p1Err=fit.GetParError(1);
    info.chi2=fit.GetChisquare();
    info.ndf=fit.GetNDF();
    info.valid=true;
    return info;
}

void SaveProfileWithFit(TProfile* p,const ProfileFitInfo& info,const std::string& out,
                        const int barID,const int tacID)
{
    if(!p || !info.valid) return;
    TCanvas* c=new TCanvas(Form("cProfileFit_bar%02d",barID),"",1000,750);
    PrepareCanvas(c);
    p->SetMarkerStyle(20); p->SetMarkerSize(0.7); p->SetLineWidth(2);
    p->GetXaxis()->SetTitle("t1fine_{L} [ADC]");
    p->GetYaxis()->SetTitle("#LTt1fine_{R}#GT [ADC]");
    p->Draw("E1");

    TF1* f=new TF1(Form("fProfileLinear_bar%02d",barID),"pol1",info.t1fineLGenMin,info.t1fineLGenMax);
    f->SetParameters(info.p0,info.p1);
    f->SetLineColor(kRed+1); f->SetLineWidth(2); f->Draw("SAME");

    const double y1=p->GetMinimum();
    const double y2=p->GetMaximum();
    TLine* l1=new TLine(info.t1fineLGenMin,y1,info.t1fineLGenMin,y2);
    TLine* l2=new TLine(info.t1fineLGenMax,y1,info.t1fineLGenMax,y2);
    for(TLine* l:{l1,l2}) { l->SetLineStyle(2); l->SetLineColor(kGray+2); l->SetLineWidth(2); l->Draw("SAME"); }

    TLegend* leg=new TLegend(0.18,0.68,0.60,0.87);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.031);
    leg->AddEntry(p,"same-T_{coarse} TB profile","lep");
    leg->AddEntry(f,Form("pol1: p_{0}=%.2f, p_{1}=%.5f",info.p0,info.p1),"l");
    leg->AddEntry(l1,Form("generation range: %.1f < t1fine_{L} < %.1f",
                         info.t1fineLGenMin,info.t1fineLGenMax),"l");
    leg->Draw();

    if(info.ndf>0)
    {
        TLatex latex; latex.SetNDC(); latex.SetTextFont(42); latex.SetTextSize(0.031);
        latex.DrawLatex(0.18,0.63,Form("#chi^{2}/ndf = %.2f",info.chi2/info.ndf));
    }
    DrawChannelLabel(barID,"L/R",tacID);
    DrawCMSLabel();
    c->SaveAs(out.c_str());
    delete c; delete f; delete l1; delete l2;
}

DataDrivenToyResults GenerateToy(const ProfileFitInfo& fitInfo,
                                 const TDCCalib& calibL,const TDCCalib& calibR,
                                 const LinearCorrection& corrL,const LinearCorrection& corrR,
                                 const T1fineRange& rangeR,const int nEvents)
{
    if(!fitInfo.valid) throw std::runtime_error("Invalid profile fit");
    if(nEvents<=0) throw std::runtime_error("nEvents must be >0");

    DataDrivenToyResults r;
    int generated=0, attempts=0;
    const int maxAttempts=50*nEvents;

    while(generated<nEvents && attempts<maxAttempts)
    {
        ++attempts;

        const double t1Lcont=gRandom->Uniform(fitInfo.t1fineLGenMin,fitInfo.t1fineLGenMax);
        const double t1L=std::lround(t1Lcont);
        //const double t1L = t1Lcont;
	if(t1L<fitInfo.t1fineLGenMin || t1L>fitInfo.t1fineLGenMax) continue;

        const double t1Rexp=fitInfo.p0+fitInfo.p1*t1L;
        const double t1R=std::lround(t1Rexp);
	//const double t1R=t1Rexp;

        // No clamping and no extrapolation outside the experimentally measured R range.
        if(t1R<rangeR.t1fineMin || t1R>rangeR.t1fineMax) continue;

        double qL=0.,qR=0.;
        try
        {
            qL=QBaseFromT1fine(t1L,calibL);
            qR=QBaseFromT1fine(t1R,calibR);
        }
        catch(const std::exception&) { continue; }

        const double qLc=ApplyLinearCorrection(qL,corrL);
        const double qRc=ApplyLinearCorrection(qR,corrR);

        // Same Tcoarse: common coarse cancels exactly.
        const double dtBase=(-qL+qR-calibL.t0+calibR.t0)*kClockPeriodPs;
        const double dtCorr=(-qLc+qRc-calibL.t0+calibR.t0)*kClockPeriodPs;

        r.eventIndex.push_back(generated);
        r.t1fineL.push_back(t1L); r.t1fineR.push_back(t1R);
        r.qBaseL.push_back(qL); r.qBaseR.push_back(qR);
        r.qCorrL.push_back(qLc); r.qCorrR.push_back(qRc);
        r.deltaTBasePs.push_back(dtBase); r.deltaTCorrPs.push_back(dtCorr);
        r.biasPs.push_back(dtCorr-dtBase);
        ++generated;
    }

    if(generated<nEvents)
        std::cerr<<"[WARNING] Generated only "<<generated<<"/"<<nEvents<<" pseudo-events"<<std::endl;

    return r;
}

void SaveGeneratedCorrelation(const DataDrivenToyResults& r,const ProfileFitInfo& info,
                              const std::string& out,const int barID,const int tacID)
{
    if(r.t1fineL.empty()) return;
    TCanvas* c=new TCanvas(Form("cGeneratedCorr_bar%02d",barID),"",1000,750);
    PrepareCanvas(c);
    TGraph* g=new TGraph(r.t1fineL.size(),r.t1fineL.data(),r.t1fineR.data());
    g->SetTitle(";t1fine_{L} [ADC];t1fine_{R} [ADC]");
    StyleGraph(g,kBlack,20,0.35);
    g->Draw("AP");
    TF1* f=new TF1(Form("fGen_bar%02d",barID),"pol1",info.t1fineLGenMin,info.t1fineLGenMax);
    f->SetParameters(info.p0,info.p1); f->SetLineColor(kRed+1); f->SetLineWidth(2); f->Draw("SAME");
    TLegend* leg=new TLegend(0.20,0.75,0.55,0.87);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.032);
    leg->AddEntry(g,"generated pseudo-events","p"); leg->AddEntry(f,"TProfile linear fit","l"); leg->Draw();
    DrawChannelLabel(barID,"L/R",tacID); DrawCMSLabel(); c->SaveAs(out.c_str());
    delete c; delete g; delete f;
}

void SaveDeltaHistograms(const DataDrivenToyResults& r,const std::string& out,
                         const int barID,const int tacID)
{
    if(r.deltaTBasePs.empty()) return;
    double mn=std::min(*std::min_element(r.deltaTBasePs.begin(),r.deltaTBasePs.end()),
                       *std::min_element(r.deltaTCorrPs.begin(),r.deltaTCorrPs.end()));
    double mx=std::max(*std::max_element(r.deltaTBasePs.begin(),r.deltaTBasePs.end()),
                       *std::max_element(r.deltaTCorrPs.begin(),r.deltaTCorrPs.end()));
    double pad=0.1*(mx-mn); if(pad<=0.) pad=1.; mn-=pad; mx+=pad;
    TH1D* hB=new TH1D(Form("hBase_%02d",barID),";t_{L}-t_{R} [ps];pseudo-events",180,mn,mx);
    TH1D* hC=new TH1D(Form("hCorr_%02d",barID),";t_{L}-t_{R} [ps];pseudo-events",180,mn,mx);
    hB->SetDirectory(nullptr); hC->SetDirectory(nullptr);
    for(double v:r.deltaTBasePs) hB->Fill(v); for(double v:r.deltaTCorrPs) hC->Fill(v);
    hB->SetLineColor(kRed+1); hB->SetLineWidth(2); hC->SetLineColor(kBlue+1); hC->SetLineWidth(2);
    TCanvas* c=new TCanvas(Form("cDeltaHist_%02d",barID),"",1000,750); PrepareCanvas(c);
    hB->SetMaximum(1.35*std::max(hB->GetMaximum(),hC->GetMaximum())); hB->Draw("HIST"); hC->Draw("HIST SAME");
    TLegend* leg=new TLegend(0.18,0.69,0.60,0.87);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.032);
    leg->AddEntry(hB,Form("base: mean=%.1f ps, RMS=%.1f ps",hB->GetMean(),hB->GetRMS()),"l");
    leg->AddEntry(hC,Form("linear corrected: mean=%.1f ps, RMS=%.1f ps",hC->GetMean(),hC->GetRMS()),"l");
    leg->Draw(); DrawChannelLabel(barID,"L/R",tacID); DrawCMSLabel(); c->SaveAs(out.c_str());
    delete c; delete hB; delete hC;
}

void SaveBiasHistogram(const DataDrivenToyResults& r,const std::string& out,
                       const int barID,const int tacID)
{
    if(r.biasPs.empty()) return;
    double mn=*std::min_element(r.biasPs.begin(),r.biasPs.end());
    double mx=*std::max_element(r.biasPs.begin(),r.biasPs.end());
    double pad=0.1*(mx-mn); if(pad<=0.) pad=1.;
    TH1D* h=new TH1D(Form("hBias_%02d",barID),";#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps];pseudo-events",160,mn-pad,mx+pad);
    h->SetDirectory(nullptr); for(double v:r.biasPs) h->Fill(v); h->SetLineWidth(2);
    TCanvas* c=new TCanvas(Form("cBias_%02d",barID),"",1000,750); PrepareCanvas(c); h->SetMaximum(1.3*h->GetMaximum()); h->Draw("HIST");
    TLatex l; l.SetNDC(); l.SetTextFont(42); l.SetTextSize(0.034);
    l.DrawLatex(0.20,0.80,Form("mean bias = %.2f ps",h->GetMean()));
    l.DrawLatex(0.20,0.75,Form("RMS = %.2f ps",h->GetRMS()));
    DrawChannelLabel(barID,"L/R",tacID); DrawCMSLabel(); c->SaveAs(out.c_str());
    delete c; delete h;
}

void SaveDeltaVsT1fineL(const DataDrivenToyResults& r,const std::string& out,
                        const int barID,const int tacID)
{
    if(r.t1fineL.empty()) return;
    TCanvas* c=new TCanvas(Form("cDeltaVsT1_%02d",barID),"",1000,750); PrepareCanvas(c);
    TGraph* gB=new TGraph(r.t1fineL.size(),r.t1fineL.data(),r.deltaTBasePs.data());
    TGraph* gC=new TGraph(r.t1fineL.size(),r.t1fineL.data(),r.deltaTCorrPs.data());
    gB->SetTitle(";t1fine_{L} [ADC];t_{L}-t_{R} [ps]");
    StyleGraph(gB,kRed+1,20,0.35); StyleGraph(gC,kBlue+1,24,0.35);
    gB->GetYaxis()->SetRangeUser(-500., 500.);
    gB->Draw("AP"); gC->Draw("P SAME");
    TLegend* leg=new TLegend(0.55,0.73,0.88,0.87);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.032);
    leg->AddEntry(gB,"base TDC calibration","p"); leg->AddEntry(gC,"linear qT1 post-correction","p"); leg->Draw();
    DrawChannelLabel(barID,"L/R",tacID); DrawCMSLabel(); c->SaveAs(out.c_str());
    delete c; delete gB; delete gC;
}

/*

void SaveBiasVsT1fineL(const DataDrivenToyResults& r,
                       const std::string& out,
                       const int barID,
                       const int tacID)
{
    if(r.t1fineL.empty() || r.biasPs.empty())
        return;

    TCanvas* c =
        new TCanvas(
            Form("cBiasVsT1fineL_%02d",barID),
            "",
            1000,
            750
        );

    PrepareCanvas(c);


    // -------------------------------------------------------------------------
    // DeltaT_corr - DeltaT_base vs t1fine L
    // -------------------------------------------------------------------------

    TGraph* g =
        new TGraph(
            r.t1fineL.size(),
            r.t1fineL.data(),
            r.biasPs.data()
        );


    g->SetTitle(
        ";t1fine_{L} [ADC];"
        "#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps]"
    );


    StyleGraph(
        g,
        kBlack,
        20,
        0.40
    );


    // -------------------------------------------------------------------------
    // Automatic Y range with some free space on top
    // -------------------------------------------------------------------------

    const double yMin =
        TMath::MinElement(
            g->GetN(),
            g->GetY()
        );

    const double yMax =
        TMath::MaxElement(
            g->GetN(),
            g->GetY()
        );


    double deltaY =
        yMax-yMin;

    if(deltaY<=0.)
        deltaY=1.;


    g->GetYaxis()->SetRangeUser(
        yMin-0.15*deltaY,
        yMax+0.30*deltaY
    );


    g->Draw("AP");


    // -------------------------------------------------------------------------
    // Horizontal line corresponding to the mean bias
    // -------------------------------------------------------------------------

    double meanBias=0.;
    double rmsBias=0.;

    MeanAndRMS(
        r.biasPs,
        meanBias,
        rmsBias
    );


    const double xMin =
        TMath::MinElement(
            g->GetN(),
            g->GetX()
        );

    const double xMax =
        TMath::MaxElement(
            g->GetN(),
            g->GetX()
        );


    TLine* meanLine =
        new TLine(
            xMin,
            meanBias,
            xMax,
            meanBias
        );

    meanLine->SetLineColor(kRed+1);
    meanLine->SetLineStyle(2);
    meanLine->SetLineWidth(2);
    meanLine->Draw("SAME");


    // -------------------------------------------------------------------------
    // Legend
    // -------------------------------------------------------------------------

    TLegend* leg =
        new TLegend(
            0.18,
            0.73,
            0.55,
            0.87
        );

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);


    leg->AddEntry(
        g,
        "#Delta t_{LR}^{linear}-#Delta t_{LR}^{base}",
        "p"
    );

    leg->AddEntry(
        meanLine,
        Form("mean bias = %.2f ps",meanBias),
        "l"
    );


    leg->Draw();


    DrawChannelLabel(
        barID,
        "L/R",
        tacID
    );

    DrawCMSLabel();


    c->SaveAs(
        out.c_str()
    );


    delete c;
    delete g;
    delete meanLine;
}

*/

double ComputePredictedBiasSlope(
    const ProfileFitInfo& fitInfo,
    const TDCCalib& calibL,
    const TDCCalib& calibR,
    const LinearCorrection& corrL,
    const LinearCorrection& corrR)
{
    // -------------------------------------------------------------------------
    // Analytic expected bias:
    //
    // B(x) =
    //
    // Tclk * [
    //   -(aL-1) qL(x)
    //   +(aR-1) qR(p0+p1*x)
    //   -bL+bR
    // ]
    //
    // Because q(t1fine) is not exactly linear, B(x) is not exactly linear.
    // Therefore we evaluate the analytic expectation over the full generation
    // interval and fit it with the same pol1 used for the toy points.
    // -------------------------------------------------------------------------

    const int nPoints=1000;

    std::vector<double> x;
    std::vector<double> y;

    x.reserve(nPoints);
    y.reserve(nPoints);


    for(int i=0;i<nPoints;++i)
    {
        const double fraction =
            static_cast<double>(i)
            / static_cast<double>(nPoints-1);

        const double t1fineL =
            fitInfo.t1fineLGenMin
            + fraction *
              (fitInfo.t1fineLGenMax-fitInfo.t1fineLGenMin);


        const double t1fineR =
            fitInfo.p0
            + fitInfo.p1*t1fineL;


        double qL=0.;
        double qR=0.;

        try
        {
            qL =
                QBaseFromT1fine(
                    t1fineL,
                    calibL
                );

            qR =
                QBaseFromT1fine(
                    t1fineR,
                    calibR
                );
        }
        catch(const std::exception&)
        {
            continue;
        }


        const double biasPredicted =
            kClockPeriodPs *
            (
                -(corrL.scale-1.)*qL
                +(corrR.scale-1.)*qR
                -corrL.offset
                +corrR.offset
            );


        x.push_back(t1fineL);
        y.push_back(biasPredicted);
    }


    if(x.size()<3)
        return 0.;


    TGraph graph(
        x.size(),
        x.data(),
        y.data()
    );


    TF1 fit(
        "fPredictedBiasSlope_tmp",
        "pol1",
        fitInfo.t1fineLGenMin,
        fitInfo.t1fineLGenMax
    );


    graph.Fit(
        &fit,
        "QNR"
    );


    return fit.GetParameter(1);
}




BiasSlopeInfo SaveBiasVsT1fineL(
    const DataDrivenToyResults& r,
    const ProfileFitInfo& fitInfo,
    const TDCCalib& calibL,
    const TDCCalib& calibR,
    const LinearCorrection& corrL,
    const LinearCorrection& corrR,
    const std::string& out,
    const int barID,
    const int tacID)
{
    BiasSlopeInfo result;


    if(r.t1fineL.empty() || r.biasPs.empty())
        return result;


    TCanvas* c =
        new TCanvas(
            Form("cBiasVsT1fineL_%02d",barID),
            "",
            1000,
            750
        );

    PrepareCanvas(c);


    TGraph* g =
        new TGraph(
            r.t1fineL.size(),
            r.t1fineL.data(),
            r.biasPs.data()
        );


    g->SetTitle(
        ";t1fine_{L} [ADC];"
        "#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps]"
    );


    StyleGraph(
        g,
        kBlack,
        20,
        0.40
    );


    // -------------------------------------------------------------------------
    // Automatic y range
    // -------------------------------------------------------------------------

    const double yMin =
        TMath::MinElement(
            g->GetN(),
            g->GetY()
        );

    const double yMax =
        TMath::MaxElement(
            g->GetN(),
            g->GetY()
        );


    double deltaY =
        yMax-yMin;

    if(deltaY<=0.)
        deltaY=1.;


    g->GetYaxis()->SetRangeUser(
        yMin-0.15*deltaY,
        yMax+0.30*deltaY
    );


    g->Draw("AP");


    // -------------------------------------------------------------------------
    // Linear fit to the toy MC bias
    // -------------------------------------------------------------------------

    TF1* fitToy =
        new TF1(
            Form("fBiasToy_bar%02d",barID),
            "pol1",
            fitInfo.t1fineLGenMin,
            fitInfo.t1fineLGenMax
        );


    fitToy->SetLineColor(kBlue+1);
    fitToy->SetLineWidth(2);


    g->Fit(
        fitToy,
        "QR"
    );


    result.toySlope =
        fitToy->GetParameter(1);

    result.toySlopeError =
        fitToy->GetParError(1);


    // -------------------------------------------------------------------------
    // Expected slope from TDC calibrations + linear transformations
    // -------------------------------------------------------------------------

    result.predictedSlope = ComputePredictedBiasSlope(
            fitInfo,
            calibL,
            calibR,
            corrL,
            corrR
        );


    // Draw a line with the predicted slope.
    // Its intercept is chosen so that it crosses the toy fit at the middle
    // of the generation interval. This allows a direct visual comparison
    // of the slopes.
    // -------------------------------------------------------------------------

    const double xMiddle =
        0.5*
        (
            fitInfo.t1fineLGenMin
            +fitInfo.t1fineLGenMax
        );


    const double yMiddle =
        fitToy->Eval(
            xMiddle
        );


    const double predictedIntercept =
        yMiddle
        -result.predictedSlope*xMiddle;


    TF1* fitPredicted =
        new TF1(
            Form("fBiasPredicted_bar%02d",barID),
            "[0]+[1]*x",
            fitInfo.t1fineLGenMin,
            fitInfo.t1fineLGenMax
        );


    fitPredicted->SetParameter(
        0,
        predictedIntercept
    );

    fitPredicted->SetParameter(
        1,
        result.predictedSlope
    );


    fitPredicted->SetLineColor(kRed+1);
    fitPredicted->SetLineStyle(2);
    fitPredicted->SetLineWidth(2);

    fitPredicted->Draw("SAME");


    // -------------------------------------------------------------------------
    // Legend
    // -------------------------------------------------------------------------

    TLegend* leg =
        new TLegend(
            0.18,
            0.68,
            0.62,
            0.87
        );


    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.031);


    leg->AddEntry(
        g,
        "generated pseudo-events",
        "p"
    );


    leg->AddEntry(
        fitToy,
        Form(
            "toy fit: slope = %.4f #pm %.4f ps/ADC",
            result.toySlope,
            result.toySlopeError
        ),
        "l"
    );


    leg->AddEntry(
        fitPredicted,
        Form(
            "analytic expectation: slope = %.4f ps/ADC",
            result.predictedSlope
        ),
        "l"
    );


    leg->Draw();


    DrawChannelLabel(
        barID,
        "L/R",
        tacID
    );

    DrawCMSLabel();


    c->SaveAs(
        out.c_str()
    );


    delete c;
    delete g;
    delete fitToy;
    delete fitPredicted;


    return result;
}






BarSummary BuildSummary(const DataDrivenToyResults& r,
                        const ProfileFitInfo& fitInfo,
                        const LinearCorrection& corrL,
                        const LinearCorrection& corrR,
                        const int barID)
{
    BarSummary s;

    s.barID = barID;
    s.profileP1 = fitInfo.p1;
    s.chi2Ndf =
        (fitInfo.ndf > 0
        ? fitInfo.chi2 / static_cast<double>(fitInfo.ndf)
        : 0.);


    // -------------------------------------------------------------------------
    // Mean bias directly evaluated event-by-event
    // -------------------------------------------------------------------------

    MeanAndRMS(
        r.biasPs,
        s.meanBiasPs,
        s.rmsBiasPs
    );


    // -------------------------------------------------------------------------
    // Mean base qT1 values
    // -------------------------------------------------------------------------

    double rmsQBaseL = 0.;
    double rmsQBaseR = 0.;

    MeanAndRMS(
        r.qBaseL,
        s.meanQBaseL,
        rmsQBaseL
    );

    MeanAndRMS(
        r.qBaseR,
        s.meanQBaseR,
        rmsQBaseR
    );


    // -------------------------------------------------------------------------
    // Separation directly observed in the toy
    //
    // <DeltaT_corr> - <DeltaT_base>
    // -------------------------------------------------------------------------

    double meanDeltaTBase = 0.;
    double rmsDeltaTBase = 0.;

    double meanDeltaTCorr = 0.;
    double rmsDeltaTCorr = 0.;

    MeanAndRMS(
        r.deltaTBasePs,
        meanDeltaTBase,
        rmsDeltaTBase
    );

    MeanAndRMS(
        r.deltaTCorrPs,
        meanDeltaTCorr,
        rmsDeltaTCorr
    );

    s.toyMeanSeparationPs =
        meanDeltaTCorr - meanDeltaTBase;


    // -------------------------------------------------------------------------
    // Analytic prediction
    //
    // <DeltaT_corr - DeltaT_base>
    //
    // = Tclk [
    //      -(aL-1)<qL>
    //      +(aR-1)<qR>
    //      -bL+bR
    //   ]
    // -------------------------------------------------------------------------

    s.predictedMeanSeparationPs =
        kClockPeriodPs *
        (
            -(corrL.scale - 1.) * s.meanQBaseL
            +(corrR.scale - 1.) * s.meanQBaseR
            -corrL.offset
            +corrR.offset
        );


    return s;
}


void SaveMeanBiasVsBar(const std::vector<BarSummary>& summaries,const std::string& out,const int tacID)
{
    if(summaries.empty()) return;
    std::vector<double> x,y; for(const auto& s:summaries){x.push_back(s.barID); y.push_back(s.meanBiasPs);}
    TCanvas* c=new TCanvas("cMeanBiasVsBar","",1000,750); PrepareCanvas(c);
    TGraph* g=new TGraph(x.size(),x.data(),y.data()); g->SetTitle(";DUT bar ID;#LT#Delta t_{LR}^{linear}-#Delta t_{LR}^{base}#GT [ps]");
    StyleGraph(g,kBlack,20,1.0); g->Draw("APL"); g->GetXaxis()->SetLimits(-0.5,15.5);
    TLine* z=new TLine(-0.5,0.,15.5,0.); z->SetLineStyle(2); z->SetLineColor(kGray+2); z->SetLineWidth(2); z->Draw("SAME");
    TLatex l; l.SetNDC(); l.SetTextFont(42); l.SetTextSize(0.035); l.DrawLatex(0.68,0.84,Form("TAC ID %d",tacID));
    DrawCMSLabel(); c->SaveAs(out.c_str()); delete c; delete g; delete z;
}




void SaveMeanSeparationPredictionVsToy(
    const std::vector<BarSummary>& summaries,
    const std::string& out,
    const int tacID)
{
    if(summaries.empty())
        return;

    std::vector<double> barID;
    std::vector<double> predicted;
    std::vector<double> toy;

    for(const auto& s : summaries)
    {
        barID.push_back(
            static_cast<double>(s.barID)
        );

        predicted.push_back(
            s.predictedMeanSeparationPs
        );

        toy.push_back(
            s.toyMeanSeparationPs
        );
    }


    TGraph* gPredicted =
        new TGraph(
            barID.size(),
            barID.data(),
            predicted.data()
        );

    TGraph* gToy =
        new TGraph(
            barID.size(),
            barID.data(),
            toy.data()
        );


    gPredicted->SetTitle(
        ";DUT bar ID;"
        "#LT#Delta t_{LR}^{linear}#GT - "
        "#LT#Delta t_{LR}^{base}#GT [ps]"
    );


    StyleGraph(
        gPredicted,
        kRed+1,
        20,
        1.0
    );

    StyleGraph(
        gToy,
        kBlue+1,
        24,
        1.0
    );


    const double yMin =
        std::min(
            TMath::MinElement(
                gPredicted->GetN(),
                gPredicted->GetY()
            ),
            TMath::MinElement(
                gToy->GetN(),
                gToy->GetY()
            )
        );

    const double yMax =
        std::max(
            TMath::MaxElement(
                gPredicted->GetN(),
                gPredicted->GetY()
            ),
            TMath::MaxElement(
                gToy->GetN(),
                gToy->GetY()
            )
        );

    double deltaY = yMax-yMin;

    if(deltaY <= 0.)
        deltaY = 1.;


    TCanvas* c =
        new TCanvas(
            "cMeanSeparationPredictionVsToy",
            "",
            1000,
            750
        );

    PrepareCanvas(c);


    gPredicted->GetYaxis()->SetRangeUser(
        yMin - 0.15*deltaY,
        yMax + 0.30*deltaY
    );

    gPredicted->Draw("APL");

    gPredicted->GetXaxis()->SetLimits(
        -0.5,
        15.5
    );

    gToy->Draw("PL SAME");


    TLegend* leg =
        new TLegend(
            0.20,
            0.73,
            0.58,
            0.87
        );

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.033);

    leg->AddEntry(
        gPredicted,
        "analytic prediction",
        "lp"
    );

    leg->AddEntry(
        gToy,
        "toy MC",
        "lp"
    );

    leg->Draw();


    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.035);

    latex.DrawLatex(
        0.68,
        0.84,
        Form("TAC ID %d",tacID)
    );


    DrawCMSLabel();

    c->SaveAs(
        out.c_str()
    );


    delete c;
    delete gPredicted;
    delete gToy;
}







void SaveBiasSlopePredictionVsToy(
    const std::vector<BarSummary>& summaries,
    const std::string& out,
    const int tacID)
{
    if(summaries.empty())
        return;


    std::vector<double> barID;

    std::vector<double> toySlope;
    std::vector<double> toySlopeError;

    std::vector<double> predictedSlope;

    std::vector<double> zeroError;


    for(const auto& s : summaries)
    {
        barID.push_back(
            static_cast<double>(s.barID)
        );

        toySlope.push_back(
            s.toyBiasSlopePsPerADC
        );

        toySlopeError.push_back(
            s.toyBiasSlopeErrorPsPerADC
        );

        predictedSlope.push_back(
            s.predictedBiasSlopePsPerADC
        );

        zeroError.push_back(
            0.0
        );
    }


    TGraphErrors* gToy =
        new TGraphErrors(
            barID.size(),
            barID.data(),
            toySlope.data(),
            zeroError.data(),
            toySlopeError.data()
        );


    TGraph* gPredicted =
        new TGraph(
            barID.size(),
            barID.data(),
            predictedSlope.data()
        );


    gToy->SetTitle(
        ";DUT bar ID;"
        "bias slope d(#Delta t_{LR}^{linear}-#Delta t_{LR}^{base})/"
        "d(t1fine_{L}) [ps/ADC]"
    );


    StyleGraph(
        gToy,
        kBlue+1,
        24,
        1.10
    );


    StyleGraph(
        gPredicted,
        kRed+1,
        20,
        1.0
    );


    // -------------------------------------------------------------------------
    // Common y range
    // -------------------------------------------------------------------------

    double yMin =
        std::min(
            TMath::MinElement(
                gToy->GetN(),
                gToy->GetY()
            ),
            TMath::MinElement(
                gPredicted->GetN(),
                gPredicted->GetY()
            )
        );


    double yMax =
        std::max(
            TMath::MaxElement(
                gToy->GetN(),
                gToy->GetY()
            ),
            TMath::MaxElement(
                gPredicted->GetN(),
                gPredicted->GetY()
            )
        );


    double deltaY =
        yMax-yMin;

    if(deltaY<=0.)
        deltaY=1.;


    TCanvas* c =
        new TCanvas(
            "cBiasSlopePredictionVsToy",
            "",
            1000,
            750
        );


    PrepareCanvas(c);


    gToy->GetYaxis()->SetRangeUser(
        yMin-0.15*deltaY,
        yMax+0.30*deltaY
    );


    gToy->Draw("AP");

    gToy->GetXaxis()->SetLimits(
        -0.5,
        15.5
    );


    gPredicted->Draw(
        "PL SAME"
    );


    // Zero slope reference
    TLine* zero =
        new TLine(
            -0.5,
            0.,
            15.5,
            0.
        );


    zero->SetLineColor(kGray+2);
    zero->SetLineStyle(2);
    zero->SetLineWidth(2);

    zero->Draw("SAME");


    TLegend* leg =
        new TLegend(
            0.20,
            0.72,
            0.57,
            0.87
        );


    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.032);


    leg->AddEntry(
        gToy,
        "toy MC",
        "pe"
    );


    leg->AddEntry(
        gPredicted,
        "analytic prediction",
        "lp"
    );


    leg->Draw();


    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.035);

    latex.DrawLatex(
        0.68,
        0.84,
        Form("TAC ID %d",tacID)
    );


    DrawCMSLabel();


    c->SaveAs(
        out.c_str()
    );


    delete c;
    delete gToy;
    delete gPredicted;
    delete zero;
}




} // namespace

void dataDrivenToy_sameTCoarse_profile_linearCorrection()
{
    using namespace TDCScanByT1fine;
    using namespace TDCDataDrivenProfileSameCoarse;

    gROOT->SetBatch(kTRUE); setTDRStyle(); gROOT->ForceStyle();
    gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

    // USER PARAMETERS
    const int threshold=10;
    const int tacID=1;
    const int chipID=7;
    const int branch=1;
    const double Vov=3.00;
    const int energyBin=1;
    const int nPseudoEvents=100000;
    const unsigned int randomSeed=12345;

    // Fraction removed from EACH side of the measured t1fine-L range.
    // 0.10 => central 80% retained.
    const double edgeExclusionFraction=0.10;

    const std::string inputProfileFile=
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
        "PKU_AA_83/refCharacterization/test/"
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    const std::string calibrationFile=
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    const std::string linearCorrectionFile=
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);

    const std::string t1fineRangeFile=
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",threshold);

    const std::string outputDir=
        Form("/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/dataDriven_sameCoarse_profile_linearCorrection/th%02d_TAC%02d_n%d_edge%.2f",
             threshold,tacID,nPseudoEvents,edgeExclusionFraction);

    const std::string perBarDir=outputDir+"/per_bar";
    const std::string summaryDir=outputDir+"/summary";
    gSystem->mkdir(perBarDir.c_str(),true); gSystem->mkdir(summaryDir.c_str(),true);
    gRandom->SetSeed(randomSeed);

    std::unique_ptr<TFile> inputFile(TFile::Open(inputProfileFile.c_str(),"READ"));
    if(!inputFile || inputFile->IsZombie()) { std::cerr<<"[ERROR] Cannot open "<<inputProfileFile<<std::endl; return; }

    std::vector<BarSummary> summaries;

    for(int barID=0;barID<16;++barID)
    {
        int chL=-1,chR=-1;
        if(!GetChannelID(barID,"L",chL) || !GetChannelID(barID,"R",chR)) continue;

        const std::string profileName=GetProfileName(barID,Vov,threshold,energyBin);
        TProfile* profile=dynamic_cast<TProfile*>(inputFile->Get(profileName.c_str()));
        if(!profile || profile->GetEntries()<=0.) { std::cerr<<"[WARNING] missing/empty "<<profileName<<std::endl; continue; }

        TDCCalib calibL,calibR; LinearCorrection corrL,corrR; T1fineRange rangeL,rangeR;
        if(!LoadTDCCalibration(calibrationFile,chipID,chL,tacID,branch,calibL)) continue;
        if(!LoadTDCCalibration(calibrationFile,chipID,chR,tacID,branch,calibR)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacID,corrL)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacID,corrR)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"L",tacID,rangeL)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"R",tacID,rangeR)) continue;

        ProfileFitInfo fitInfo;
        try { fitInfo=FitProfile(profile,rangeL,edgeExclusionFraction); }
        catch(const std::exception& e) { std::cerr<<"[WARNING] bar "<<barID<<": "<<e.what()<<std::endl; continue; }

        DataDrivenToyResults results;
        try { results=GenerateToy(fitInfo,calibL,calibR,corrL,corrR,rangeR,nPseudoEvents); }
        catch(const std::exception& e) { std::cerr<<"[WARNING] toy bar "<<barID<<": "<<e.what()<<std::endl; continue; }
        if(results.eventIndex.empty()) continue;

        const std::string barDir=Form("%s/bar%02d_TAC%02d",perBarDir.c_str(),barID,tacID);
        gSystem->mkdir(barDir.c_str(),true);

        SaveProfileWithFit(profile,fitInfo,barDir+Form("/profile_fit_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
        SaveGeneratedCorrelation(results,fitInfo,barDir+Form("/generated_t1fineR_vs_t1fineL_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
        SaveDeltaHistograms(results,barDir+Form("/deltaTLR_base_vs_linear_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
        SaveBiasHistogram(results,barDir+Form("/linearMinusBase_bias_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
        SaveDeltaVsT1fineL(results,barDir+Form("/deltaTLR_vs_t1fineL_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);

/*
SaveBiasVsT1fineL(
    results,
    barDir+
    Form(
        "/linearMinusBase_bias_vs_t1fineL_bar%02d_TAC%02d.pdf",
        barID,
        tacID
    ),
    barID,
    tacID
);

*/

const BiasSlopeInfo biasSlope =
    SaveBiasVsT1fineL(
        results,
        fitInfo,
        calibL,
        calibR,
        corrL,
        corrR,
        barDir+
        Form(
            "/linearMinusBase_bias_vs_t1fineL_bar%02d_TAC%02d.pdf",
            barID,
            tacID
        ),
        barID,
        tacID
    );



	BarSummary s =
    BuildSummary(
        results,
        fitInfo,
        corrL,
        corrR,
        barID
    );


s.toyBiasSlopePsPerADC =
    biasSlope.toySlope;

s.toyBiasSlopeErrorPsPerADC =
    biasSlope.toySlopeError;

s.predictedBiasSlopePsPerADC =
    biasSlope.predictedSlope;

	summaries.push_back(s);

        std::cout<<"[BAR "<<barID<<"] p0="<<fitInfo.p0<<" p1="<<fitInfo.p1
                 <<" chi2/ndf="<<(fitInfo.ndf>0 ? fitInfo.chi2/fitInfo.ndf : 0.)
                 <<" generated="<<results.eventIndex.size()
                 <<" mean bias="<<s.meanBiasPs<<" ps RMS="<<s.rmsBiasPs<<" ps"<<std::endl;
    }

    SaveMeanBiasVsBar(summaries,summaryDir+Form("/mean_linearMinusBase_bias_vs_barID_th%02d_TAC%02d.pdf",threshold,tacID),tacID);
    
    SaveMeanSeparationPredictionVsToy(
    summaries,
    summaryDir+
    Form(
        "/meanSeparation_prediction_vs_toy_barID_th%02d_TAC%02d.pdf",
        threshold,
        tacID
    ),
    tacID
);
   


SaveBiasSlopePredictionVsToy(
    summaries,
    summaryDir+
    Form(
        "/biasSlope_prediction_vs_toy_barID_th%02d_TAC%02d.pdf",
        threshold,
        tacID
    ),
    tacID
);


    std::cout<<"\n[OK] Output saved in:\n"<<outputDir<<std::endl;
}
