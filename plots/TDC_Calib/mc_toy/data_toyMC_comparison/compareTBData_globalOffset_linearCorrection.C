#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"
#include "interface/TDCScanUtils.h"

namespace TBLinearOffsetComparison
{
using namespace TDCScanByT1fine;

struct BarResult
{
    int barID=-1;
    double meanBasePs=0.;
    double meanCorrPs=0.;
    double measuredSeparationPs=0.;
    double meanQBaseL=0.;
    double meanQBaseR=0.;
    double predictedSeparationPs=0.;
};

std::string GetDeltaTLRHistogramName(const int barID,const double Vov,const int threshold,const int energyBin)
{
    return Form("h1_deltaT_tL_tR_bar%02d_Vov%.2f_th%02d_energyBin%02d",barID,Vov,threshold,energyBin);
}

std::string GetQT1HistogramName(const int barID,const std::string& side,const double Vov,const int threshold,const int energyBin,const int tacID)
{
    if(side=="L")
        return Form("h2_t1fineL_vs_qTL_bar%02d_Vov%.2f_th%02d_energyBin%02d_tacID%02d",barID,Vov,threshold,energyBin,tacID);

    return Form("h2_t1fineR_vs_qTR_bar%02d_Vov%.2f_th%02d_energyBin%02d_tacID%02d",barID,Vov,threshold,energyBin,tacID);
}

double GetMeanQFromTH2(TH2F* histogram)
{
    if(!histogram || histogram->GetEntries()<=0.)
        return std::numeric_limits<double>::quiet_NaN();

    std::unique_ptr<TH1D> projection(histogram->ProjectionY(Form("%s_projectionY_tmp",histogram->GetName())));
    if(!projection || projection->GetEntries()<=0.)
        return std::numeric_limits<double>::quiet_NaN();

    return projection->GetMean();
}

void SaveOverlay(TH1F* hBaseInput,TH1F* hCorrInput,const std::string& outputFile,const int barID,const int tacID,const bool normalizeToUnitArea=false)
{
    if(!hBaseInput || !hCorrInput) return;

    TH1F* hBase=dynamic_cast<TH1F*>(hBaseInput->Clone(Form("hBaseClone_bar%02d",barID)));
    TH1F* hCorr=dynamic_cast<TH1F*>(hCorrInput->Clone(Form("hCorrClone_bar%02d",barID)));
    if(!hBase || !hCorr) return;

    hBase->SetDirectory(nullptr); hCorr->SetDirectory(nullptr);

    if(normalizeToUnitArea)
    {
        if(hBase->Integral()>0.) hBase->Scale(1./hBase->Integral());
        if(hCorr->Integral()>0.) hCorr->Scale(1./hCorr->Integral());
        hBase->GetYaxis()->SetTitle("normalized entries");
    }
    else hBase->GetYaxis()->SetTitle("Events");

    hBase->SetLineColor(kRed+1); hBase->SetLineWidth(2);
    hCorr->SetLineColor(kBlue+1); hCorr->SetLineWidth(2);

    TCanvas* canvas=new TCanvas(Form("cDeltaTLR_bar%02d",barID),"",1000,750);
    PrepareCanvas(canvas);

    const double maximum=std::max(hBase->GetMaximum(),hCorr->GetMaximum());
    hBase->SetMaximum(1.35*maximum);
    hBase->GetXaxis()->SetTitle("t_{L}-t_{R} [ps]");

    hBase->Draw("HIST");
    hCorr->Draw("HIST SAME");

    const double meanBase=hBase->GetMean();
    const double meanCorr=hCorr->GetMean();
    const double separation=meanCorr-meanBase;

    TLegend* legend=new TLegend(0.18,0.66,0.62,0.87);
    legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.031);
    legend->AddEntry(hBase,Form("base TDC: #LT#Delta t_{LR}#GT = %.2f ps",meanBase),"l");
    legend->AddEntry(hCorr,Form("linear corrected: #LT#Delta t_{LR}#GT = %.2f ps",meanCorr),"l");
    legend->AddEntry((TObject*)nullptr,Form("#Delta#mu = %.2f ps",separation),"");
    legend->Draw();

    DrawChannelLabel(barID,"L/R",tacID);
    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str());

    delete canvas; delete hBase; delete hCorr;
}

void SaveSummary(const std::vector<BarResult>& results,const std::string& outputFile,const int tacID)
{
    if(results.empty()) return;

    std::vector<double> bar,measured,predicted;
    for(const auto& result : results)
    {
        bar.push_back(static_cast<double>(result.barID));
        measured.push_back(result.measuredSeparationPs);
        predicted.push_back(result.predictedSeparationPs);
    }

    TGraph* gMeasured=new TGraph(bar.size(),bar.data(),measured.data());
    TGraph* gPredicted=new TGraph(bar.size(),bar.data(),predicted.data());

    gMeasured->SetTitle(";DUT bar ID;#LT#Delta t_{LR}^{linear}#GT - #LT#Delta t_{LR}^{base}#GT [ps]");
    StyleGraph(gMeasured,kBlue+1,24,1.10);
    StyleGraph(gPredicted,kRed+1,20,1.00);

    const double yMin=std::min(TMath::MinElement(gMeasured->GetN(),gMeasured->GetY()),TMath::MinElement(gPredicted->GetN(),gPredicted->GetY()));
    const double yMax=std::max(TMath::MaxElement(gMeasured->GetN(),gMeasured->GetY()),TMath::MaxElement(gPredicted->GetN(),gPredicted->GetY()));
    double deltaY=yMax-yMin; if(deltaY<=0.) deltaY=1.;

    TCanvas* canvas=new TCanvas("cGlobalOffsetSummary","",1000,750);
    PrepareCanvas(canvas);
    gMeasured->GetYaxis()->SetRangeUser(yMin-0.15*deltaY,yMax+0.30*deltaY);
    gMeasured->Draw("APL");
    gMeasured->GetXaxis()->SetLimits(-0.5,15.5);
    gPredicted->Draw("PL SAME");

    TLine* zero=new TLine(-0.5,0.,15.5,0.);
    zero->SetLineColor(kGray+2); zero->SetLineStyle(2); zero->SetLineWidth(2); zero->Draw("SAME");

    TLegend* legend=new TLegend(0.18,0.73,0.58,0.87);
    legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.032);
    legend->AddEntry(gMeasured,"TB data: measured","lp");
    legend->AddEntry(gPredicted,"analytic prediction","lp");
    legend->Draw();

    TLatex info; info.SetNDC(); info.SetTextFont(42); info.SetTextSize(0.035);
    info.DrawLatex(0.68,0.84,Form("TAC ID %d",tacID));

    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str());

    delete canvas; delete gMeasured; delete gPredicted; delete zero;
}

} // namespace TBLinearOffsetComparison

void compareTBData_globalOffset_linearCorrection()
{
    using namespace TDCScanByT1fine;
    using namespace TBLinearOffsetComparison;

    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);
    gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

    const double Vov=3.00;
    const int threshold=10;
    const int energyBin=1;
    const int tacID=1;
    const bool normalizeToUnitArea=false;

    const std::string baseFileName=
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/"
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    const std::string correctedFileName=
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/TDC_corr_v2/"
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    const std::string linearCorrectionFile=
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);

    const std::string outputDirectory=
        Form("/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/TB_data_linearCorrection/globalOffset/Vov%.2f_th%02d_TAC%02d_energyBin%02d",Vov,threshold,tacID,energyBin);

    const std::string perBarDirectory=outputDirectory+"/per_bar";
    const std::string summaryDirectory=outputDirectory+"/summary";
    gSystem->mkdir(perBarDirectory.c_str(),true);
    gSystem->mkdir(summaryDirectory.c_str(),true);

    std::unique_ptr<TFile> baseFile(TFile::Open(baseFileName.c_str(),"READ"));
    std::unique_ptr<TFile> correctedFile(TFile::Open(correctedFileName.c_str(),"READ"));

    if(!baseFile || baseFile->IsZombie()) { std::cerr<<"[ERROR] Cannot open base file:\n"<<baseFileName<<std::endl; return; }
    if(!correctedFile || correctedFile->IsZombie()) { std::cerr<<"[ERROR] Cannot open corrected file:\n"<<correctedFileName<<std::endl; return; }

    std::vector<BarResult> results;

    for(int barID=0;barID<16;++barID)
    {
        const std::string deltaHistogramName=GetDeltaTLRHistogramName(barID,Vov,threshold,energyBin);

        TH1F* hBase=dynamic_cast<TH1F*>(baseFile->Get(deltaHistogramName.c_str()));
        TH1F* hCorr=dynamic_cast<TH1F*>(correctedFile->Get(deltaHistogramName.c_str()));

        if(!hBase || !hCorr)
        {
            std::cerr<<"[WARNING] Missing DeltaTLR histogram for bar "<<barID<<": "<<deltaHistogramName<<std::endl;
            continue;
        }

	/*
        const std::string qHistogramNameL=GetQT1HistogramName(barID,"L",Vov,threshold,energyBin,tacID);
        const std::string qHistogramNameR=GetQT1HistogramName(barID,"R",Vov,threshold,energyBin,tacID);

        TH2F* h2QL=dynamic_cast<TH2F*>(baseFile->Get(qHistogramNameL.c_str()));
        TH2F* h2QR=dynamic_cast<TH2F*>(baseFile->Get(qHistogramNameR.c_str()));

        if(!h2QL || !h2QR)
        {
            std::cerr<<"[WARNING] Missing qT1 TH2F for bar "<<barID
                     <<"\n  L: "<<qHistogramNameL<<"\n  R: "<<qHistogramNameR<<std::endl;
            continue;
        }


        const double meanQL=GetMeanQFromTH2(h2QL);
        const double meanQR=GetMeanQFromTH2(h2QR);

	*/
        const double meanQL=1.;
        const double meanQR= 1.;

        LinearCorrection corrL,corrR;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacID,corrL)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacID,corrR)) continue;

        BarResult result;
        result.barID=barID;
        result.meanBasePs=hBase->GetMean();
        result.meanCorrPs=hCorr->GetMean();
        result.measuredSeparationPs=result.meanCorrPs-result.meanBasePs;
        result.meanQBaseL=meanQL;
        result.meanQBaseR=meanQR;
        result.predictedSeparationPs=kClockPeriodPs * (-(corrL.scale-1.0)*meanQL +(corrR.scale-1.0)*meanQR -corrL.offset +corrR.offset);

        results.push_back(result);

        const std::string barDirectory=Form("%s/bar%02d_TAC%02d",perBarDirectory.c_str(),barID,tacID);
        gSystem->mkdir(barDirectory.c_str(),true);

        SaveOverlay(hBase,hCorr,barDirectory+Form("/deltaTLR_base_vs_linear_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID,normalizeToUnitArea);

        std::cout<<"[BAR "<<barID<<"] "
                 <<"meanBase="<<result.meanBasePs<<" ps"
                 <<" meanCorr="<<result.meanCorrPs<<" ps"
                 <<" measured shift="<<result.measuredSeparationPs<<" ps"
                 <<" | <qL>="<<result.meanQBaseL
                 <<" <qR>="<<result.meanQBaseR
                 <<" | predicted shift="<<result.predictedSeparationPs<<" ps"
                 <<" | closure="<<result.measuredSeparationPs-result.predictedSeparationPs<<" ps"
                 <<std::endl;
    }

    SaveSummary(results,summaryDirectory+Form("/globalOffset_measured_vs_predicted_Vov%.2f_th%02d_TAC%02d_energyBin%02d.pdf",Vov,threshold,tacID,energyBin),tacID);

    std::cout<<"\n[OK] Output saved in:\n"<<outputDirectory<<std::endl;
}
