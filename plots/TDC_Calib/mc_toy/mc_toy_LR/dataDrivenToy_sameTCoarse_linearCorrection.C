#include <TFile.h>
#include <TH2F.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TRandom.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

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

namespace TDCDataDrivenSameCoarse
{
    using namespace TDCScanByT1fine;

    struct DataDrivenToyResults
    {
        std::vector<double> eventIndex;
        std::vector<double> t1fineL, t1fineR;
        std::vector<double> qBaseL, qBaseR;
        std::vector<double> qCorrL, qCorrR;
        std::vector<double> deltaTBasePs, deltaTCorrPs;
        std::vector<double> deltaCorrMinusBasePs;
        std::vector<double> qCombinationExpectedBias;
    };

    struct BarSummary
    {
        int barID=-1;
        int tacID=-1;
        int nGenerated=0;

        double meanBasePs=0.;
        double rmsBasePs=0.;
        double meanCorrPs=0.;
        double rmsCorrPs=0.;
        double meanBiasPs=0.;
        double rmsBiasPs=0.;

        double slopeBiasVsQComb=0.;
        double slopeBiasVsQCombErr=0.;
    };

// ----------------------------------------------------------------------------------------

    // Assumed axes: x=t1fine_L, y=t1fine_R.
std::string GetHistogramName(const int barID,
                             const int threshold)
{
    return Form(
        "h2_phaseL_vs_phaseR_bar%02d_Vov3.00_th%02d_energyBin01",
        barID,
        threshold
    );
}

// ----------------------------------------------------------------------------------------

    void MeanAndRMS(const std::vector<double>& values,double& mean,double& rms)
    {
        mean=0.; rms=0.;
        if(values.empty()) return;

        const double n=static_cast<double>(values.size());
        mean=std::accumulate(values.begin(),values.end(),0.0)/n;

        double sum2=0.;
        for(const double value : values) sum2+=value*value;

        rms=std::sqrt(std::max(0.0,sum2/n-mean*mean));
    }

// ----------------------------------------------------------------------------------------


    // TH2::GetRandom2 samples the measured 2D density. Because t1fine is an
    // ADC code, the sampled coordinates are rounded to the nearest integer.
    void SampleT1finePair(TH2F* histogram,double& t1fineL,double& t1fineR)
    {
        if(!histogram)
            throw std::runtime_error("Null TH2F in SampleT1finePair().");

        double x=0.,y=0.;
        histogram->GetRandom2(x,y);

        t1fineL=static_cast<double>(std::lround(x));
        t1fineR=static_cast<double>(std::lround(y));
    }

// ----------------------------------------------------------------------------------------


    // SAME-TCOARSE ONLY: the common coarse term cancels exactly.
    //
    // Base:
    //   Dt_base = 6250[-qL+qR-t0L+t0R]
    //
    // Linear corrected:
    //   Dt_corr = 6250[-qL_corr+qR_corr-t0L+t0R]
    //
    // Therefore:
    //   Dt_corr-Dt_base =
    //   6250[-(aL-1)qL+(aR-1)qR-bL+bR].
    DataDrivenToyResults GenerateToy(TH2F* histogram,
                           const TDCCalib& calibrationL,
                           const TDCCalib& calibrationR,
                           const LinearCorrection& correctionL,
                           const LinearCorrection& correctionR,
                           const T1fineRange& rangeL,
                           const T1fineRange& rangeR,
                           const int nEvents)
    {
        if(nEvents<=0) throw std::runtime_error("nEvents must be positive.");

        DataDrivenToyResults results;
        results.eventIndex.reserve(nEvents);
        results.t1fineL.reserve(nEvents);
        results.t1fineR.reserve(nEvents);
        results.qBaseL.reserve(nEvents);
        results.qBaseR.reserve(nEvents);
        results.qCorrL.reserve(nEvents);
        results.qCorrR.reserve(nEvents);
        results.deltaTBasePs.reserve(nEvents);
        results.deltaTCorrPs.reserve(nEvents);
        results.deltaCorrMinusBasePs.reserve(nEvents);
        results.qCombinationExpectedBias.reserve(nEvents);

        int generated=0;
        int attempts=0;
        const int maxAttempts=20*nEvents;

        while(generated<nEvents && attempts<maxAttempts)
        {
            ++attempts;

            double t1fineL=0.,t1fineR=0.;
            SampleT1finePair(histogram,t1fineL,t1fineR);

            if(t1fineL<rangeL.t1fineMin || t1fineL>rangeL.t1fineMax) continue;
            if(t1fineR<rangeR.t1fineMin || t1fineR>rangeR.t1fineMax) continue;

            double qBaseL=0.,qBaseR=0.;

            try
            {
                qBaseL=QBaseFromT1fine(t1fineL,calibrationL);
                qBaseR=QBaseFromT1fine(t1fineR,calibrationR);
            }
            catch(const std::exception&)
            {
                continue;
            }

            const double qCorrL=ApplyLinearCorrection(qBaseL,correctionL);
            const double qCorrR=ApplyLinearCorrection(qBaseR,correctionR);

            const double deltaTBasePs = (-qBaseL+qBaseR-calibrationL.t0+calibrationR.t0)*kClockPeriodPs;
            const double deltaTCorrPs = (-qCorrL+qCorrR-calibrationL.t0+calibrationR.t0)*kClockPeriodPs;
            const double bias=deltaTCorrPs-deltaTBasePs;
 
            const double expectedQCombination= 
		    -(correctionL.scale-1.0)*qBaseL+(correctionR.scale-1.0)*qBaseR-correctionL.offset+correctionR.offset;

            results.eventIndex.push_back(generated);
            results.t1fineL.push_back(t1fineL);
            results.t1fineR.push_back(t1fineR);
            results.qBaseL.push_back(qBaseL);
            results.qBaseR.push_back(qBaseR);
            results.qCorrL.push_back(qCorrL);
            results.qCorrR.push_back(qCorrR);
            results.deltaTBasePs.push_back(deltaTBasePs);
            results.deltaTCorrPs.push_back(deltaTCorrPs);
            results.deltaCorrMinusBasePs.push_back(bias);
            results.qCombinationExpectedBias.push_back(expectedQCombination);

            ++generated;
        }

        if(generated<nEvents)
            std::cerr<<"[WARNING] Generated only "<<generated<<" / "<<nEvents<<" pseudo-events."<<std::endl;
        return results;
    }

// ----------------------------------------------------------------------------------------

    TH1D* MakeHistogram(const std::string& name,const std::string& title,const std::vector<double>& values,const int nBins=160)
    {
        if(values.empty()) return nullptr;

        const auto minmax=std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first;
        double xMax=*minmax.second;
        double padding=0.10*(xMax-xMin);
        if(padding<=0.) padding=1.;

        TH1D* h=new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);
        h->SetDirectory(nullptr);
        for(const double value : values) h->Fill(value);
        return h;
    }

// ----------------------------------------------------------------------------------------

    void SaveInputTH2(TH2F* histogram,const std::string& outputFile,const int barID,const int tacID)
    {
        if(!histogram) return;

        TCanvas* canvas=new TCanvas(Form("cInputTH2_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);

        histogram->GetXaxis()->SetTitle("t1fine_{L} [ADC]");
        histogram->GetYaxis()->SetTitle("t1fine_{R} [ADC]");
        histogram->Draw("COLZ");

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }

// ----------------------------------------------------------------------------------------

    void SaveDeltaTHistograms(const DataDrivenToyResults& results,const std::string& outputFile,const int barID,const int tacID)
    {
        if(results.deltaTBasePs.empty() || results.deltaTCorrPs.empty()) return;

        const auto mmBase=std::minmax_element(results.deltaTBasePs.begin(),results.deltaTBasePs.end());
        const auto mmCorr=std::minmax_element(results.deltaTCorrPs.begin(),results.deltaTCorrPs.end());

        double xMin=std::min(*mmBase.first,*mmCorr.first);
        double xMax=std::max(*mmBase.second,*mmCorr.second);
        double padding=0.10*(xMax-xMin);
        if(padding<=0.) padding=1.;
        xMin-=padding; xMax+=padding;

        TH1D* hBase=new TH1D(Form("hDeltaBase_bar%02d",barID),";t_{L}-t_{R} [ps];pseudo-events",180,xMin,xMax);
        TH1D* hCorr=new TH1D(Form("hDeltaCorr_bar%02d",barID),";t_{L}-t_{R} [ps];pseudo-events",180,xMin,xMax);
        hBase->SetDirectory(nullptr);
        hCorr->SetDirectory(nullptr);

        for(const double v:results.deltaTBasePs) hBase->Fill(v);
        for(const double v:results.deltaTCorrPs) hCorr->Fill(v);

        hBase->SetLineColor(kRed+1); 
	hBase->SetLineWidth(2);
        hCorr->SetLineColor(kBlue+1); 
	hCorr->SetLineWidth(2);

        TCanvas* canvas=new TCanvas(Form("cDeltaHist_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);

        hBase->SetMaximum(1.35*std::max(hBase->GetMaximum(),hCorr->GetMaximum()));
        hBase->Draw("HIST");
        hCorr->Draw("HIST SAME");

        TLegend* legend=new TLegend(0.20,0.70,0.60,0.87);
        legend->SetBorderSize(0); 
	legend->SetFillStyle(0); 
	legend->SetTextFont(42); 
	legend->SetTextSize(0.033);
        legend->AddEntry(hBase,Form("base: mean = %.1f ps, RMS = %.1f ps",hBase->GetMean(),hBase->GetRMS()),"l");
        legend->AddEntry(hCorr,Form("linear corrected: mean = %.1f ps, RMS = %.1f ps",hCorr->GetMean(),hCorr->GetRMS()),"l");
        legend->Draw();

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());

        delete canvas; 
	delete hBase; 
	delete hCorr;
    }

// ----------------------------------------------------------------------------------------

    void SaveBiasHistogram(const DataDrivenToyResults& results,const std::string& outputFile,const int barID,const int tacID)
    {
        TH1D* histogram=MakeHistogram(Form("hBias_bar%02d",barID),
                                      ";#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps];pseudo-events",
                                      results.deltaCorrMinusBasePs);
        if(!histogram) return;

        histogram->SetLineColor(kBlack); histogram->SetLineWidth(2);

        TCanvas* canvas=new TCanvas(Form("cBiasHist_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);
        histogram->SetMaximum(1.30*histogram->GetMaximum());
        histogram->Draw("HIST");

        TLine* zero=new TLine(0.,0.,0.,histogram->GetMaximum());
        zero->SetLineStyle(2); 
	zero->SetLineWidth(2); 
	zero->SetLineColor(kGray+2); 
	zero->Draw("SAME");

        TLatex info; 
	info.SetNDC(); 
	info.SetTextFont(42); 
	info.SetTextSize(0.034);
        info.DrawLatex(0.20,0.80,Form("mean bias = %.2f ps",histogram->GetMean()));
        info.DrawLatex(0.20,0.75,Form("RMS = %.2f ps",histogram->GetRMS()));

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());

        delete canvas; 
	delete histogram; 
	delete zero;
    }

// ----------------------------------------------------------------------------------------

    void SaveDeltaTVsT1fineL(const DataDrivenToyResults& results,const std::string& outputFile,const int barID,const int tacID)
    {
        if(results.t1fineL.empty()) return;

        TCanvas* canvas=new TCanvas(Form("cDeltaVsT1fineL_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);

        TGraph* gBase=new TGraph(results.t1fineL.size(),results.t1fineL.data(),results.deltaTBasePs.data());
        TGraph* gCorr=new TGraph(results.t1fineL.size(),results.t1fineL.data(),results.deltaTCorrPs.data());

        gBase->SetTitle(";t1fine_{L} [ADC];t_{L}-t_{R} [ps]");
        StyleGraph(gBase,kRed+1,20,0.35);
        StyleGraph(gCorr,kBlue+1,24,0.35);
        gBase->Draw("AP");
        gCorr->Draw("P SAME");

        TLegend* legend=new TLegend(0.55,0.73,0.88,0.87); 
        legend->SetBorderSize(0); 
	legend->SetFillStyle(0); 
	legend->SetTextFont(42); 
	legend->SetTextSize(0.033);
        legend->AddEntry(gBase,"base TDC calibration","p");
        legend->AddEntry(gCorr,"linear qT1 post-correction","p");
        legend->Draw();

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());

        delete canvas; 
	delete gBase; 
	delete gCorr;
    }

// ----------------------------------------------------------------------------------------

    void SaveBiasVsQBaseL(const DataDrivenToyResults& results,const std::string& outputFile,const int barID,const int tacID)
    {
        if(results.qBaseL.empty()) return;

        TCanvas* canvas=new TCanvas(Form("cBiasVsQL_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);

        TGraph* graph=new TGraph(results.qBaseL.size(),results.qBaseL.data(),results.deltaCorrMinusBasePs.data());
        graph->SetTitle(";qT1_{L}^{base};#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps]");
        StyleGraph(graph,kBlack,20,0.40);
        graph->Draw("AP");

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());

        delete canvas; 
	delete graph;
    }


// ----------------------------------------------------------------------------------------

    BarSummary SaveAnalyticBiasClosure(const DataDrivenToyResults& results,const std::string& outputFile,const int barID,const int tacID,const bool savePlot)
    {
        BarSummary summary;
        summary.barID=barID; summary.tacID=tacID;
        summary.nGenerated=static_cast<int>(results.eventIndex.size());

        MeanAndRMS(results.deltaTBasePs,summary.meanBasePs,summary.rmsBasePs);
        MeanAndRMS(results.deltaTCorrPs,summary.meanCorrPs,summary.rmsCorrPs);
        MeanAndRMS(results.deltaCorrMinusBasePs,summary.meanBiasPs,summary.rmsBiasPs);

        if(results.qCombinationExpectedBias.empty()) return summary;

        TGraph graph(results.qCombinationExpectedBias.size(),results.qCombinationExpectedBias.data(),results.deltaCorrMinusBasePs.data());

        const double xMin=TMath::MinElement(graph.GetN(),graph.GetX());
        const double xMax=TMath::MaxElement(graph.GetN(),graph.GetX());

        TF1 fit(Form("fBiasFit_bar%02d",barID),"pol1",xMin,xMax);
        graph.Fit(&fit,"QNR");

        summary.slopeBiasVsQComb=fit.GetParameter(1);
        summary.slopeBiasVsQCombErr=fit.GetParError(1);

        if(!savePlot) return summary;

        TCanvas* canvas=new TCanvas(Form("cClosure_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);

        TGraph* graphDraw=new TGraph(results.qCombinationExpectedBias.size(),results.qCombinationExpectedBias.data(),results.deltaCorrMinusBasePs.data());
        graphDraw->SetTitle(";-(a_{L}-1)q_{L}+(a_{R}-1)q_{R}-b_{L}+b_{R};#Delta t_{LR}^{linear}-#Delta t_{LR}^{base} [ps]");
        StyleGraph(graphDraw,kBlack,20,0.45,1.20);
        graphDraw->Draw("AP");

        TF1* expected=new TF1(Form("fExpectedBias_bar%02d",barID),Form("%.15g*x",kClockPeriodPs),xMin,xMax);
        expected->SetLineColor(kRed+1); 
	expected->SetLineStyle(2); 
	expected->SetLineWidth(2); 
	expected->Draw("SAME");

        TF1* fitDraw=new TF1(Form("fBiasFitDraw_bar%02d",barID),"pol1",xMin,xMax);
        fitDraw->SetLineColor(kBlue+1); 
	fitDraw->SetLineWidth(2);
        graphDraw->Fit(fitDraw,"QR");

        TLegend* legend=new TLegend(0.18,0.70,0.58,0.87);
        legend->SetBorderSize(0); 
	legend->SetFillStyle(0); 
	legend->SetTextFont(42); 
	legend->SetTextSize(0.031);
        legend->AddEntry(graphDraw,"data-driven pseudo-events","p");
        legend->AddEntry(expected,"expected: y = 6250 x","l");
        legend->AddEntry(fitDraw,Form("fit slope = %.1f #pm %.1f ps",fitDraw->GetParameter(1),fitDraw->GetParError(1)),"l");
        legend->Draw();

        DrawChannelLabel(barID,"L/R",tacID);
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());

        delete canvas; 
	delete graphDraw; 
	delete expected; 
	delete fitDraw;
        return summary;
    }

// ----------------------------------------------------------------------------------------

    void SaveMeanBiasVsBar(const std::vector<BarSummary>& summaries,const std::string& outputFile,const int tacID)
    {
        if(summaries.empty()) return;

        std::vector<double> bar,bias;
        for(const BarSummary& s:summaries){bar.push_back(s.barID); bias.push_back(s.meanBiasPs);}

        TCanvas* canvas=new TCanvas("cMeanBiasVsBar","",1000,750);
        PrepareCanvas(canvas);
        TGraph* graph=new TGraph(bar.size(),bar.data(),bias.data());
        graph->SetTitle(";DUT bar ID;#LT#Delta t_{LR}^{linear}-#Delta t_{LR}^{base}#GT [ps]");
        StyleGraph(graph,kBlack,20,1.0);
        graph->Draw("APL"); graph->GetXaxis()->SetLimits(-0.5,15.5);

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

        DrawCMSLabel(); canvas->SaveAs(outputFile.c_str());
        delete canvas; delete graph; delete zero;
    }



// ----------------------------------------------------------------------------------------

    void SaveClosureSlopeVsBar(const std::vector<BarSummary>& summaries,const std::string& outputFile,const int tacID)
    {
        if(summaries.empty()) return;

        std::vector<double> bar,slope,ex,ey;
        for(const BarSummary& s:summaries)
        {
            bar.push_back(s.barID); slope.push_back(s.slopeBiasVsQComb);
            ex.push_back(0.); ey.push_back(s.slopeBiasVsQCombErr);
        }

        TCanvas* canvas=new TCanvas("cClosureSlopeVsBar","",1000,750);
        PrepareCanvas(canvas);
        TGraphErrors* graph=new TGraphErrors(bar.size(),bar.data(),slope.data(),ex.data(),ey.data());
        graph->SetTitle(";DUT bar ID;fitted bias slope [ps]");
        StyleGraph(graph,kBlack,20,1.0);
        graph->Draw("AP"); graph->GetXaxis()->SetLimits(-0.5,15.5);

        TLine* expected=new TLine(-0.5,kClockPeriodPs,15.5,kClockPeriodPs);
        expected->SetLineColor(kRed+1); expected->SetLineStyle(2); expected->SetLineWidth(2); expected->Draw("SAME");

        TLegend* legend=new TLegend(0.20,0.75,0.52,0.87);
        legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.033);
        legend->AddEntry(graph,"DUT bars","pe"); legend->AddEntry(expected,"expected = 6250 ps","l"); legend->Draw();

        TLatex info; info.SetNDC(); info.SetTextFont(42); info.SetTextSize(0.035);
        info.DrawLatex(0.68,0.84,Form("TAC ID %d",tacID));

        DrawCMSLabel(); canvas->SaveAs(outputFile.c_str());
        delete canvas; delete graph; delete expected;
    }
}


// ----------------------------------------------------------------------------------------


void dataDrivenToy_sameCoarse_linearCorrection()
{
    using namespace TDCScanByT1fine;
    using namespace TDCDataDrivenSameCoarse;

    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    // USER PARAMETERS
    const int threshold=10;
    const int tacID=1;
    const int chipID=7;
    const int branch=1;
    const int nPseudoEvents=100000; // per bar
    const unsigned int randomSeed=12345;
    const bool makePerBarPlots=true;

const std::string inputTH2File =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
    "PKU_AA_83/refCharacterization/test/"
    "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    const std::string calibrationFile=
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    const std::string linearCorrectionFile=
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);

    const std::string t1fineRangeFile=
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",threshold);

    const std::string outputDirectory=
        Form("/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/dataDriven_sameCoarse_linearCorrection/th%02d_TAC%02d_n%d",threshold,tacID,nPseudoEvents);

    const std::string perBarDirectory=outputDirectory+"/per_bar";
    const std::string summaryDirectory=outputDirectory+"/summary";

    gSystem->mkdir(outputDirectory.c_str(),true);
    gSystem->mkdir(perBarDirectory.c_str(),true);
    gSystem->mkdir(summaryDirectory.c_str(),true);

    gRandom->SetSeed(randomSeed);

    std::unique_ptr<TFile> inputFile(TFile::Open(inputTH2File.c_str(),"READ"));
    if(!inputFile || inputFile->IsZombie())
    {
        std::cerr<<"[ERROR] Cannot open input ROOT file: "<<inputTH2File<<std::endl;
        return;
    }

    std::vector<BarSummary> summaries;

    for(int barID=0;barID<16;++barID)
    {
        int channelIDL=-1,channelIDR=-1;
        if(!GetChannelID(barID,"L",channelIDL) || !GetChannelID(barID,"R",channelIDR)) continue;

        const std::string histogramName = GetHistogramName(barID,threshold);
	TH2F* histogram=dynamic_cast<TH2F*>(inputFile->Get(histogramName.c_str()));

        if(!histogram)
        {
            std::cerr<<"[WARNING] Missing TH2F: "<<histogramName<<std::endl;
            continue;
        }
        if(histogram->Integral()<=0.)
        {
            std::cerr<<"[WARNING] Empty TH2F: "<<histogramName<<std::endl;
            continue;
        }

        TDCCalib calibrationL,calibrationR;
        LinearCorrection correctionL,correctionR;
        T1fineRange rangeL,rangeR;

        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDL,tacID,branch,calibrationL)) continue;
        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDR,tacID,branch,calibrationR)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacID,correctionL)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacID,correctionR)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"L",tacID,rangeL)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"R",tacID,rangeR)) continue;

        DataDrivenToyResults results;
        try
        {
            results=GenerateToy(histogram,calibrationL,calibrationR,correctionL,correctionR,rangeL,rangeR,nPseudoEvents);
        }
        catch(const std::exception& error)
        {
            std::cerr<<"[WARNING] Toy failed for bar "<<barID<<": "<<error.what()<<std::endl;
            continue;
        }

        if(results.eventIndex.empty()) continue;

        std::cout<<"[BAR "<<barID<<"] generated="<<results.eventIndex.size()
                 <<" | aL="<<correctionL.scale<<" aR="<<correctionR.scale
                 <<" | bL="<<correctionL.offset<<" bR="<<correctionR.offset<<std::endl;

        const std::string thisBarDirectory=Form("%s/bar%02d_TAC%02d",perBarDirectory.c_str(),barID,tacID);
        if(makePerBarPlots) gSystem->mkdir(thisBarDirectory.c_str(),true);

        if(makePerBarPlots)
        {
            SaveInputTH2(histogram,thisBarDirectory+Form("/input_t1fineR_vs_t1fineL_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
            SaveDeltaTHistograms(results,thisBarDirectory+Form("/deltaTLR_base_vs_linear_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
            SaveBiasHistogram(results,thisBarDirectory+Form("/linearMinusBase_bias_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
            SaveDeltaTVsT1fineL(results,thisBarDirectory+Form("/deltaTLR_vs_t1fineL_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
            SaveBiasVsQBaseL(results,thisBarDirectory+Form("/linearMinusBase_bias_vs_qT1BaseL_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID);
        }

        const BarSummary summary=SaveAnalyticBiasClosure(results,
            thisBarDirectory+Form("/analytic_bias_closure_bar%02d_TAC%02d.pdf",barID,tacID),barID,tacID,makePerBarPlots);

        summaries.push_back(summary);

        std::cout<<"         mean base="<<summary.meanBasePs
                 <<" ps, mean corrected="<<summary.meanCorrPs
                 <<" ps, mean bias="<<summary.meanBiasPs<<" ps"<<std::endl;
    }

    SaveMeanBiasVsBar(summaries,
                      summaryDirectory+Form("/mean_linearMinusBase_bias_vs_barID_th%02d_TAC%02d.pdf",threshold,tacID),tacID);

    SaveClosureSlopeVsBar(summaries,
                          summaryDirectory+Form("/analyticBiasSlope_vs_barID_th%02d_TAC%02d.pdf",threshold,tacID),tacID);

    std::cout<<"\n[OK] Data-driven same-coarse toy saved in:\n"<<outputDirectory<<std::endl;
}
