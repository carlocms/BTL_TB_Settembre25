#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TH1F.h>
#include <TStyle.h>
#include <iostream>
#include <vector>
#include <cmath>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

//For use the macro: 
// -- (1) root -l
// -- (2) gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
// -- (3) .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
// -- (4) .L plotDeltaTvsBar.C
// -- (5) plotDeltaTvsBar()
//f_h1_deltaT_tL_tR_bar00_Vov3.00_th07_energyBin01_gaus



void plotDeltaTvsBar(int threshold)
{
    setTDRStyle();
    gStyle->SetOptStat(0);

    TString fileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/with_moreDataClass_channelID/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    TFile* f = TFile::Open(fileName);
    if(!f || f->IsZombie())
    {
        std::cout << "Cannot open file\n";
        return;
    }

    const int th = threshold;
    const int barMin = 0;
    const int barMax = 15;

    std::vector<double> xL, yL, eyL;
    std::vector<double> xR, yR, eyR;

    TString outDir = "./PKU_AA_config83/";

    //--------------------------------------
    // LOOP ON BARS
    //--------------------------------------
    for(int bar=barMin; bar<=barMax; bar++)
    {
        TString nameL = Form("f_h1_deltaT_tL_tR_bar%02d_Vov3.00_th%02d_energyBin01_gaus",bar, th);
        TF1* fitL = (TF1*)f->Get(nameL);

        if(fitL)
        {
            xL.push_back(bar);
            yL.push_back(fitL->GetParameter(1));
            eyL.push_back(fitL->GetParameter(2));
	    std::cout << " fitL exist -- y: " << fitL->GetParameter(1) << " ey: " << fitL->GetParameter(2) << std::endl;
        }

    }

    //--------------------------------------
    // CREATE GRAPHS
    //--------------------------------------
    TGraphErrors* grL = new TGraphErrors(xL.size());

    for(size_t i=0; i<xL.size(); i++)
    {
        grL->SetPoint(i, xL[i], yL[i]);
        grL->SetPointError(i, 0, eyL[i]);
    }

    grL->SetMarkerStyle(20);
    grL->SetMarkerColor(kRed+1);
    grL->SetLineColor(kRed+1);
    grL->SetLineWidth(2);

    //--------------------------------------
    // GLOBAL STATISTICS
    //--------------------------------------
    auto computeMeanRMS = [](const std::vector<double>& v)
    {
        double mean=0;
        for(auto x : v) mean += x;
        mean /= v.size();

        double rms=0;
        for(auto x : v) rms += (x-mean)*(x-mean);
        rms = std::sqrt(rms/v.size());

        return std::make_pair(mean,rms);
    };

    auto statL = computeMeanRMS(yL);

    double meanGlobal = 0.5 * (statL.first);
    double rmsGlobal = std::sqrt(0.5*(statL.second*statL.second));

    //--------------------------------------
    // CANVAS
    //--------------------------------------
    TCanvas* c = new TCanvas("c","",1000,700);
    grL->SetTitle(";Bar index;Mean #Delta t [ps]");

    grL->Draw("APL");
    grL->GetXaxis()->SetLimits(barMin - 1, barMax + 1);
    grL->GetYaxis()->SetRangeUser(meanGlobal - 5*rmsGlobal,meanGlobal + 5*rmsGlobal);

    grL->GetXaxis()->SetNdivisions(17, 0, 0, kFALSE);
    //--------------------------------------
    // LEGEND
    //--------------------------------------
    TLegend* leg = new TLegend(0.40,0.71,0.55,0.84);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(62);
    leg->SetTextSize(0.03);
    leg->SetEntrySeparation(0.05);
 
    TString labelL = Form("L ch | #mu %.2f ps, RMS %.2f ps", statL.first, statL.second);

    leg->AddEntry(grL, labelL, "lp");

    leg->Draw();
    c->SetGridx();
    c->SetGridy();

    //--------------------------------------
    // CMS LABEL
    //--------------------------------------
    TLatex latex;
    latex.SetNDC();

    latex.SetTextFont(61);
    latex.SetTextSize(0.05);
    latex.DrawLatex(0.16,0.95,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.25,0.95,"Preliminary");

    latex.SetTextFont(42);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.63,0.95,"BTL Test Beam");

    // Right: plot info
    latex.SetTextFont(42);
    latex.SetTextSize(0.032);
    latex.SetTextAlign(31);
    latex.DrawLatex(0.78,0.88,Form("DUT Module PKU AA (FE4587)| V_{OV}=3.0V | th=%d DAC", th));

    
    // SAVE PLOT AS PDF:
    //TString outName = Form("deltaT_vs_bar_th_%02d.pdf", th);
    c->SaveAs(outDir + Form("deltaT_LR_vs_bar_th_%02d.pdf", th));

    f->Close();
}

