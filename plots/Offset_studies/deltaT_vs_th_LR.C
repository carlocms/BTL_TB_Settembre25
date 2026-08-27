#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TGraphErrors.h>
#include <TString.h>
#include <vector>
#include <iostream>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

void deltaT_vs_th_LR()
{
    setTDRStyle();

    //--------------------------------------
    // INPUT FILE
    //--------------------------------------
    TFile* f = TFile::Open(
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/with_moreDataClass_channelID/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root");

    if(!f || f->IsZombie())
    {
        std::cout << "File not found!" << std::endl;
        return;
    }

    //--------------------------------------
    // CONFIG
    //--------------------------------------
    std::vector<int> thVals = {7,8,9,10,11,12,13,18,25,32};
    std::vector<int> bars = {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15};

    int nBars = bars.size();
    int nTh   = thVals.size();
     
    TString outDir = "./PKU_AA_config83/";
    //--------------------------------------
    // STORAGE: graphs per bar
    //--------------------------------------
    std::vector<TGraphErrors*> gL;
    std::vector<TGraphErrors*> gR;

    //--------------------------------------
    // COLORS / MARKERS
    //--------------------------------------

    std::vector<int> colors = {
	    kBlack,
            kRed+1,
            kRed-4,
            kBlue+1,
            kBlue-7,
            kGreen+2,
            kGreen-6,
            kMagenta+1,
            kMagenta-7,
            kOrange+7,
            kOrange-3,
            kCyan+2,
            kCyan-6,
            kViolet+2,
            kGray+2,
            kGray+1
    };

    std::vector<int> markers = {
    20, 21, 22, 23, 24, 25, 26, 27,
    28, 29, 30, 33, 34, 47, 43, 45
    };
    //--------------------------------------
    // LOOP OVER BARS
    //--------------------------------------
    for(int ib=0; ib<nBars; ib++)
    {
        int bar = bars[ib];
	int idx = ib % colors.size();

        auto grL = new TGraphErrors(nTh);
        auto grR = new TGraphErrors(nTh);

        grL->SetLineColor(colors[idx]);
        grR->SetLineColor(colors[idx]);

        grL->SetMarkerColor(colors[idx]);
        grR->SetMarkerColor(colors[idx]);
 
        grL->SetMarkerStyle(markers[idx]);
        grR->SetMarkerStyle(markers[idx]);

        grL->SetLineWidth(2);
        grR->SetLineWidth(2);
        //--------------------------------------
        // LOOP OVER TH
        //--------------------------------------
        for(int it=0; it<nTh; it++)
        {
            int th = thVals[it];

            TString nameL = Form("f_h1_deltaT_tL_tAveRefCor_bar%02d_Vov3.00_th%02d_energyBin01_gaus",bar, th);
            TString nameR = Form("f_h1_deltaT_tR_tAveRefCor_bar%02d_Vov3.00_th%02d_energyBin01_gaus",bar, th);

            TF1* fL = (TF1*)f->Get(nameL);
            TF1* fR = (TF1*)f->Get(nameR);

            if(fL)
            {
                double mean = fL->GetParameter(1);
                double sigma = fL->GetParameter(2);

                grL->SetPoint(it, th, mean);
                grL->SetPointError(it, 0, sigma);
            }

            if(fR)
            {
                double mean = fR->GetParameter(1);
                double sigma = fR->GetParameter(2);

                grR->SetPoint(it, th, mean);
                grR->SetPointError(it, 0, sigma);
            }
        }

        gL.push_back(grL);
        gR.push_back(grR);
    }

    //--------------------------------------
    // CANVAS L
    //--------------------------------------
    TCanvas* cL = new TCanvas("cL","Left channels",1000,700);
    cL->SetGrid();


    gL[0]->SetTitle(";Threshold [ADC];Mean #Delta t [ps]");
    gL[0]->GetYaxis()->SetRangeUser(800, 3000);

    for(int i=0;i<nBars;i++)
    {
        if(i==0) gL[i]->Draw("APL");
        else     gL[i]->Draw("PL SAME");
    }

    TLegend* legL = new TLegend(0.20,0.65,0.7,0.85);
    legL->SetBorderSize(0);
    legL->SetFillStyle(0);
    legL->SetTextFont(42);
    legL->SetNColumns(4);
    legL->SetColumnSeparation(0.3);

    for(int i=0;i<nBars;i++)
    {
        legL->AddEntry(gL[i], Form("Bar %02d", bars[i]), "lp");
    }

    legL->Draw();

    //--------------------------------------
    // CMS STYLE LABEL
    //--------------------------------------
    TLatex latex;
    latex.SetNDC();

    latex.SetTextFont(61);
    latex.SetTextSize(0.05);
    latex.DrawLatex(0.16,0.95,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.04);
    latex.DrawLatex(0.25,0.95,"Preliminary");

    latex.SetTextFont(42);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.63,0.95,"BTL Test Beam");

    // Right: plot info
    latex.SetTextFont(42);
    latex.SetTextSize(0.032);
    latex.SetTextAlign(31);
    latex.DrawLatex(0.72,0.88,Form("DUT Module PKU AA (FE4587)| V_{OV}=3.0V | Ch Left"));






    //--------------------------------------
    // CANVAS R
    //--------------------------------------
    TCanvas* cR = new TCanvas("cR","Right channels",1000,700);
    cR->SetGrid();

    gR[0]->SetTitle(";Threshold [ADC];Mean #Delta t [ps]");
    gR[0]->GetYaxis()->SetRangeUser(800, 3000);
    for(int i=0;i<nBars;i++)
    {
        if(i==0) gR[i]->Draw("APL");
        else     gR[i]->Draw("PL SAME");
    }

    TLegend* legR = new TLegend(0.20,0.65,0.7,0.85);
    legR->SetBorderSize(0);
    legR->SetFillStyle(0);
    legR->SetTextFont(42);
    legR->SetNColumns(4);
    legR->SetColumnSeparation(0.3);
    

    for(int i=0;i<nBars;i++)
    {
        legR->AddEntry(gR[i], Form("Bar %02d", bars[i]), "lp");
    }

    legR->Draw();

    //--------------------------------------
    // CMS STYLE LABEL
    //--------------------------------------
    TLatex latex_R;
    latex_R.SetNDC();

    latex_R.SetTextFont(61);
    latex_R.SetTextSize(0.05);
    latex_R.DrawLatex(0.16,0.95,"CMS");

    latex_R.SetTextFont(52);
    latex_R.SetTextSize(0.04);
    latex_R.DrawLatex(0.25,0.95,"Preliminary");

    latex_R.SetTextFont(42);
    latex_R.SetTextSize(0.038);
    latex_R.DrawLatex(0.63,0.95,"BTL Test Beam");

    // Right: plot info
    latex_R.SetTextFont(42);
    latex_R.SetTextSize(0.032);
    latex_R.SetTextAlign(31);
    latex_R.DrawLatex(0.72,0.88,Form("DUT Module PKU AA (FE4587)| V_{OV}=3.0V | Ch Right"));

    




    //--------------------------------------
    // SAVE
    //--------------------------------------
    cL->SaveAs(outDir + Form("deltaT_vs_th_L.pdf"));
    cR->SaveAs(outDir + Form("deltaT_vs_th_R.pdf"));
    f->Close();
}
