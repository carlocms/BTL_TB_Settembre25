#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TString.h>
#include <TStyle.h>
#include <vector>
#include <map>
#include <iostream>

void deltaT_vs_th_perBar()
{
    gStyle->SetOptStat(0);

    //--------------------------------------
    // INPUT FILE
    //--------------------------------------
    TFile* f = TFile::Open(
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
        "PKU_AA_83/refCharacterization/with_moreDataClass_channelID/"
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root"
    );

    if(!f || f->IsZombie())
    {
        std::cout << "Error opening file" << std::endl;
        return;
    }

    //--------------------------------------
    // CONFIG
    //--------------------------------------
    std::vector<int> thList = {7,8,9,10,11,12,13,18,25,32};
    int barMin = 3;
    int barMax = 18;

    //--------------------------------------
    // STORAGE: one graph per bar
    //--------------------------------------
    std::map<int, TGraphErrors*> grMap;

    int colors[] = {kRed+1, kBlue+1, kGreen+2, kMagenta+1, kOrange+7,
                    kCyan+2, kViolet+2, kGray+2};

    int markerStyle[] = {20,21,22,23,29,33,34,47};

    //--------------------------------------
    // CREATE GRAPHS
    //--------------------------------------
    for(int bar = barMin; bar <= barMax; bar++)
    {
        TGraphErrors* gr = new TGraphErrors();
        gr->SetName(Form("gr_bar%d", bar));

        gr->SetLineColor(colors[(bar-barMin)%8]);
        gr->SetMarkerColor(colors[(bar-barMin)%8]);
        gr->SetMarkerStyle(markerStyle[(bar-barMin)%8]);
        gr->SetLineWidth(2);
        gr->SetMarkerSize(1.1);

        grMap[bar] = gr;
    }

    //--------------------------------------
    // LOOP TH
    //--------------------------------------
    for(size_t iTh = 0; iTh < thList.size(); iTh++)
    {
        int th = thList[iTh];

        for(int bar = barMin; bar <= barMax; bar++)
        {
            TString name = Form(
                "f_h1_deltaT_tL_tAveRefCor_bar%02d_Vov3.00_th%02d_energyBin01_gaus",
                bar, th
            );

            TF1* fit = (TF1*)f->Get(name);

            if(!fit)
            {
                std::cout << "Missing: " << name << std::endl;
                continue;
            }

            double mean = fit->GetParameter(1);
            double sigma = fit->GetParameter(2);

            int idx = grMap[bar]->GetN();

            grMap[bar]->SetPoint(idx, th, mean);
            grMap[bar]->SetPointError(idx, 0.0, sigma);
        }
    }

    //--------------------------------------
    // CANVAS
    //--------------------------------------
    TCanvas* c = new TCanvas("c","deltaT vs threshold",1200,800);
    c->SetGrid();

    bool first = true;

    TLegend* leg = new TLegend(0.65,0.15,0.88,0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.03);

    //--------------------------------------
    // DRAW ALL GRAPHS
    //--------------------------------------
    for(int bar = barMin; bar <= barMax; bar++)
    {
        TGraphErrors* gr = grMap[bar];

        gr->SetTitle(";Threshold (th);Mean #Delta t [ps]");

        if(first)
        {
            gr->Draw("APL");
            first = false;
        }
        else
        {
            gr->Draw("PL SAME");
        }

        leg->AddEntry(gr, Form("Bar %02d", bar), "lp");
    }

    leg->Draw();

    //--------------------------------------
    // CMS STYLE (optional)
    //--------------------------------------
    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(61);
    latex.SetTextSize(0.045);
    latex.DrawLatex(0.12,0.92,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.035);
    latex.DrawLatex(0.20,0.92,"Preliminary");

    latex.SetTextFont(42);
    latex.SetTextSize(0.035);
    latex.DrawLatex(0.65,0.92,"BTL Test Beam");

    //--------------------------------------
    // SAVE
    //--------------------------------------
    c->SaveAs("deltaT_vs_threshold_allBars.pdf");

    f->Close();
}
