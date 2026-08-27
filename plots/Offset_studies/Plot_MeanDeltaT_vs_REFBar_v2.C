#include <iostream>
#include <map>
#include <vector>

#include "TFile.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TStyle.h"

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

void Plot_MeanDeltaT_vs_REFBar(int vth = 10)
{
    //--------------------------------------
    // CMS Style
    //--------------------------------------
    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    //--------------------------------------
    // Directories
    //--------------------------------------
    TString baseDir =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/";
    TString outDir = "./PKU_AA_config83/";
    //--------------------------------------
    // REF bars
    //--------------------------------------
    std::vector<int> refBars = {4,5,6,7,8,9,10,11};

    //--------------------------------------
    // Graph container
    //--------------------------------------
    std::map<int, TGraphErrors*> graphs;

    for(int i=0; i<16; i++)
        graphs[i] = new TGraphErrors();

    //--------------------------------------
    // Colors
    //--------------------------------------
    int colors[] =
    {
        kRed+1, kBlue+1, kGreen+2, kMagenta+1,
        kCyan+2, kOrange+7, kBlack, kViolet+2,
        kAzure+1, kPink+6, kTeal+2, kSpring+5,
        kGray+2, kYellow+2, kBlue+3, kRed+3
    };

    //--------------------------------------
    // Loop over REF bars
    //--------------------------------------
    for(int refBar : refBars)
    {
        TString fileName = Form(
            "%s/RefBar%02d/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
            baseDir.Data(),
            refBar
        );

        TFile* f = TFile::Open(fileName);

        if(!f || f->IsZombie())
        {
            std::cout << "Cannot open " << fileName << std::endl;
            continue;
        }

        std::cout << "Reading " << fileName << std::endl;

        //--------------------------------------
        // Loop on DUT bars
        //--------------------------------------
        for(int bar=0; bar<16; bar++)
        {
            TString fitName = Form(
                "f_h1_deltaT_tL_tR_bar%02d_Vov3.00_th%02d_energyBin01_gaus",
                bar, vth
            );

            TF1* fit = (TF1*)f->Get(fitName);

            if(!fit) continue;

            double mean  = fit->GetParameter(1);
            double sigma = fit->GetParameter(2);

            int ip = graphs[bar]->GetN();

            graphs[bar]->SetPoint(ip, refBar, mean);
            graphs[bar]->SetPointError(ip, 0., sigma);
        }

        f->Close();
    }

    //--------------------------------------
    // Canvas
    //--------------------------------------
    TCanvas* c = new TCanvas("c","Mean DeltaT vs REF bar",1200,800);
    c->SetGrid();
    c->SetTickx();
    c->SetTicky();

    bool first = true;

    //--------------------------------------
    // Draw graphs
    //--------------------------------------
    for(int bar=0; bar<16; bar++)
    {
        auto g = graphs[bar];

        g->SetMarkerStyle(20);
        g->SetMarkerSize(1.1);
        g->SetMarkerColor(colors[bar]);
        g->SetLineColor(colors[bar]);
        g->SetLineWidth(2);

        if(first)
        {
            g->SetTitle(";REF bar;Mean #Delta t (L-R) [ps]");

            g->GetXaxis()->SetLimits(3,12);
            g->GetXaxis()->SetNdivisions(9,0,0,kFALSE);

            g->GetYaxis()->SetRangeUser(-1000,2000);

            g->GetXaxis()->SetTitleSize(0.05);
            g->GetYaxis()->SetTitleSize(0.05);

            g->GetXaxis()->SetLabelSize(0.04);
            g->GetYaxis()->SetLabelSize(0.04);

            g->GetYaxis()->SetTitleOffset(1.1);

            g->Draw("APL");
            first = false;
        }
        else
        {
            g->Draw("PL SAME");
        }
    }

    //--------------------------------------
    // Legend
    //--------------------------------------
    TLegend* leg = new TLegend(0.4,0.6,0.7,0.9);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.025);
    leg->SetNColumns(2);

    for(int bar=0; bar<16; bar++)
    {
        leg->AddEntry(graphs[bar], Form("DUT bar %d", bar), "lp");
    }

    leg->Draw();

    //--------------------------------------
    // CMS Labels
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

    //--------------------------------------
    // Save
    //--------------------------------------
    c->SaveAs(outDir + Form("MeanDeltaT_vs_REFBar_th%d.pdf", vth));
}
