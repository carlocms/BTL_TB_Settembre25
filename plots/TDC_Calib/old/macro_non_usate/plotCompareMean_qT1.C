#include <iostream>
#include <vector>

#include <TFile.h>
#include <TF1.h>
#include <TKey.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TGraphErrors.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TString.h>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//
// Usage:
//
// .L plotCompareSelections.C
// plotCompareSelections();
//
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



TF1* GetGaussianFit(TFile* file,int barID,TString side)
{

    TString objName = Form("f_h1_Delta_qT1_%s_bar%02d_Vov3.00_th10_energyBin01_gaus",side.Data(),barID);
    TF1* f = (TF1*) file->Get(objName);

    if(f==nullptr)
        std::cout << "[WARNING] Missing " << objName << std::endl;

    return f;
}




void plotCompareMean_qT1()
{

    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);


    //------------------------------------------------------------------
    // input files
    //------------------------------------------------------------------

    TString inputDir =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
    "PKU_AA_83/refCharacterization/with_moreDataClass_channelID/";


    TFile* fileSel1 =
        TFile::Open(inputDir+
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_selection1.root");


    TFile* fileSel2 =
        TFile::Open(inputDir+
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_selection2.root");


    if(fileSel1==nullptr || fileSel1->IsZombie())
    {
        std::cout << "Cannot open Selection1 file." << std::endl;
        return;
    }


    if(fileSel2==nullptr || fileSel2->IsZombie())
    {
        std::cout << "Cannot open Selection2 file." << std::endl;
        return;
    }



    //------------------------------------------------------------------
    // output directory
    //------------------------------------------------------------------

    TString outDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/"
    "SelectionComparison/";

    gSystem->mkdir(outDir,kTRUE);




    //------------------------------------------------------------------
    // graphs
    //------------------------------------------------------------------

    TGraphErrors* grSel1_L = new TGraphErrors();
    TGraphErrors* grSel1_R = new TGraphErrors();

    TGraphErrors* grSel2_L = new TGraphErrors();
    TGraphErrors* grSel2_R = new TGraphErrors();



    //------------------------------------------------------------------
    // fill graphs
    //------------------------------------------------------------------

    int pointL1 = 0;
    int pointR1 = 0;

    int pointL2 = 0;
    int pointR2 = 0;



    for(int bar=0; bar<16; ++bar)
    {

        //----------------------------------------------------------
        // Selection 1 - Left
        //----------------------------------------------------------

        TF1* f = GetGaussianFit(fileSel1,bar,"L");

        if(f)
        {
            double mean  = f->GetParameter(1);
            double sigma = f->GetParameter(2);

            grSel1_L->SetPoint(pointL1,
                               bar,
                               mean);

            grSel1_L->SetPointError(pointL1,
                                    0,
                                    sigma);

            pointL1++;
        }



        //----------------------------------------------------------
        // Selection 1 - Right
        //----------------------------------------------------------

        f = GetGaussianFit(fileSel1,bar,"R");

        if(f)
        {
            double mean  = f->GetParameter(1);
            double sigma = f->GetParameter(2);

            grSel1_R->SetPoint(pointR1,
                               bar,
                               mean);

            grSel1_R->SetPointError(pointR1,
                                    0,
                                    sigma);

            pointR1++;
        }



        //----------------------------------------------------------
        // Selection 2 - Left
        //----------------------------------------------------------

        f = GetGaussianFit(fileSel2,bar,"L");

        if(f)
        {
            double mean  = f->GetParameter(1);
            double sigma = f->GetParameter(2);

            grSel2_L->SetPoint(pointL2,
                               bar,
                               mean);

            grSel2_L->SetPointError(pointL2,
                                    0,
                                    sigma);

            pointL2++;
        }



        //----------------------------------------------------------
        // Selection 2 - Right
        //----------------------------------------------------------

        f = GetGaussianFit(fileSel2,bar,"R");

        if(f)
        {
            double mean  = f->GetParameter(1);
            double sigma = f->GetParameter(2);

            grSel2_R->SetPoint(pointR2,
                               bar,
                               mean);

            grSel2_R->SetPointError(pointR2,
                                    0,
                                    sigma);

            pointR2++;
        }

    }


    //==========================
    // CONTINUA NELLA PARTE 2
    //==========================
    //------------------------------------------------------------------
    // Style
    //------------------------------------------------------------------

    grSel1_L->SetMarkerStyle(20);
    grSel1_L->SetMarkerSize(1.2);
    grSel1_L->SetMarkerColor(kBlue+1);
    grSel1_L->SetLineColor(kBlue+1);
    grSel1_L->SetLineWidth(2);

    grSel2_L->SetMarkerStyle(21);
    grSel2_L->SetMarkerSize(1.2);
    grSel2_L->SetMarkerColor(kRed+1);
    grSel2_L->SetLineColor(kRed+1);
    grSel2_L->SetLineWidth(2);


    grSel1_R->SetMarkerStyle(20);
    grSel1_R->SetMarkerSize(1.2);
    grSel1_R->SetMarkerColor(kBlue+1);
    grSel1_R->SetLineColor(kBlue+1);
    grSel1_R->SetLineWidth(2);

    grSel2_R->SetMarkerStyle(21);
    grSel2_R->SetMarkerSize(1.2);
    grSel2_R->SetMarkerColor(kRed+1);
    grSel2_R->SetLineColor(kRed+1);
    grSel2_R->SetLineWidth(2);



    //------------------------------------------------------------------
    // determine common y range
    //------------------------------------------------------------------

    auto FindYRange = [](TGraphErrors* g1,
                         TGraphErrors* g2,
                         double& ymin,
                         double& ymax)
    {

        ymin =  1.e9;
        ymax = -1.e9;

        for(auto g : {g1,g2})
        {
            for(int i=0;i<g->GetN();++i)
            {
                double x,y;
                g->GetPoint(i,x,y);

                double ey = g->GetErrorY(i);

                if(y-ey<ymin) ymin = y-ey;
                if(y+ey>ymax) ymax = y+ey;
            }
        }

        double margin = 0.15*(ymax-ymin);

        ymin -= margin;
        ymax += margin;
    };



    //------------------------------------------------------------------
    // Legend
    //------------------------------------------------------------------

    TLegend* leg = new TLegend(0.20,0.78,0.45,0.90);

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.035);

    leg->AddEntry(grSel1_L,"Events w/o TCoarse difference","pl");
    leg->AddEntry(grSel2_L,"Events w/ TCoarse difference (REF,DUT)","pl");



    //////////////////////////////////////////////////////////////////////
    // LEFT
    //////////////////////////////////////////////////////////////////////

    double yminL,ymaxL;

    FindYRange(grSel1_L,
               grSel2_L,
               yminL,
               ymaxL);


    TCanvas* cL =
        new TCanvas("cLeft","Left",800,600);

    cL->SetGridx();
    cL->SetGridy();


    grSel1_L->SetTitle("");

    grSel1_L->GetXaxis()->SetTitle("Bar ID");
    grSel1_L->GetYaxis()->SetTitle("Gaussian mean");
    grSel1_L->GetXaxis()->SetLimits(-0.5,15.5);
    grSel1_L->GetYaxis()->SetRangeUser(-0.5,1.5);
    grSel1_L->Draw("APL");
    grSel2_L->Draw("PL SAME");
    leg->Draw();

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
    latex.DrawLatex(0.62,0.95,"BTL Test Beam");


    cL->SaveAs(Form("%s/MeanComparison_Left.pdf",outDir.Data()));



    //////////////////////////////////////////////////////////////////////
    // RIGHT
    //////////////////////////////////////////////////////////////////////

    double yminR,ymaxR;

    FindYRange(grSel1_R,grSel2_R,yminR,ymaxR);

    TCanvas* cR = new TCanvas("cRight","Right",800,600);
    cR->SetGridx();
    cR->SetGridy();
    grSel1_R->SetTitle("");
    grSel1_R->GetXaxis()->SetTitle("Bar ID");
    grSel1_R->GetYaxis()->SetTitle("Gaussian mean");
    grSel1_R->GetXaxis()->SetLimits(-0.5,15.5);
    grSel1_R->GetYaxis()->SetRangeUser(-0.5,1.5);
    grSel1_R->Draw("APL");
    grSel2_R->Draw("PL SAME");

    leg->Draw();


    latex.SetTextFont(61);
    latex.SetTextSize(0.05);
    latex.DrawLatex(0.16,0.95,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.25,0.95,"Preliminary");

    latex.SetTextFont(42);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.62,0.95,"BTL Test Beam");

    cR->SaveAs(Form("%s/MeanComparison_Right.pdf",outDir.Data()));



    //------------------------------------------------------------------
    // clean-up
    //------------------------------------------------------------------

    delete cL;
    delete cR;
    delete leg;

    fileSel1->Close();
    fileSel2->Close();

    delete fileSel1;
    delete fileSel2;

}

