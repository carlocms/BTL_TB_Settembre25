#include <iostream>
#include <vector>
#include <cmath>

#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TGraphErrors.h>
#include <TLine.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TString.h>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"


using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//
// Usage:
//
// .L plotCompareMean_qT1_difference.C
// plotCompareMean_qT1_difference();
//
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



TF1* GetGaussianFit(TFile* file,int barID,TString side)
{

    TString objName =Form("f_h1_Delta_qT1_%s_bar%02d_Vov3.00_th10_energyBin01_gaus",side.Data(),barID);

    TF1* f = (TF1*)file->Get(objName);

    if(!f)
        cout << "[WARNING] Missing " << objName << endl;

    return f;
}



void plotCompareMean_qT1_difference()
{

    setTDRStyle();

    gROOT->ForceStyle();
    gStyle->SetOptStat(0);



    //------------------------------------------------------------------
    // Input files
    //------------------------------------------------------------------

    TString inputDir = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/with_moreDataClass_channelID/";
    TFile* fileSel1 =TFile::Open(inputDir+"moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_selection1.root");
    TFile* fileSel2 = TFile::Open(inputDir+"moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_selection2.root");


    if(!fileSel1 || fileSel1->IsZombie())
    {
        cout << "Cannot open Selection1 file" << endl;
        return;
    }


    if(!fileSel2 || fileSel2->IsZombie())
    {
        cout << "Cannot open Selection2 file" << endl;
        return;
    }

    //------------------------------------------------------------------
    // Output directory
    //------------------------------------------------------------------

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/SelectionComparison_with_difference/";

    gSystem->mkdir(outDir,kTRUE);


    //------------------------------------------------------------------
    // Graphs
    //------------------------------------------------------------------

    TGraphErrors* grSel1_L = new TGraphErrors();
    TGraphErrors* grSel1_R = new TGraphErrors();

    TGraphErrors* grSel2_L = new TGraphErrors();
    TGraphErrors* grSel2_R = new TGraphErrors();

    TGraphErrors* grDiff_L = new TGraphErrors();
    TGraphErrors* grDiff_R = new TGraphErrors();


    int pointL1 = 0;
    int pointR1 = 0;

    int pointL2 = 0;
    int pointR2 = 0;

    int pointDL = 0;
    int pointDR = 0;


    //------------------------------------------------------------------
    // Loop over bars
    //------------------------------------------------------------------

    for(int bar=0; bar<16; ++bar)
    {

        double meanSel1_L = 0;
        double sigmaSel1_L = 0;
	double meanErrSel1_L = 0;

        double meanSel1_R = 0;
        double sigmaSel1_R = 0;
	double meanErrSel1_R = 0;


        double meanSel2_L = 0;
        double sigmaSel2_L = 0;
	double meanErrSel2_L = 0;

        double meanSel2_R = 0;
        double sigmaSel2_R = 0;
	double meanErrSel2_R = 0;


        bool okSel1_L=false;
        bool okSel1_R=false;

        bool okSel2_L=false;
        bool okSel2_R=false;


        //--------------------------------------------------------------
        // Selection 1 - Left
        //--------------------------------------------------------------

        TF1* f = GetGaussianFit(fileSel1,bar,"L");

        if(f)
        {
            meanSel1_L  = f->GetParameter(1);
            sigmaSel1_L = f->GetParameter(2);
	    meanErrSel1_L = f->GetParError(1);
            grSel1_L->SetPoint(pointL1,bar,-meanSel1_L);
            //grSel1_L->SetPointError(pointL1,0,sigmaSel1_L);
            grSel1_L->SetPointError(pointL1,0,meanErrSel1_L);
	    pointL1++;
            okSel1_L=true;
        }


        //--------------------------------------------------------------
        // Selection 1 - Right
        //--------------------------------------------------------------

        f = GetGaussianFit(fileSel1,bar,"R");

        if(f)
        {
            meanSel1_R  = f->GetParameter(1);
            sigmaSel1_R = f->GetParameter(2);
	    meanErrSel1_R = f->GetParError(1);
            grSel1_R->SetPoint(pointR1,bar,-meanSel1_R);
            //grSel1_R->SetPointError(pointR1,0,sigmaSel1_R);
            grSel1_R->SetPointError(pointR1,0,meanErrSel1_R);
	    pointR1++;
            okSel1_R=true;
        }


        //--------------------------------------------------------------
        // Selection 2 - Left
        //--------------------------------------------------------------

        f = GetGaussianFit(fileSel2,bar,"L");

        if(f)
        {

            meanSel2_L  = f->GetParameter(1);
            sigmaSel2_L = f->GetParameter(2);
	    meanErrSel2_L = f->GetParError(1);
            grSel2_L->SetPoint(pointL2,bar,1-meanSel2_L);
            //grSel2_L->SetPointError(pointL2,0,sigmaSel2_L);
	    grSel2_L->SetPointError(pointL2,0,meanErrSel2_L);
            pointL2++;
            okSel2_L=true;
        }


        //--------------------------------------------------------------
        // Selection 2 - Right
        //--------------------------------------------------------------

        f = GetGaussianFit(fileSel2,bar,"R");

        if(f)
        {

            meanSel2_R  = f->GetParameter(1);
            sigmaSel2_R = f->GetParameter(2);
	    meanErrSel2_R = f->GetParError(1);
            grSel2_R->SetPoint(pointR2,bar,1-meanSel2_R);
            //grSel2_R->SetPointError(pointR2,0,sigmaSel2_R);
            grSel2_R->SetPointError(pointR2,0,meanErrSel2_R);
	    pointR2++;
            okSel2_R=true;
        }




        //--------------------------------------------------------------
        // Difference graphs
        //--------------------------------------------------------------


        // Left:
        // (1-meanSel2) - (-meanSel1)

        if(okSel1_L && okSel2_L)
        {
            double diff = (1-meanSel2_L)-(-meanSel1_L);
            //double err = sqrt(sigmaSel1_L*sigmaSel1_L +sigmaSel2_L*sigmaSel2_L);
            double err = sqrt(meanErrSel1_L*meanErrSel1_L + meanErrSel2_L*meanErrSel2_L);
	    grDiff_L->SetPoint(pointDL,bar,diff);
            grDiff_L->SetPointError(pointDL,0,err);
            pointDL++;

        }



        // Right

        if(okSel1_R && okSel2_R)
        {
            double diff =(1-meanSel2_R)-(-meanSel1_R);
            //double err =sqrt(sigmaSel1_R*sigmaSel1_R +sigmaSel2_R*sigmaSel2_R);
            double err = sqrt(meanErrSel1_R*meanErrSel1_R + meanErrSel2_R*meanErrSel2_R);
	    grDiff_R->SetPoint(pointDR,bar,diff);
            grDiff_R->SetPointError(pointDR,0,err);
            pointDR++;
        }

    }


    //------------------------------------------------------------------
    // Style
    //------------------------------------------------------------------

    auto SetGraphStyle = [](TGraphErrors* g,int marker,int color)
    {
        g->SetMarkerStyle(marker);
        g->SetMarkerSize(1.1);
        g->SetMarkerColor(color);
        g->SetLineColor(color);
        g->SetLineWidth(2);
    };


    SetGraphStyle(grSel1_L,20,kBlue+1);
    SetGraphStyle(grSel2_L,21,kRed+1);

    SetGraphStyle(grSel1_R,20,kBlue+1);
    SetGraphStyle(grSel2_R,21,kRed+1);

    SetGraphStyle(grDiff_L,20,kBlack);
    SetGraphStyle(grDiff_R,20,kBlack);


    //------------------------------------------------------------------
    // Y range function
    //------------------------------------------------------------------

    auto FindYRange =[](TGraphErrors* g1,TGraphErrors* g2,double& ymin,double& ymax)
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

                ymin = std::min(ymin,y-ey);
                ymax = std::max(ymax,y+ey);
            }
        }

        double margin = 0.15*(ymax-ymin);
        ymin -= margin;
        ymax += margin;
    };



    auto FindYRangeSingle =[](TGraphErrors* g,double& ymin,double& ymax)
    {

        ymin =  1.e9;
        ymax = -1.e9;

        for(int i=0;i<g->GetN();++i)
        {

            double x,y;
            g->GetPoint(i,x,y);
            double ey = g->GetErrorY(i);

            ymin = std::min(ymin,y-ey);
            ymax = std::max(ymax,y+ey);
        }

        double margin = 0.15*(ymax-ymin);
        ymin -= margin;
        ymax += margin;
    };


    //------------------------------------------------------------------
    // Legend
    //------------------------------------------------------------------

    TLegend* leg = new TLegend(0.18,0.76,0.48,0.90);

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.030);
    leg->AddEntry(grSel1_L,"Events w/o TCoarse difference","pl");
    leg->AddEntry(grSel2_L,"Events w/ TCoarse difference (REF,DUT)","pl");


    //////////////////////////////////////////////////////////////////////
    // LEFT SIDE
    //////////////////////////////////////////////////////////////////////

    double yminL,ymaxL;

    FindYRange(grSel1_L,
               grSel2_L,
               yminL,
               ymaxL);



    double yminDL,ymaxDL;

    FindYRangeSingle(grDiff_L,
                     yminDL,
                     ymaxDL);



    TCanvas* cL =
    new TCanvas("cLeft_difference",
                "Left",
                800,
                800);



    TPad* padTopL =
    new TPad("padTopL","",
             0,0.32,1,1);


    TPad* padBotL =
    new TPad("padBotL","",
             0,0,1,0.32);



    padTopL->SetBottomMargin(0.02);

    padBotL->SetTopMargin(0.02);
    padBotL->SetBottomMargin(0.30);



    padTopL->Draw();
    padBotL->Draw();


    //-----------------------------
    // top plot
    //-----------------------------

    padTopL->cd();


    grSel1_L->SetTitle("");
    grSel1_L->GetXaxis()->SetLimits(-0.5,15.5);
    grSel1_L->GetYaxis()->SetRangeUser(yminL,ymaxL);
    grSel1_L->GetYaxis()->SetTitle("Gaussian mean");
    grSel1_L->GetXaxis()->SetNdivisions(16,0,0);


    // hide x labels

    grSel1_L->GetXaxis()->SetLabelSize(0);
    grSel1_L->GetXaxis()->SetTitleSize(0);

    grSel1_L->Draw("APL");
    grSel2_L->Draw("PL SAME");


    leg->Draw();


    TLatex latex_L;
    latex_L.SetNDC();
    latex_L.SetTextFont(61);
    latex_L.SetTextSize(0.05);
    latex_L.DrawLatex(0.16,0.95,"CMS");

    latex_L.SetTextFont(52);
    latex_L.SetTextSize(0.038);
    latex_L.DrawLatex(0.25,0.95,"Preliminary");

    latex_L.SetTextFont(42);
    latex_L.SetTextSize(0.038);
    latex_L.DrawLatex(0.63,0.95,"BTL Test Beam");

    //-----------------------------
    // bottom difference
    //-----------------------------

    padBotL->cd();


    grDiff_L->SetTitle("");

    grDiff_L->GetXaxis()->SetLimits(-0.5,15.5);
    grDiff_L->GetXaxis()->SetTitle("Bar ID");
    grDiff_L->GetYaxis()->SetTitle("Difference");
    grDiff_L->GetYaxis()->SetRangeUser(yminDL,ymaxDL);
    grDiff_L->GetXaxis()->SetTitleSize(0.12);
    grDiff_L->GetXaxis()->SetTitleOffset(1.0);
    grDiff_L->GetYaxis()->SetTitleSize(0.12);
    grDiff_L->GetYaxis()->SetTitleOffset(0.6);
    grDiff_L->GetXaxis()->SetLabelSize(0.085);
    grDiff_L->GetYaxis()->SetLabelSize(0.05);
    grDiff_L->GetXaxis()->SetNdivisions(16,0,0);

    grDiff_L->Draw("APL");

    TLine* zeroL = new TLine(-0.5,0,15.5,0);
    zeroL->SetLineStyle(2);
    zeroL->Draw();

    cL->SaveAs(Form("%s/Comparison_Left_difference.pdf",outDir.Data()));




    //////////////////////////////////////////////////////////////////////
    // RIGHT SIDE
    //////////////////////////////////////////////////////////////////////


    double yminR,ymaxR;
    FindYRange(grSel1_R,grSel2_R,yminR,ymaxR);

    double yminDR,ymaxDR;
    FindYRangeSingle(grDiff_R,yminDR,ymaxDR);

    TCanvas* cR = new TCanvas("cRight_difference","Right",800,800);
    TPad* padTopR = new TPad("padTopR","",0,0.32,1,1);
    TPad* padBotR = new TPad("padBotR","",0,0,1,0.32);

    padTopR->SetBottomMargin(0.02);

    padBotR->SetTopMargin(0.02);
    padBotR->SetBottomMargin(0.30);

    padTopR->Draw();
    padBotR->Draw();

    //-----------------------------
    // top
    //-----------------------------

    padTopR->cd();

    grSel1_R->SetTitle("");
    grSel1_R->GetXaxis()->SetLimits(-0.5,15.5);
    grSel1_R->GetYaxis()->SetRangeUser(yminR,ymaxR);
    grSel1_R->GetYaxis()->SetTitle("Gaussian mean");
    grSel1_R->GetXaxis()->SetLabelSize(0);
    grSel1_R->GetXaxis()->SetTitleSize(0);
    grSel1_R->GetXaxis()->SetNdivisions(16,0,0);
    grSel1_R->Draw("APL");
    grSel2_R->Draw("PL SAME");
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
    latex.DrawLatex(0.63,0.95,"BTL Test Beam");

    //-----------------------------
    // bottom difference
    //-----------------------------

    padBotR->cd();

    grDiff_R->SetTitle("");
    grDiff_R->GetXaxis()->SetLimits(-0.5,15.5);
    grDiff_R->GetXaxis()->SetTitle("Bar ID");
    grDiff_R->GetYaxis()->SetTitle("Difference");
    grDiff_R->GetYaxis()->SetRangeUser(yminDR,ymaxDR);
    grDiff_R->GetXaxis()->SetTitleSize(0.12);
    grDiff_R->GetXaxis()->SetTitleOffset(1.0);
    grDiff_R->GetYaxis()->SetTitleSize(0.12);
    grDiff_R->GetYaxis()->SetTitleOffset(0.6);
    grDiff_R->GetXaxis()->SetLabelSize(0.085);
    grDiff_R->GetYaxis()->SetLabelSize(0.05);
    grDiff_R->GetXaxis()->SetNdivisions(16,0,0);
    grDiff_R->Draw("APL");

    TLine* zeroR = new TLine(-0.5,0,15.5,0);
    zeroR->SetLineStyle(2);
    zeroR->Draw();

    cR->SaveAs(Form("%s/Comparison_Right_difference.pdf",outDir.Data()));


    //------------------------------------------------------------------
    // cleanup
    //------------------------------------------------------------------

    delete cL;
    delete cR;

    delete leg;

    fileSel1->Close();
    fileSel2->Close();

    delete fileSel1;
    delete fileSel2;

}
