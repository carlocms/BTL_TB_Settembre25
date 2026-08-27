#include <fstream>
#include <iostream>
#include <vector>
#include <sstream>

#include <TCanvas.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
#include <TAxis.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"


using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//
// Usage:
//
// .L plot_REF_linearCorrection.C
// plot_REF_linearCorrection(10);
//
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



//======================================================================
// structure of linear correction file
//======================================================================


struct LinearInfo
{
    TString side;

    int tacID;

    double xMin;
    double xMax;

    double scale;
    double offset;
};



//======================================================================
// main function
//======================================================================


void plot_REF_linearCorrection(int threshold)
{


    setTDRStyle();

    gROOT->ForceStyle();
    gStyle->SetOptStat(0);



    //------------------------------------------------------------------
    // input file
    //------------------------------------------------------------------

    TString inputFile = Form(
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/qT1_min_max_REF/REF_t1fine_linearCorrection_th%02d.txt",
    threshold);


    ifstream fin(inputFile.Data());


    if(!fin.is_open())
    {
        cout << "Cannot open file: "
             << inputFile
             << endl;

        return;
    }



    //------------------------------------------------------------------
    // read linear parameters
    //------------------------------------------------------------------


    vector<LinearInfo> linearParams;


    string line;


    while(getline(fin,line))
    {

        if(line.empty())
            continue;


        if(line[0]=='#')
            continue;



        LinearInfo p;

        string side;


        stringstream ss(line);



        ss >> side
           >> p.tacID
           >> p.xMin
           >> p.xMax
           >> p.scale
           >> p.offset;



        p.side = side;



        linearParams.push_back(p);

    }


    fin.close();



    cout << "Loaded "
         << linearParams.size()
         << " linear corrections"
         << endl;



    //------------------------------------------------------------------
    // output directory
    //------------------------------------------------------------------


    TString outDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/qT1_ranges_REF_linear/";

    gSystem->mkdir(outDir,kTRUE);
    //------------------------------------------------------------------
    // loop over sides
    //------------------------------------------------------------------

    for(auto side : {TString("L"), TString("R")})
    {


        //------------------------------------------------------------------
        // graphs
        //------------------------------------------------------------------

        TGraph* grMin = new TGraph();
        TGraph* grMax = new TGraph();


        TGraph* grResMin = new TGraph();
        TGraph* grResMax = new TGraph();



        int pMin = 0;
        int pMax = 0;

        int pResMin = 0;
        int pResMax = 0;



        //------------------------------------------------------------------
        // fill graphs
        //------------------------------------------------------------------

        for(const auto& p : linearParams)
        {

            if(p.side != side)
                continue;



            //--------------------------------------------------------------
            // apply linear transformation
            //--------------------------------------------------------------

            double qMin_corr =
                p.scale*p.xMin + p.offset;


            double qMax_corr =
                p.scale*p.xMax + p.offset;



            //--------------------------------------------------------------
            // absolute values
            //--------------------------------------------------------------

            grMin->SetPoint(pMin,
                            p.tacID,
                            qMin_corr);


            grMax->SetPoint(pMax,
                            p.tacID,
                            qMax_corr);


            pMin++;
            pMax++;



            //--------------------------------------------------------------
            // residuals
            //--------------------------------------------------------------

            double resMin =
                qMin_corr - 0.5;


            double resMax =
                qMax_corr - 1.5;



            grResMin->SetPoint(pResMin,
                               p.tacID,
                               resMin);


            grResMax->SetPoint(pResMax,
                               p.tacID,
                               resMax);


            pResMin++;
            pResMax++;


        }



        cout << "Side "
             << side
             << " : "
             << grMin->GetN()
             << " points"
             << endl;



        //------------------------------------------------------------------
        // style absolute plots
        //------------------------------------------------------------------


        grMin->SetMarkerStyle(20);
        grMin->SetMarkerSize(1.3);
        grMin->SetMarkerColor(kBlue+1);
        grMin->SetLineColor(kBlue+1);
        grMin->SetLineWidth(2);



        grMax->SetMarkerStyle(21);
        grMax->SetMarkerSize(1.3);
        grMax->SetMarkerColor(kRed+1);
        grMax->SetLineColor(kRed+1);
        grMax->SetLineWidth(2);



        //------------------------------------------------------------------
        // style residual plots
        //------------------------------------------------------------------


        grResMin->SetMarkerStyle(20);
        grResMin->SetMarkerSize(1.3);
        grResMin->SetMarkerColor(kBlue+1);
        grResMin->SetLineColor(kBlue+1);
        grResMin->SetLineWidth(2);



        grResMax->SetMarkerStyle(21);
        grResMax->SetMarkerSize(1.3);
        grResMax->SetMarkerColor(kRed+1);
        grResMax->SetLineColor(kRed+1);
        grResMax->SetLineWidth(2);
        //------------------------------------------------------------------
        // compute mean and RMS of residuals
        //------------------------------------------------------------------

        double meanResMin = 0.;
        double rmsResMin  = 0.;

        double meanResMax = 0.;
        double rmsResMax  = 0.;



        for(int i=0;i<grResMin->GetN();i++)
        {
            double x,y;
            grResMin->GetPoint(i,x,y);

            meanResMin += y;
        }


        if(grResMin->GetN()>0)
            meanResMin /= grResMin->GetN();



        for(int i=0;i<grResMin->GetN();i++)
        {
            double x,y;
            grResMin->GetPoint(i,x,y);

            rmsResMin += (y-meanResMin)*(y-meanResMin);
        }


        if(grResMin->GetN()>0)
            rmsResMin = sqrt(rmsResMin/grResMin->GetN());





        for(int i=0;i<grResMax->GetN();i++)
        {
            double x,y;
            grResMax->GetPoint(i,x,y);

            meanResMax += y;
        }


        if(grResMax->GetN()>0)
            meanResMax /= grResMax->GetN();




        for(int i=0;i<grResMax->GetN();i++)
        {
            double x,y;
            grResMax->GetPoint(i,x,y);

            rmsResMax += (y-meanResMax)*(y-meanResMax);
        }


        if(grResMax->GetN()>0)
            rmsResMax = sqrt(rmsResMax/grResMax->GetN());



        //------------------------------------------------------------------
        // canvas with two pads
        //------------------------------------------------------------------


        TCanvas* c =
        new TCanvas(Form("c_REF_%s_th%d",
                         side.Data(),
                         threshold),
                    "",
                    800,
                    800);



        double split = 0.30;



        TPad* pad1 =
        new TPad("pad1","",
                 0,
                 split,
                 1,
                 1);



        TPad* pad2 =
        new TPad("pad2","",
                 0,
                 0,
                 1,
                 split);



        pad1->SetBottomMargin(0.03);
        pad1->SetTopMargin(0.08);
        pad1->SetLeftMargin(0.14);
        pad1->SetRightMargin(0.05);


        pad2->SetTopMargin(0.02);
        pad2->SetBottomMargin(0.35);
        pad2->SetLeftMargin(0.14);
        pad2->SetRightMargin(0.05);



        pad1->Draw();
        pad2->Draw();



        //------------------------------------------------------------------
        // upper pad: corrected qT1 range
        //------------------------------------------------------------------

        pad1->cd();


        grMin->SetTitle("");

        grMin->GetXaxis()->SetLimits(-0.5,7.5);
        grMin->GetXaxis()->SetNdivisions(8,0,0);


        grMin->GetYaxis()->SetTitle("qT1 + t0 after linear correction");


        grMin->GetYaxis()->SetRangeUser(0.4,1.6);


        grMin->GetYaxis()->SetTitleSize(0.055);
        grMin->GetYaxis()->SetLabelSize(0.045);



        grMin->Draw("APL");
        grMax->Draw("PL SAME");



        TLine* line05 =
        new TLine(-0.5,0.5,7.5,0.5);


        line05->SetLineStyle(2);
        line05->SetLineWidth(2);
        line05->SetLineColor(kGray+2);
        line05->Draw();



        TLine* line15 =
        new TLine(-0.5,1.5,7.5,1.5);


        line15->SetLineStyle(2);
        line15->SetLineWidth(2);
        line15->SetLineColor(kGray+2);
        line15->Draw();





        //------------------------------------------------------------------
        // legend upper plot
        //------------------------------------------------------------------

        TLegend* leg =
        new TLegend(0.18,0.65,0.55,0.86);


        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.032);



        leg->AddEntry(grMin,
        Form("qT1 Min (#mu=%.4f RMS=%.4f)",
             0.5+meanResMin,
             rmsResMin),
        "pl");



        leg->AddEntry(grMax,
        Form("qT1 Max (#mu=%.4f RMS=%.4f)",
             1.5+meanResMax,
             rmsResMax),
        "pl");



        leg->Draw();




        //------------------------------------------------------------------
        // lower pad: residuals
        //------------------------------------------------------------------


        pad2->cd();



        grResMin->SetTitle("");

        grResMin->GetXaxis()->SetTitle("TAC ID");
        grResMin->GetXaxis()->SetLimits(-0.5,7.5);
        grResMin->GetXaxis()->SetNdivisions(8,0,0);



        grResMin->GetYaxis()->SetTitle("Residual");


        grResMin->GetYaxis()->SetRangeUser(-0.03,0.03);



        grResMin->GetXaxis()->SetTitleSize(0.13);
        grResMin->GetXaxis()->SetLabelSize(0.085);


        grResMin->GetYaxis()->SetTitleSize(0.12);
        grResMin->GetYaxis()->SetLabelSize(0.06);



        grResMin->Draw("APL");
        grResMax->Draw("PL SAME");



        TLine* zero =
        new TLine(-0.5,0,7.5,0);


        zero->SetLineStyle(2);
        zero->SetLineWidth(2);
        zero->SetLineColor(kGray+2);
        zero->Draw();




        //------------------------------------------------------------------
        // CMS labels
        //------------------------------------------------------------------


        pad1->cd();


        TLatex latex;

        latex.SetNDC();


        latex.SetTextFont(61);
        latex.SetTextSize(0.05);
        latex.DrawLatex(0.14,0.93,"CMS");



        latex.SetTextFont(52);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.23,0.93,"Preliminary");



        latex.SetTextFont(42);
        latex.SetTextSize(0.038);

        latex.DrawLatex(0.70,0.93,
                        "BTL Test Beam");



        latex.SetTextSize(0.035);

        latex.DrawLatex(0.18,0.86,
                        Form("REF module - Side %s - threshold %d",
                             side.Data(),
                             threshold));




        //------------------------------------------------------------------
        // save
        //------------------------------------------------------------------


        TString outName =
        Form("%s/REF_linearCorrection_th%d_%s.pdf",
             outDir.Data(),
             threshold,
             side.Data());


        c->SaveAs(outName);



        //------------------------------------------------------------------
        // cleanup
        //------------------------------------------------------------------

        delete leg;
        delete line05;
        delete line15;
        delete zero;

        delete grMin;
        delete grMax;
        delete grResMin;
        delete grResMax;

        delete pad1;
        delete pad2;
        delete c;



    } // end side loop



    cout << "All plots produced." << endl;


}
