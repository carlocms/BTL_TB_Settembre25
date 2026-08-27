#include <fstream>
#include <iostream>
#include <vector>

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
#include <map>
#include <utility>
#include <sstream>
#include <TPad.h>
#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//
// Usage:
//
// .L plot_qT1_ranges.C
// plot_qT1_ranges();
//
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

struct LinearInfo
{
    int bar;
    TString side;
    int tac;
    double t0;
    double xMin;
    double xMax;
    double scale;
    double offset;
};

//#########################################################################################################
//#########################################################################################################

void plot_qT1_ranges()
{

    setTDRStyle();

    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    //----------------------------------------------------------------------
    // output directory
    //----------------------------------------------------------------------

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_pres/linear/qT1_ranges_DUT_v2_linear/";
    gSystem->mkdir(outDir,kTRUE);


    //------------------------------------------------------------------
    // open txt file linear transformation
    //------------------------------------------------------------------

    vector<LinearInfo> linearParams;
    ifstream finLinear("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT/DUT_t1fine_linearCorrection_th10.txt");

    if(!finLinear.is_open())
    {
        cout<<"Cannot open linear parameter file"<<endl;
        return;
    }

    string line_linear;

    while(getline(finLinear,line_linear))
    {
        if(line_linear.empty()) continue;
        if(line_linear[0]=='#') continue;

        LinearInfo p;
        string side;
        stringstream ss(line_linear);

        ss >> p.bar
           >> side
           >> p.tac
	   >> p.t0
           >> p.xMin
           >> p.xMax
           >> p.scale
           >> p.offset;

           p.side = TString(side);
           linearParams.push_back(p);
    }


    finLinear.close();
    cout<<"Loaded " <<linearParams.size()<<" linear corrections" <<endl;
    



    //----------------------------------------------------------------------
    // loop on TAC ID
    //----------------------------------------------------------------------

    for(int tac=0; tac<8; ++tac)
    {

        for(auto side : {TString("L"),TString("R")})
        {

            //--------------------------------------------------------------
            // graphs
            //--------------------------------------------------------------

            TGraph* grMin = new TGraph();
            TGraph* grMax = new TGraph();
            int pMin = 0;
            int pMax = 0;
            TGraph* grRange = new TGraph();
	    int pRange = 0;
            //--------------------------------------------------------------
            // fill graphs
            //--------------------------------------------------------------
for(const auto& p : linearParams)
{
    if(p.tac!=tac) continue;
    if(p.side!=side) continue;

    double ymin = p.scale*p.xMin + p.offset;
    double ymax = p.scale*p.xMax + p.offset;

    double deltaMin =  ymin - 0.5;
    double deltaMax = ymax -1.5;

    grMin->SetPoint(pMin,p.bar,deltaMin);
    ++pMin;

    grMax->SetPoint(pMax,p.bar,deltaMax);
    ++pMax;

    double deltaRange = deltaMax - deltaMin;

    grRange->SetPoint(pRange,p.bar,deltaRange);
    ++pRange;
}
            //--------------------------------------------------------------
            // Style
            //--------------------------------------------------------------

            grMin->SetMarkerStyle(20);
            grMin->SetMarkerSize(1.2);
            grMin->SetMarkerColor(kBlue+1);
            grMin->SetLineColor(kBlue+1);
            grMin->SetLineWidth(2);
 
            grMax->SetMarkerStyle(21);
            grMax->SetMarkerSize(1.2);
            grMax->SetMarkerColor(kRed+1);
            grMax->SetLineColor(kRed+1);
            grMax->SetLineWidth(2);

            //--------------------------------------------------------------
            // Canvas
            //--------------------------------------------------------------

            TCanvas* c = new TCanvas(Form("c_TAC%d_%s",tac,side.Data()),"",800,800);

            double split = 0.28;
	    TPad* pad1 = new TPad("pad1","",0,split,1,1);
	    TPad* pad2 = new TPad("pad2","",0,0,1,split);

            pad1->SetTopMargin(0.08);
            pad1->SetBottomMargin(0.03);

            pad2->SetTopMargin(0.006);
            pad2->SetBottomMargin(0.35);

            pad1->SetLeftMargin(0.14);
            pad2->SetLeftMargin(0.14);

            pad1->SetRightMargin(0.05);
            pad2->SetRightMargin(0.05);

            pad1->Draw();
            pad2->Draw();

            //--------------------------------------------------------------
            // Axis
            //--------------------------------------------------------------

	    pad1->cd();

            grMin->SetTitle("");
            grMin->GetYaxis()->SetTitle("Calibration residual");
            grMin->GetXaxis()->SetLimits(-0.5,15.5);
            grMin->GetXaxis()->SetNdivisions(16,0,0);
            grMin->GetYaxis()->SetRangeUser(-0.02,0.02);
	    grMin->GetXaxis()->SetLabelOffset(999);
            grMin->GetXaxis()->SetTitleOffset(999);
            grMin->GetYaxis()->SetTitleSize(0.055);
            grMin->GetYaxis()->SetLabelSize(0.045);
            grMin->GetYaxis()->SetTitleOffset(1.2);

            //--------------------------------------------------------------
            // Draw
            //--------------------------------------------------------------

            grMin->Draw("APL");
            grMax->Draw("PL SAME");

            //--------------------------------------------------------------
            // Mean and RMS
            //--------------------------------------------------------------
	    
	    double meanMin = 0;
            double rmsMin  = 0;
	    double meanMax = 0;
	    double rmsMax  = 0;

           for(int i=0; i<grMin->GetN(); ++i)
           {
               double x,y;
               grMin->GetPoint(i,x,y);
	       meanMin += y;
	   }

	   if(grMin->GetN()>0)
	   {
               meanMin /= grMin->GetN();
	   }

	   for(int i=0; i<grMin->GetN(); ++i)
           {
               double x,y;
	       grMin->GetPoint(i,x,y);
	       rmsMin += (y-meanMin)*(y-meanMin);
	   }

           if(grMin->GetN()>0)
           {
               rmsMin = sqrt(rmsMin/grMin->GetN());
	   }

           for(int i=0; i<grMax->GetN(); ++i)
           {
               double x,y;
               grMax->GetPoint(i,x,y);
               meanMax += y;
	   }

           if(grMax->GetN()>0)
           {
               meanMax /= grMax->GetN();
	   }

           for(int i=0; i<grMax->GetN(); ++i)
           {
               double x,y;
               grMax->GetPoint(i,x,y);
               rmsMax += (y-meanMax)*(y-meanMax);
	   }

           if(grMax->GetN()>0)
           {
               rmsMax = sqrt(rmsMax/grMax->GetN());
	   }




            //--------------------------------------------------------------
            // Legend
            //--------------------------------------------------------------

            TLegend* leg = new TLegend(0.18,0.72,0.42,0.87);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.035);

	    leg->AddEntry(grMin,Form("(qT1)_{Min} - 0.5 (#mu = %.4f, RMS = %.4f)",meanMin,rmsMin),"pl");
            leg->AddEntry(grMax,Form("(qT1)_{Max} - 1.5 (#mu = %.4f, RMS = %.4f)",meanMax,rmsMax),"pl");
	    leg->Draw();

             //--------------------------------------------------------------
            // Header labels
            //--------------------------------------------------------------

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
            latex.DrawLatex(0.775,0.93,"BTL Test Beam");

            //--------------------------------------------------------------
            // TAC ID information
            //--------------------------------------------------------------

            latex.SetTextFont(42);
            latex.SetTextSize(0.035);
            latex.DrawLatex(0.18,0.88,Form("DUT module - TAC ID = %d - Side %s",tac,side.Data()));

	    grRange->SetMarkerStyle(20);
            grRange->SetMarkerSize(1.2);
            grRange->SetMarkerColor(kBlack);
            grRange->SetLineColor(kBlack);
            grRange->SetLineWidth(2);
            pad2->cd();

            grRange->SetTitle("");
            grRange->GetXaxis()->SetTitle("Bar ID");
	    grRange->GetXaxis()->SetLimits(-0.5,15.5);
	    grRange->GetXaxis()->SetNdivisions(16,0,0);


 	    grRange->GetYaxis()->SetTitle("Difference");
            grRange->GetYaxis()->SetRangeUser(-0.023,0.023);
            grRange->GetXaxis()->SetTitleSize(0.13);
	    grRange->GetXaxis()->SetTitleOffset(1.0);
	    grRange->GetYaxis()->SetTitleSize(0.12);
	    grRange->GetYaxis()->SetTitleOffset(0.6);
	    grRange->GetXaxis()->SetLabelSize(0.085);
	    grRange->GetYaxis()->SetLabelSize(0.05);
	    grRange->GetXaxis()->SetNdivisions(16,0,0);
          

            grRange->Draw("APL");

            TLine* zero = new TLine(-0.5,0,15.5,0);

            zero->SetLineStyle(2);
            zero->SetLineWidth(2);
            zero->Draw();



            //--------------------------------------------------------------
            // Save
            //--------------------------------------------------------------

            TString outName =Form("%s/qT1_ranges_TAC%d_%s.pdf",outDir.Data(),tac,side.Data());
            c->SaveAs(outName);

            //--------------------------------------------------------------
            // cleanup
            //--------------------------------------------------------------

            delete leg;
           // delete line05;
           // delete line15;
            delete grMin;
            delete grMax;
	    delete grRange;
            delete zero;
	    delete c;

        } // end side loop

    } // end TAC loop

    cout << "All plots produced." << endl;

}
