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

/*
bool GetLinearParameters(const vector<LinearInfo>& params,
                         int bar,
                         TString side,
                         int tac,
                         double& scale,
                         double& offset)
{
    for(const auto& p : params)
    {
        if(p.bar==bar &&
           p.side==side &&
           p.tac==tac)
        {
            scale  = p.scale;
            offset = p.offset;

            return true;
        }
    }

    cout << "[WARNING] No linear correction found for "
         << bar << " "
         << side
         << " TAC "
         << tac
         << endl;


    scale  = 1.;
    offset = 0.;

    return false;
}

*/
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

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_pres/linear/qT1_ranges_linear_DUT_v1/";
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

            //--------------------------------------------------------------
            // fill graphs
            //--------------------------------------------------------------

	    for(const auto& p : linearParams)
	    {
                if(p.tac!=tac) continue;
                if(p.side!=side) continue;

                double ymin = p.scale*p.xMin + p.offset;
                double ymax = p.scale*p.xMax + p.offset;

                grMin->SetPoint(pMin,p.bar,ymin);
                pMin++;

                grMax->SetPoint(pMax,p.bar,ymax);
                pMax++;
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

            TCanvas* c =new TCanvas(Form("c_TAC%d_%s",tac,side.Data()),"",800,650);
            c->SetGridx();
            c->SetGridy();

            //--------------------------------------------------------------
            // Axis
            //--------------------------------------------------------------

            grMin->SetTitle("");
            grMin->GetXaxis()->SetTitle("Bar ID");
            grMin->GetYaxis()->SetTitle("qT1");
            grMin->GetXaxis()->SetLimits(-0.5,15.5);
            grMin->GetXaxis()->SetNdivisions(16,0,0);
            // stesso range per tutti i TAC
            grMin->GetYaxis()->SetRangeUser(0.,2.0);

            //--------------------------------------------------------------
            // Draw
            //--------------------------------------------------------------

            grMin->Draw("APL");
            grMax->Draw("PL SAME");

            //--------------------------------------------------------------
            // Reference lines
            //--------------------------------------------------------------

            TLine* line05 = new TLine(-0.5,0.5,15.5,0.5);
            line05->SetLineStyle(2);
            line05->SetLineWidth(2);
            line05->SetLineColor(kGray+2);
            line05->Draw();

            TLine* line15 = new TLine(-0.5,1.5,15.5,1.5);
            line15->SetLineStyle(2);
            line15->SetLineWidth(2);
            line15->SetLineColor(kGray+2);
            line15->Draw();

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

            TLegend* leg = new TLegend(0.18,0.74,0.42,0.89);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.035);

            //leg->AddEntry(grMin,"(qT1)_{Min}","pl");
            //leg->AddEntry(grMax,"(qT1)_{Max}","pl");
	    leg->AddEntry(grMin,Form("(qT1)_{Min} (#mu = %.4f, RMS = %.4f)",meanMin,rmsMin),"pl");
            leg->AddEntry(grMax,Form("(qT1)_{Max} (#mu = %.4f, RMS = %.4f)",meanMax,rmsMax),"pl");
	    //leg->AddEntry((TObject*)0,Form("offset = %.4f",offset),"");
	    leg->Draw();

             //--------------------------------------------------------------
            // Header labels
            //--------------------------------------------------------------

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
            latex.DrawLatex(0.60,0.95,"BTL Test Beam");

            //--------------------------------------------------------------
            // TAC ID information
            //--------------------------------------------------------------

            latex.SetTextFont(42);
            latex.SetTextSize(0.035);
            latex.DrawLatex(0.18,0.88,Form("DUT module - TAC ID = %d - Side %s",tac,side.Data()));

            //--------------------------------------------------------------
            // Save
            //--------------------------------------------------------------

            TString outName =Form("%s/qT1_ranges_TAC%d_%s.pdf",outDir.Data(),tac,side.Data());
            c->SaveAs(outName);

            //--------------------------------------------------------------
            // cleanup
            //--------------------------------------------------------------

            delete leg;
            delete line05;
            delete line15;
            delete grMin;
            delete grMax;
            delete c;

        } // end side loop

    } // end TAC loop


    cout << "All plots produced." << endl;

}
