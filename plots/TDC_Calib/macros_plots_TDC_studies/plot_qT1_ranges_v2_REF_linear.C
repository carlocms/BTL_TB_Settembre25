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
    TString side;

    int tacID;

    double xMin;
    double xMax;

    double scale;
    double offset;
};




void plot_qT1_ranges(int threshold = 10)
{

    setTDRStyle();

    gROOT->ForceStyle();
    gStyle->SetOptStat(0);


    //------------------------------------------------------------------
    // input file
    //------------------------------------------------------------------

    TString inputFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/qT1_min_max_REF/REF_t1fine_linearCorrection_th%02d.txt",threshold);

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cout << "Cannot open file: " << inputFile << endl;
        return;
    }

    //------------------------------------------------------------------
    // read linear parameters
    //------------------------------------------------------------------

    vector<LinearInfo> linearParams;

    string line;

    while(getline(fin,line))
    {

        if(line.empty()) continue;

        if(line[0]=='#') continue;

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

    cout << "Loaded " << linearParams.size() << " linear corrections" << endl;



    //------------------------------------------------------------------
    // output directory
    //------------------------------------------------------------------

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_pres/REF/qT1_ranges_REF_linear_v2/";
    gSystem->mkdir(outDir,kTRUE);

    

    //------------------------------------------------------------------
    // loop over sides
    //------------------------------------------------------------------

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

            if(p.side != side)
                continue;

            double qMin_corr = p.scale*p.xMin + p.offset;
            double qMax_corr = p.scale*p.xMax + p.offset;
            double Delta_Min = 0.5 - qMin_corr;
            double Delta_Max = 1.5 - qMax_corr;
   	    
                grMin->SetPoint(pMin,p.tacID,Delta_Min);
		pMin++;

		grMax->SetPoint(pMax,p.tacID,Delta_Max);
		pMax++;
 
		double deltaRange = Delta_Max - Delta_Min;
		grRange->SetPoint(pRange,p.tacID,deltaRange);
		pRange++;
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

            TCanvas* c = new TCanvas(Form("c_%s",side.Data()),"",800,800);
            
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
            //grMin->GetXaxis()->SetTitle("Bar ID");
            grMin->GetYaxis()->SetTitle("Calibration residual");
            grMin->GetXaxis()->SetLimits(-0.5,7.5);
            grMin->GetXaxis()->SetNdivisions(8,0,0);
            // stesso range per tutti i TAC
            grMin->GetYaxis()->SetRangeUser(-0.16,0.2);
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
            // Reference lines
            //--------------------------------------------------------------

            TLine* line05 = new TLine(-0.5,0.5,7.5,0.5);
            line05->SetLineStyle(2);
            line05->SetLineWidth(2);
            line05->SetLineColor(kGray+2);
            line05->Draw();

            TLine* line15 = new TLine(-0.5,1.5,7.5,1.5);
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

            TLegend* leg = new TLegend(0.18,0.72,0.42,0.87);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.035);

            //leg->AddEntry(grMin,"qT1 Min","pl");
            //leg->AddEntry(grMax,"qT1 Max","pl");
	    leg->AddEntry(grMin,Form("0.5 - [qT1]_{Min} (#mu = %.4f, RMS = %.4f)",meanMin,rmsMin),"pl");
            leg->AddEntry(grMax,Form("1.5 - [qT1]_{Max} (#mu = %.4f, RMS = %.4f)",meanMax,rmsMax),"pl");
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
            latex.DrawLatex(0.18,0.88,Form("REF module - Bar 7 - Side %s",side.Data()));


	    grRange->SetMarkerStyle(20);
            grRange->SetMarkerSize(1.2);
            grRange->SetMarkerColor(kBlack);
            grRange->SetLineColor(kBlack);
            grRange->SetLineWidth(2);
            pad2->cd();

            grRange->SetTitle("");
            grRange->GetXaxis()->SetTitle("TAC ID");
	    grRange->GetXaxis()->SetLimits(-0.5,7.5);
	    grRange->GetXaxis()->SetNdivisions(8,0,0);


 	    grRange->GetYaxis()->SetTitle("Difference");
            grRange->GetYaxis()->SetRangeUser(-0.033,0.033);
            grRange->GetXaxis()->SetTitleSize(0.13);
	    grRange->GetXaxis()->SetTitleOffset(1.0);
	    grRange->GetYaxis()->SetTitleSize(0.12);
	    grRange->GetYaxis()->SetTitleOffset(0.6);
	    grRange->GetXaxis()->SetLabelSize(0.085);
	    grRange->GetYaxis()->SetLabelSize(0.05);
	    grRange->GetXaxis()->SetNdivisions(16,0,0);
          

            grRange->Draw("APL");

            TLine* zero = new TLine(-0.5,0,7.5,0);

            zero->SetLineStyle(2);
            zero->SetLineWidth(2);
            zero->Draw();



            //--------------------------------------------------------------
            // Save
            //--------------------------------------------------------------
        
	    TString outName =Form("%s/REF_linearCorrection_th%d_%s.pdf",outDir.Data(),threshold,side.Data());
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


    cout << "All plots produced." << endl;

}
