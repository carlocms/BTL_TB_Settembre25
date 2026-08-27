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


struct RangeInfo
{
    int bar;
    TString side;
    int tacID;

    double t1fineMin;
    double t1fineMax;

    double qMin;
    double qMax;
};

struct TDCCalib
{
    int portID;
    int slaveID;
    int chipID;
    int channelID;
    int tacID;
    int branch;

    double t0;
};

bool GetBarInfo(int channelID, int& barID, std::string& side)
{
    static std::map<int,std::pair<int,std::string>> channelMap =
    {
        {4,{ 0,"L"}}, {29,{ 0,"R"}},
        {1,{ 1,"L"}}, {25,{ 1,"R"}},
        {0,{ 2,"L"}}, {24,{ 2,"R"}},
        {3,{ 3,"L"}}, {30,{ 3,"R"}},
        {2,{ 4,"L"}}, {31,{ 4,"R"}},
        {6,{ 5,"L"}}, {28,{ 5,"R"}},
        {7,{ 6,"L"}}, {27,{ 6,"R"}},
        {9,{ 7,"L"}}, {22,{ 7,"R"}},
        {5,{ 8,"L"}}, {26,{ 8,"R"}},
        {11,{ 9,"L"}}, {21,{ 9,"R"}},
        {8,{10,"L"}}, {23,{10,"R"}},
        {12,{11,"L"}}, {20,{11,"R"}},
        {10,{12,"L"}}, {19,{12,"R"}},
        {14,{13,"L"}}, {18,{13,"R"}},
        {15,{14,"L"}}, {16,{14,"R"}},
        {13,{15,"L"}}, {17,{15,"R"}}    
    };

    auto it = channelMap.find(channelID);

    if(it == channelMap.end())
        return false;

    barID = it->second.first;
    side  = it->second.second;

    return true;
}

double GetT0(const std::vector<TDCCalib>& calib,
             int bar,
             TString side,
             int tac)
{
    for(const auto& c : calib)
    {
        int b = -1;
        std::string s;

        if(!GetBarInfo(c.channelID,b,s))
            continue;

        if(b==bar &&
           side==s &&
           tac==c.tacID)
        {
            return c.t0;
        }
    }

    std::cout << "[WARNING] No t0 found for bar "
              << bar
              << " side "
              << side
              << " TAC "
              << tac
              << std::endl;

    return 0.;
}


void plot_qT1_ranges()
{

    setTDRStyle();

    gROOT->ForceStyle();
    gStyle->SetOptStat(0);


    //----------------------------------------------------------------------
    // input file
    //----------------------------------------------------------------------

    TString inputFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_ranges_th10.txt";

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cout << "Cannot open file:" << endl;
        cout << inputFile << endl;
        return;
    }

    //----------------------------------------------------------------------
    // output directory
    //----------------------------------------------------------------------

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/qT1_ranges_v2_scale/";
    gSystem->mkdir(outDir,kTRUE);

//---------------------------------------------------------------------
// output file with offsets
//---------------------------------------------------------------------

TString offsetFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_offsets_th10.txt";

ofstream fout(offsetFile.Data());

fout << "# bar\tside\ttacID"
     << "\tdeltaMin"
     << "\tdeltaMax"
     << "\toffset"
     << endl;

    //----------------------------------------------------------------------
    // read file
    //----------------------------------------------------------------------

    vector<RangeInfo> ranges;
    string line;
    while(getline(fin,line))
    {

        if(line.empty()) continue;
        if(line[0]=='#') continue;

        string side;
        RangeInfo r;
        std::stringstream ss(line);

        ss >> r.bar
           >> side
           >> r.tacID
           >> r.t1fineMin
           >> r.t1fineMax
           >> r.qMin
           >> r.qMax;

        r.side = side;
        ranges.push_back(r);
    }

    fin.close();
    cout << "Loaded "<< ranges.size()<< " entries"<< endl;

    //----------------------------------------------------------------------
    // read file calibration csv
    //----------------------------------------------------------------------
    

std::string calibFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

ifstream finCalib(calibFile);

std::vector<TDCCalib> calibrations;

//std::string line;

while(getline(finCalib,line))
{
    if(line.empty()) continue;
    if(line[0]=='#') continue;

    std::stringstream ss(line);

    TDCCalib c;

    double dummy1,dummy2,dummy3,dummy4;

    ss >> c.portID
       >> c.slaveID
       >> c.chipID
       >> c.channelID
       >> c.tacID
       >> c.branch
       >> c.t0
       >> dummy1
       >> dummy2
       >> dummy3
       >> dummy4;

    if(c.branch!=1) continue;
    if(c.chipID!=7) continue;

    calibrations.push_back(c);
}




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

            TGraph* grRange = new TGraph();
            int pRange = 0;
            TGraph* grResidual = new TGraph();
	    int pResidual = 0;
            //--------------------------------------------------------------
            // fill graphs
            //--------------------------------------------------------------

            for(const auto& r : ranges)
            {
                if(r.tacID!=tac) continue;
                if(r.side!=side) continue;
		double t0 = GetT0(calibrations,r.bar,r.side,r.tacID);
		
		double deltaMin = 0.5 -(r.qMin + t0);
                double deltaMax = 1.5 -(r.qMax + t0);
		double range = (r.qMax + t0) - (r.qMin + t0);
		double residual = range -1;
                double offset = 0.5*(deltaMin + deltaMax);

                grRange->SetPoint(pRange,r.bar,range);
		pRange++;

		double deltaRange = deltaMax - deltaMin;
		grResidual->SetPoint(pResidual,r.bar,residual);
		pResidual++;

		fout
                    << r.bar      << "\t"
                    << r.side     << "\t"
                    << r.tacID    << "\t"
                    << deltaMin   << "\t"
                    << deltaMax   << "\t"
                    << offset
                    << endl;
            } 

            //--------------------------------------------------------------
            // Style
            //--------------------------------------------------------------

            grRange->SetMarkerStyle(20);
            grRange->SetMarkerSize(1.2);
            grRange->SetMarkerColor(kBlue+1);
            grRange->SetLineColor(kBlue+1);
            grRange->SetLineWidth(2);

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

            grRange->SetTitle("");
            grRange->GetYaxis()->SetTitle("Measured (qT1 + t0) range");
            grRange->GetXaxis()->SetLimits(-0.5,15.5);
            grRange->GetXaxis()->SetNdivisions(16,0,0);
            grRange->GetYaxis()->SetRangeUser(0.95,1.05);
	    grRange->GetXaxis()->SetLabelOffset(999);
            grRange->GetXaxis()->SetTitleOffset(999);
            grRange->GetYaxis()->SetTitleSize(0.055);
            grRange->GetYaxis()->SetLabelSize(0.045);
            grRange->GetYaxis()->SetTitleOffset(1.2);

            grRange->Draw("APL");

            //--------------------------------------------------------------
            // Reference lines
            //--------------------------------------------------------------

            TLine* line05 = new TLine(-0.5,1,15.5,1);
            line05->SetLineStyle(2);
            line05->SetLineWidth(2);
            line05->SetLineColor(kGray+2);
            line05->Draw();
            
	    //--------------------------------------------------------------
            // Mean and RMS
            //--------------------------------------------------------------
	    
	    double meanMin = 0;
            double rmsMin  = 0;
	    double meanResidual = 0;
	    double rmsResidual  = 0;

           for(int i=0; i<grRange->GetN(); ++i)
           {
               double x,y;
               grRange->GetPoint(i,x,y);
	       meanMin += y;
	   }

	   if(grRange->GetN()>0)
	   {
               meanMin /= grRange->GetN();
	   }

	   for(int i=0; i<grRange->GetN(); ++i)
           {
               double x,y;
	       grRange->GetPoint(i,x,y);
	       rmsMin += (y-meanMin)*(y-meanMin);
	   }

           if(grRange->GetN()>0)
           {
               rmsMin = sqrt(rmsMin/grRange->GetN());
	   }

	   
           for(int i=0; i<grResidual->GetN(); ++i)
           {
               double x,y;
               grResidual->GetPoint(i,x,y);
               meanResidual += y;
	   }

           if(grResidual->GetN()>0)
           {
               meanResidual /= grResidual->GetN();
	   }

           for(int i=0; i<grResidual->GetN(); ++i)
           {
               double x,y;
               grResidual->GetPoint(i,x,y);
               rmsResidual += (y-meanResidual)*(y-meanResidual);
	   }

           if(grResidual->GetN()>0)
           {
               rmsResidual = sqrt(rmsResidual/grResidual->GetN());
	   }




            //--------------------------------------------------------------
            // Legend
            //--------------------------------------------------------------

            TLegend* leg = new TLegend(0.18,0.72,0.42,0.87);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.035);

	    leg->AddEntry(grRange,Form("[qT1 + t0]_{Max} - [qT1 + t0]_{Min} (#mu = %.4f, RMS = %.4f)",meanMin,rmsMin),"pl");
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
            latex.DrawLatex(0.18,0.87,Form("TAC ID = %d - Side %s",tac,side.Data()));


	    grResidual->SetMarkerStyle(20);
            grResidual->SetMarkerSize(1.2);
            grResidual->SetMarkerColor(kBlack);
            grResidual->SetLineColor(kBlack);
            grResidual->SetLineWidth(2);
            pad2->cd();

            grResidual->SetTitle("");
            grResidual->GetXaxis()->SetTitle("Bar ID");
	    grResidual->GetXaxis()->SetLimits(-0.5,15.5);
	    grResidual->GetXaxis()->SetNdivisions(16,0,0);


 	    grResidual->GetYaxis()->SetTitle("residual");
            grResidual->GetYaxis()->SetRangeUser(-0.033,0.033);
            grResidual->GetXaxis()->SetTitleSize(0.13);
	    grResidual->GetXaxis()->SetTitleOffset(1.0);
	    grResidual->GetYaxis()->SetTitleSize(0.13);
	    grResidual->GetYaxis()->SetTitleOffset(0.45);
	    grResidual->GetXaxis()->SetLabelSize(0.085);
	    grResidual->GetYaxis()->SetLabelSize(0.05);
	    grResidual->GetXaxis()->SetNdivisions(16,0,0);
          

            grResidual->Draw("APL");

	    TLatex latex2;
            latex2.SetNDC();
            latex2.SetTextFont(42);
            latex2.SetTextSize(0.07);

            latex2.DrawLatex(0.18,0.85,Form("#Delta [qT1 +t0] -1 (#mu = %.4f, RMS = %.4f)",meanResidual,rmsResidual));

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
            delete line05;
            delete grRange;
            delete c;

        } // end side loop

    } // end TAC loop

fout.close();

cout << "Offset file saved in:" << endl;
cout << offsetFile << endl;
    cout << "All plots produced." << endl;

}
