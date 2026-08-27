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


struct OffsetInfo
{
    int bar;
    TString side;
    int tac;
    double deltaMin;
    double deltaMax;
    double offset;
};


double GetOffset(const std::vector<OffsetInfo>& offsets,
                 int bar,
                 TString side,
                 int tac)
{
    for(const auto& o : offsets)
    {
        if(o.bar==bar &&
           o.side==side &&
           o.tac==tac)
            return o.offset;
    }

    return 0.;
}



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
/*
double GetT0(const std::vector<TDCCalib>& calib,int bar,TString side,int tac)
{
    for(const auto& c : calib)
    {
        int b;
        std::string s;
        GetBarInfo(c.channelID,b,s);

        if(b==bar && side==s && tac==c.tacID)
        {
            return c.t0;
        }
    }

    return 0.;
}

*/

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

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/qT1_ranges_v2_offset/";
    gSystem->mkdir(outDir,kTRUE);

/*    
//---------------------------------------------------------------------
// output file with offsets
//---------------------------------------------------------------------

TString offsetFile ="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_offsets_th10.txt";

ofstream fout(offsetFile.Data());

fout << "# bar\tside\ttacID"
     << "\tdeltaMin"
     << "\tdeltaMax"
     << "\toffset"
     << endl;
*/

    //----------------------------------------------------------------------
    // open txt file offsets
    //----------------------------------------------------------------------

    std::vector<OffsetInfo> offsets;

    ifstream finOffset("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_offsets_th10.txt");

   std::string line_offset;

   while(getline(finOffset,line_offset))
   {
    if(line_offset.empty()) continue;
    if(line_offset[0]=='#') continue;

    OffsetInfo o;

    std::stringstream ss(line_offset);

    ss >> o.bar
       >> o.side
       >> o.tac
       >> o.deltaMin
       >> o.deltaMax
       >> o.offset;

    offsets.push_back(o);
}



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

            TGraph* grMin = new TGraph();
            TGraph* grMax = new TGraph();
            int pMin = 0;
            int pMax = 0;
            TGraph* grRange = new TGraph();
	    int pRange = 0;
            //--------------------------------------------------------------
            // fill graphs
            //--------------------------------------------------------------

            for(const auto& r : ranges)
            {
                if(r.tacID!=tac) continue;
                if(r.side!=side) continue;
		double t0 = GetT0(calibrations,r.bar,r.side,r.tacID);
		double offset_cal = GetOffset(offsets,r.bar,r.side,r.tacID);
/*
		grMin->SetPoint(pMin,r.bar,0.5 -(r.qMin + t0));
                //grMin->SetPoint(pMin,r.bar,r.qMin);
                pMin++;

		grMax->SetPoint(pMax,r.bar,1.5-(r.qMax + t0));
                //grMax->SetPoint(pMax,r.bar,r.qMax);
                pMax++;
		*/
		double deltaMin_d = 0.5 -(r.qMin + t0 + offset_cal);
                double deltaMax_d = 1.5 -(r.qMax + t0 + offset_cal);
                double offset = 0.5*(deltaMin_d + deltaMax_d);

                grMin->SetPoint(pMin,r.bar,deltaMin_d);
		pMin++;

		grMax->SetPoint(pMax,r.bar,deltaMax_d);
		pMax++;
 
		double deltaRange = deltaMax_d - deltaMin_d;
		grRange->SetPoint(pRange,r.bar,deltaRange);
		pRange++;
/*
		fout
                    << r.bar      << "\t"
                    << r.side     << "\t"
                    << r.tacID    << "\t"
                    << deltaMin   << "\t"
                    << deltaMax   << "\t"
                    << offset
                    << endl;
*/		    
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

            //TCanvas* c =new TCanvas(Form("c_TAC%d_%s",tac,side.Data()),"",800,650);
            TCanvas* c = new TCanvas(Form("c_TAC%d_%s",tac,side.Data()),"",800,800);

	    //TPad* pad1 = new TPad("pad1","",0,0.30,1,1);
	    //TPad* pad2 = new TPad("pad2","",0,0,1,0.28);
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
            grMin->GetXaxis()->SetLimits(-0.5,15.5);
            grMin->GetXaxis()->SetNdivisions(16,0,0);
            // stesso range per tutti i TAC
            grMin->GetYaxis()->SetRangeUser(-0.06,0.06);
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

            TLegend* leg = new TLegend(0.18,0.72,0.42,0.87);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.035);

            //leg->AddEntry(grMin,"qT1 Min","pl");
            //leg->AddEntry(grMax,"qT1 Max","pl");
	    leg->AddEntry(grMin,Form("0.5 - [qT1 + t0]_{Min} (#mu = %.4f, RMS = %.4f)",meanMin,rmsMin),"pl");
            leg->AddEntry(grMax,Form("1.5 - [qT1 + t0]_{Max} (#mu = %.4f, RMS = %.4f)",meanMax,rmsMax),"pl");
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
            latex.DrawLatex(0.18,0.88,Form("TAC ID = %d | Side %s",tac,side.Data()));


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
            grRange->GetYaxis()->SetRangeUser(-0.033,0.033);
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
            delete line05;
            delete line15;
            delete grMin;
            delete grMax;
            delete c;

        } // end side loop

    } // end TAC loop

//fout.close();

//cout << "Offset file saved in:" << endl;
//cout << offsetFile << endl;
    cout << "All plots produced." << endl;

}
