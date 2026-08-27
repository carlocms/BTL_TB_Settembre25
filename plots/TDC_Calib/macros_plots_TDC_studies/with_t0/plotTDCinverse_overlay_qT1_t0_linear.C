#include <TCanvas.h>
#include <TF1.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TLatex.h>
#include <TString.h>
#include <TLine.h>
#include <TMarker.h>
#include <TFile.h>
#include <TH2F.h>
#include <TProfile.h>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <map>
#include <utility>

using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
// Usage:
//
// gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
// .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
// .L plotTDCinverse_overlay.C
//
// plotTDCinverse_overlay(barID,tacID)
//
// Example:
// plotTDCinverse_overlay(10,0);
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



bool GetBarInfo(int channelID,int& barID,std::string& side)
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

    if(it==channelMap.end())
        return false;

    barID = it->second.first;
    side  = it->second.second;

    return true;
}



struct TDCCalib
{
    int portID;
    int slaveID;
    int chipID;
    int channelID;
    int tacID;
    int branch;

    double t0;
    double a0;
    double a1;
    double a2;
    double sigma;
};

struct LinearInfo
{
    int bar;
    TString side;
    int tac;
    double xMin;
    double xMax;
    double scale;
    double offset;
};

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


void plotTDCinverse_overlay(int requestedBar,
                            int requestedTac)
{

    setTDRStyle();

    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();

    gStyle->SetOptStat(0);



    //----------------------------------------------------------------------
    // files
    //----------------------------------------------------------------------

    std::string calibFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    //TString rootFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/TAC_ID_%d/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_TACID_%d_REF_LR.root",requestedTac,requestedTac);

    //TString rootFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/TAC_ID_0/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_TACID_0_REF_LR.root");
      TString rootFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/with_moreDataClass_channelID/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root");
 

    TString outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_Calibrations/Overlay_with_t0_linear";

    gSystem->mkdir(outDir,kTRUE);


//------------------------------------------------------------------
// open txt file linear transformation
//------------------------------------------------------------------

vector<LinearInfo> linearParams;


ifstream finLinear("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_linearCorrection_th10.txt");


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
       >> p.xMin
       >> p.xMax
       >> p.scale
       >> p.offset;


    p.side=side;


    linearParams.push_back(p);
}


finLinear.close();


cout<<"Loaded "
    <<linearParams.size()
    <<" linear corrections"
    <<endl;


    //----------------------------------------------------------------------
    // open ROOT file
    //----------------------------------------------------------------------

    TFile* fin = TFile::Open(rootFile);

    if(fin==nullptr || fin->IsZombie())
    {
        std::cout<<"Cannot open "<<rootFile<<std::endl;
        return;
    }



    //----------------------------------------------------------------------
    // read calibration file
    //----------------------------------------------------------------------

    ifstream infile(calibFile);

    if(!infile.is_open())
    {
        cout<<"Cannot open "<<calibFile<<endl;
        return;
    }


    vector<TDCCalib> selectedCalibs;

    string line;

    while(getline(infile,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        stringstream ss(line);

        TDCCalib c;

        ss
        >> c.portID
        >> c.slaveID
        >> c.chipID
        >> c.channelID
        >> c.tacID
        >> c.branch
        >> c.t0
        >> c.a0
        >> c.a1
        >> c.a2
        >> c.sigma;

        if(!ss.good() && ss.fail())
            continue;

        if(c.branch!=1)
            continue;

        // only CHIP 7
        if(c.chipID!=7)
            continue;

        if(c.tacID!=requestedTac)
            continue;

        int bar=-1;
        std::string side;

        if(!GetBarInfo(c.channelID,bar,side))
            continue;

        if(bar!=requestedBar)
            continue;

        selectedCalibs.push_back(c);
    }

    infile.close();


    if(selectedCalibs.size()!=2)
    {
        std::cout << "Expected two calibrations (L/R), found " << selectedCalibs.size() << std::endl;
        return;
    }


    //----------------------------------------------------------------------
    // loop over L and R
    //----------------------------------------------------------------------

    for(const auto& c : selectedCalibs)
    {

        int barID;
        std::string side;
        GetBarInfo(c.channelID,barID,side);
        TString h2name;
        TString p1name;
	TString barString = Form("%02d", barID);
	TString tacIDString = Form("%02d", requestedTac);
 
        double scale;
        double offset;
	GetLinearParameters(linearParams,barID,TString(side),requestedTac,scale, offset);
        if(side=="L")
        {                  
            p1name = Form("p1_t1fineL_vs_qTL_bar%s_Vov3.00_th10_energyBin01_tacID%s",barString.Data(),tacIDString.Data());
        }
        else
        {
            p1name = Form("p1_t1fineR_vs_qTR_bar%s_Vov3.00_th10_energyBin01_tacID%s",barString.Data(),tacIDString.Data());
        }

        
        TProfile* p1 = (TProfile*)fin->Get(p1name);

        if(p1==nullptr)
        {
            std::cout << "Cannot find " << p1name << std::endl;
            continue;
        }


	TGraph* gr_p1 = new TGraph();
	TGraph* gr_p1_shift = new TGraph();
        
	int ip = 0;

        for(int i=1;i<=p1->GetNbinsX();++i)
        {
            double y = p1->GetBinContent(i);
            if(y==0) continue;
            double x = p1->GetBinCenter(i);

	    double yCal = y + c.t0;
	    double yLinear = scale*yCal + offset;

	    gr_p1->SetPoint(ip,x,yCal);
            gr_p1_shift->SetPoint(ip,x,yLinear);
            ip++;
}

        //------------------------------------------------------------------
        // Canvas
        //------------------------------------------------------------------

        TCanvas* canvas = new TCanvas(Form("c_bar%d_%s",barID,side.c_str()),"",900,700);
        canvas->SetGridx();
        canvas->SetGridy();
  	
        TH1F* frame = canvas->DrawFrame(0,-0.4,1023,2.0);
 
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle("t1fine [ADC]");
        frame->GetYaxis()->SetTitle("qT1 + t0");

	//------------------------------------------------------------------
        // Draw profile
        //------------------------------------------------------------------
	gr_p1->SetMarkerStyle(20);
        gr_p1->SetMarkerSize(0.5);
        gr_p1->SetMarkerColor(kGray+2);
        gr_p1->SetLineColor(kGray+2);

	gr_p1_shift->SetMarkerStyle(20);
        gr_p1_shift->SetMarkerSize(0.5);
        gr_p1_shift->SetMarkerColor(kBlack);
        gr_p1_shift->SetLineColor(kBlack);

        //gr_p1_shift->Draw("P");
        //------------------------------------------------------------------
        // Inverse calibration function
        //------------------------------------------------------------------

        TF1* f_inv = new TF1(Form("f_inv_%d_%s",barID,side.c_str()),"(-[1] + sqrt([1]*[1]-4*[2]*([0]-x)))/(2*[2])+[3]",0,1023);
        TF1* f_inv_linear = new TF1(Form("f_inv_linear_%d_%s",barID,side.c_str()),Form("%f*((-[1]+sqrt([1]*[1]-4*[2]*([0]-x)))/(2*[2])+[3])+%f",scale,offset),0,1023);

	f_inv->SetParameter(0,c.a0);
        f_inv->SetParameter(1,c.a1);
        f_inv->SetParameter(2,c.a2);
        f_inv->SetParameter(3,c.t0);
       
	f_inv_linear->SetParameter(0,c.a0);
        f_inv_linear->SetParameter(1,c.a1);
        f_inv_linear->SetParameter(2,c.a2);
        f_inv_linear->SetParameter(3,c.t0);

	f_inv->SetLineColorAlpha(kRed+1, 0.6);
        f_inv->SetLineWidth(2);
	f_inv->SetLineStyle(2);
        
	f_inv_linear->SetLineColorAlpha(kRed+1, 0.6);
        f_inv_linear->SetLineWidth(2);
	f_inv_linear->SetLineStyle(1);
	
	frame->Draw();

        f_inv->Draw("same");
        f_inv_linear->Draw("same");

        gr_p1->Draw("P SAME");
        gr_p1_shift->Draw("P SAME");

        //------------------------------------------------------------------
        // q = 0.5 and q = 1.5
        //------------------------------------------------------------------

        double t1fine05 = f_inv_linear->GetX(0.5,0,1023);
        double t1fine15 = f_inv_linear->GetX(1.5,0,1023);

	double q05_old=f_inv->Eval(t1fine05);
        double q15_old=f_inv->Eval(t1fine15);
        double q05_new=f_inv_linear->Eval(t1fine05);
        double q15_new=f_inv_linear->Eval(t1fine15);


        //------------------------------------------------------------------
        // Lines
        //------------------------------------------------------------------
	TLine* line05_y = new TLine(0.,0.5,t1fine05,0.5);
        line05_y->SetLineColor(kBlue+4);
        line05_y->SetLineStyle(2);
        line05_y->SetLineWidth(1);
        line05_y->Draw("same");
        
	TLine* line15_y = new TLine(0.,1.5,t1fine15,1.5);
        line15_y->SetLineColor(kBlue+4);
        line15_y->SetLineStyle(2);
        line15_y->SetLineWidth(1);
        line15_y->Draw("same");
	
        //------------------------------------------------------------------
        // Legend
        //------------------------------------------------------------------

        TLegend* leg = new TLegend(0.17,0.58,0.51,0.86);

        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.028);

        leg->AddEntry(f_inv,"TDC calibration","l");
	leg->AddEntry(f_inv_linear,"Linear transformed calibration","l");
        //leg->AddEntry(gr_p1_shift,"TProfile","pl");
        leg->AddEntry((TObject*)0,Form("a0 = %.4f",c.a0),"");
        leg->AddEntry((TObject*)0,Form("a1 = %.4f",c.a1),"");
        leg->AddEntry((TObject*)0,Form("a2 = %.4f",c.a2),"");
        leg->AddEntry((TObject*)0,Form("t0 = %.4f",c.t0),"");
	leg->AddEntry((TObject*)0,Form("scale = %.5f",scale),"");
	leg->AddEntry((TObject*)0,Form("offset = %.4f",offset),"");
	leg->AddEntry((TObject*)0,Form("q(0.5)=%.4f q(1.5)=%.4f",q05_new,q15_new),"");

        //leg->AddEntry((TObject*)0,Form("t1fine(q=0.5) = %.1f",t1fine05),"");
        //leg->AddEntry((TObject*)0,Form("t1fine(q=1.5) = %.1f",t1fine15),"");

        leg->Draw();

        //------------------------------------------------------------------
        // Labels
        //------------------------------------------------------------------

        TLatex latex;

        latex.SetNDC();
        latex.SetTextFont(42);
        latex.SetTextSize(0.035);

        latex.DrawLatex(0.20,0.89,Form("#font[62]{Chip 7 - Bar %d - Side %s - TAC ID %d}",barID,side.c_str(),requestedTac));

        TLatex cms;
        cms.SetNDC();

        cms.SetTextFont(61);
        cms.SetTextSize(0.05);
        cms.DrawLatex(0.16,0.95,"CMS");

        cms.SetTextFont(52);
        cms.SetTextSize(0.038);
        cms.DrawLatex(0.25,0.95,"Preliminary");

        cms.SetTextFont(42);
        cms.SetTextSize(0.038);
        cms.DrawLatex(0.61,0.95,"BTL Test Beam");

        //------------------------------------------------------------------
        // Save
        //------------------------------------------------------------------

        TString outName = Form("%s/Overlay_bar%d_%s_TAC%d_chip7.pdf",outDir.Data(),barID,side.c_str(),requestedTac);
        canvas->SaveAs(outName);
        delete canvas;
        delete f_inv;
    }

    fin->Close();
    delete fin;
}	
