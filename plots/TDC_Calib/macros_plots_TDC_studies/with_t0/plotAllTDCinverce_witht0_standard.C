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
#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <map>
#include <utility>


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
// Instruction to run:
// -- gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
// -- .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
// -- .L plotAllTDCinverce_witht0_standard.C
// -- plotAllTDCinverce_witht0_standard()
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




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

void plotAllTDCinverce_witht0_standard()
{
    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);


    std::string inputFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    std::string outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_Calibrations/with_t0";

    gSystem->mkdir(outDir.c_str(), true);
    std::ifstream infile(inputFile);

    if(!infile.is_open())
    {
        std::cerr << "Cannot open file: " << inputFile << std::endl;
        return;
    }

    std::vector<TDCCalib> calibrations;
    std::string line;

    while(std::getline(infile,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        std::stringstream ss(line);
        TDCCalib c;

        ss >> c.portID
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

        if(!ss.good() && ss.fail()) continue;
        if(c.branch != 1) continue;
        if(c.chipID != 4 && c.chipID != 7) continue;
        calibrations.push_back(c);
    }

    infile.close();
    std::cout << "Loaded "<< calibrations.size()<< " calibrations"<< std::endl;
    int counter = 0;

    for(const auto& c : calibrations)
    {
        TCanvas* canvas = new TCanvas(Form("c_%d",counter),"",900,700);
        canvas->SetGridx();
        canvas->SetGridy();

        TF1* f_inv = new TF1(Form("f_inv_%d",counter),"(-[1] + sqrt([1]*[1] - 4*[2]*([0] - x)))/(2*[2]) + [3]",0,1023);
        //TF1* f_inv = new TF1(Form("f_inv_%d",counter),"(-[1] + sqrt([1]*[1] - 4*[2]*([0] - x)))/(2*[2])",0,1023);
        f_inv->SetParameter(0,c.a0);
        f_inv->SetParameter(1,c.a1);
        f_inv->SetParameter(2,c.a2);
	f_inv->SetParameter(3,c.t0);
        f_inv->SetLineWidth(3);
        f_inv->SetTitle(Form("Inverse TDC Calibration"));
        f_inv->GetXaxis()->SetTitle("t1fine [ADC]");
        f_inv->GetYaxis()->SetTitle("qT1 + t0");
        f_inv->GetYaxis()->SetRangeUser(-0.4,2.0);

        f_inv->Draw();

	double t1fine_05 = f_inv->GetX(0.5,0,1023);
        double t1fine_15 = f_inv->GetX(1.5,0,1023);


	TLine *line05_x = new TLine(t1fine_05, -0.4, t1fine_05, 0.5);
        line05_x->SetLineColor(kBlue+4);
        line05_x->SetLineStyle(2);
        line05_x->SetLineWidth(2);
        line05_x->Draw("same");

        TLine *line05_y = new TLine(0, 0.5, t1fine_05, 0.5);
        line05_y->SetLineColor(kBlue+4);
        line05_y->SetLineStyle(2);   
        line05_y->SetLineWidth(2);
        line05_y->Draw("same");
	
        TLine *line15_x = new TLine(t1fine_15, -0.4, t1fine_15, 1.5);
        line15_x->SetLineColor(kBlue+4);
        line15_x->SetLineStyle(2);
        line15_x->SetLineWidth(2);
        line15_x->Draw("same");

        TLine *line15_y = new TLine(0, 1.5, t1fine_15, 1.5);
        line15_y->SetLineColor(kBlue+4);
        line15_y->SetLineStyle(2);
        line15_y->SetLineWidth(2);
        line15_y->Draw("same");
	

        int barID = -1;
        std::string side = "NA";
        GetBarInfo(c.channelID, barID, side);

	TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(42);
        latex.SetTextSize(0.035);
        latex.SetTextColor(kBlack);
        double x = 0.19;
        double y = 0.88;
        latex.DrawLatex(x, y,Form("#font[62]{Chip %d - Bar %d - Side %s - tacID %d}",c.chipID,barID, side.c_str(), c.tacID));

        TLegend* leg = new TLegend(0.14,0.63,0.46,0.85);

	leg->SetBorderSize(0);
	leg->SetFillStyle(0);
	leg->SetTextFont(42);
	leg->SetTextSize(0.027);
	leg->SetMargin(0.15);
        leg->AddEntry((TObject*)0,Form("a0 = %.4f",c.a0),"");
        leg->AddEntry((TObject*)0,Form("a1 = %.4f",c.a1),"");
        leg->AddEntry((TObject*)0,Form("a2 = %.4f",c.a2),"");
	leg->AddEntry((TObject*)0,Form("t0 = %.4f",c.t0),"");
	leg->AddEntry((TObject*)0,Form("#font[62]{t1fine(qT1=0.5) = %.1f ADC}",t1fine_05),"");
        leg->AddEntry((TObject*)0,Form("#font[62]{t1fine(qT1=1.5) = %.1f ADC}",t1fine_15),"");
        leg->Draw();


        TLatex latex_2;
        latex_2.SetNDC();

        latex_2.SetTextFont(61);
        latex_2.SetTextSize(0.05);
        latex_2.DrawLatex(0.16,0.95,"CMS");

        latex_2.SetTextFont(52);
        latex_2.SetTextSize(0.038);
        latex_2.DrawLatex(0.25,0.95,"Preliminary");

        latex_2.SetTextFont(42);
        latex_2.SetTextSize(0.038);
        latex_2.DrawLatex(0.61,0.95,"BTL Test Beam");

       // latex_2.SetTextFont(42);
       // latex_2.SetTextSize(0.032);
       // latex_2.SetTextAlign(31);
       // latex_2.DrawLatex(0.8,0.88,Form("DUT Bar %02d | Side %s | V_{OV}=3.0 V | th=%d",bar, LR.Data(), th));
	

        TString outName = Form("%s/TDCinverse_chip%d_ch%d_tac%d_branch%d.pdf",outDir.c_str(),c.chipID,c.channelID,c.tacID,c.branch);
        canvas->SaveAs(outName);
        ++counter;
        delete canvas;
    }

    //std::cout<< "\nProduced "<< counter<< " plots.\n";
}
