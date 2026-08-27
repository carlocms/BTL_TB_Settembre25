#include <TCanvas.h>
#include <TF1.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TSystem.h>
#include <TROOT.h>

#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <map>
#include <utility>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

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

struct T1FineRange
{
    int barID;
    std::string side;
    int tacID;

    double t1fineMin;
    double t1fineMax;

    double qT1AtMin;
    double qT1AtMax;
};

bool ReadT1FineRange(const std::string& filename,
                     int targetBar,
                     const std::string& targetSide,
                     int targetTac,
                     T1FineRange& range)
{
    std::ifstream in(filename);

    if(!in.is_open())
        return false;

    std::string line;

    while(std::getline(in,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        std::stringstream ss(line);

        T1FineRange tmp;

        ss >> tmp.barID
           >> tmp.side
           >> tmp.tacID
           >> tmp.t1fineMin
           >> tmp.t1fineMax
           >> tmp.qT1AtMin
           >> tmp.qT1AtMax;

        if(tmp.barID == targetBar &&
           tmp.side  == targetSide &&
           tmp.tacID == targetTac)
        {
            range = tmp;
            return true;
        }
    }

    return false;
}


//void plotAllTDCinverse()
void plotAllTDCinverse(bool useMeasuredRange=true,int vth=10)
{
    //gROOT->SetBatch(kTRUE);
    //gStyle->SetOptStat(0);
    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);    

    std::string inputFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    std::string outDir = "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_Calibrations/t1fine_min_max";
    std::string rangeFile = "";


    if(useMeasuredRange)
    {
	    rangeFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_ranges_th%02d.txt",vth);
    }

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
        f_inv->SetLineWidth(2);
	f_inv->SetLineColorAlpha(kRed+1, 0.6);
        //f_inv->SetTitle(Form("Inverse TDC Calibration"));
        f_inv->GetXaxis()->SetTitle("t1fine [ADC]");
        f_inv->GetYaxis()->SetTitle("qT1 + t0");
        f_inv->GetYaxis()->SetRangeUser(-0.4,2.0);

        f_inv->Draw();

	double t1fine_05 = f_inv->GetX(0.5,0,1023);
        double t1fine_15 = f_inv->GetX(1.5,0,1023);

	double qFitMin = -999.;
        double qFitMax = -999.;

	int barID = -1;
        std::string side = "NA";
        GetBarInfo(c.channelID, barID, side);

	bool foundRange = false;
        T1FineRange range;
	if(useMeasuredRange && c.chipID == 7)
	{
		foundRange = ReadT1FineRange(rangeFile,barID,side,c.tacID,range);
	}
	
	if(foundRange)	
	{	
		qFitMin = f_inv->Eval(range.t1fineMin);
                qFitMax = f_inv->Eval(range.t1fineMax);
        }

	TLine* lMin = nullptr;
        TLine* lMax = nullptr;
        TLine* lMin_qT1 = nullptr;
        TLine* lMax_qT1 = nullptr;	
	if(foundRange)
	{
            lMin = new TLine(range.t1fineMin+ c.t0,-0.4,range.t1fineMin,range.qT1AtMin + c.t0);
            lMax = new TLine(range.t1fineMax+ c.t0,-0.4,range.t1fineMax,range.qT1AtMax + c.t0);
            lMin->SetLineColor(kBlue+4);
            lMax->SetLineColor(kBlue+4);
            lMin->SetLineStyle(2);
            lMax->SetLineStyle(2);
            lMin->SetLineWidth(1);
            lMax->SetLineWidth(1);
            lMin->Draw("same");
            lMax->Draw("same");

            lMin_qT1 = new TLine(0.,range.qT1AtMin+ c.t0,range.t1fineMin,range.qT1AtMin+ c.t0);
            lMax_qT1 = new TLine(0.,range.qT1AtMax+ c.t0,range.t1fineMax,range.qT1AtMax+ c.t0);
            lMin_qT1->SetLineColor(kBlue+4);
            lMax_qT1->SetLineColor(kBlue+4);
            lMin_qT1->SetLineStyle(2);
            lMax_qT1->SetLineStyle(2);
            lMin_qT1->SetLineWidth(1);
            lMax_qT1->SetLineWidth(1);
            lMin_qT1->Draw("same");
            lMax_qT1->Draw("same");


            TMarker* m_min = new TMarker(range.t1fineMin,range.qT1AtMin+ c.t0,24);
	    m_min->SetMarkerColor(kBlue+4);
            m_min->SetMarkerSize(1.3);
            m_min->Draw();

            TMarker* m_max = new TMarker(range.t1fineMax,range.qT1AtMax+ c.t0,24);
            m_max->SetMarkerColor(kBlue+4);
            m_max->SetMarkerSize(1.3);
            m_max->Draw();
	    
	}

	TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(42);
        latex.SetTextSize(0.032);
        latex.SetTextColor(kBlack);
        double x = 0.19;
        double y = 0.88;
        latex.DrawLatex(x, y,Form("#font[62]{Chip %d - Bar %d - Side %s - tacID %d}",c.chipID,barID, side.c_str(), c.tacID));

       
        TLegend* leg = new TLegend(0.14,0.63,0.46,0.85);
	leg->SetBorderSize(0);
	leg->SetFillStyle(0);
	leg->SetTextFont(42);
	leg->SetTextSize(0.025);
	leg->SetMargin(0.15);
        leg->AddEntry((TObject*)0,Form("a0 = %.4f",c.a0),"");
        leg->AddEntry((TObject*)0,Form("a1 = %.4f",c.a1),"");
        leg->AddEntry((TObject*)0,Form("a2 = %.4f",c.a2),"");
	leg->AddEntry((TObject*)0,Form("t0 = %.4f",c.t0),"");
	leg->AddEntry((TObject*)0,Form("#font[62]{t1fine(qT1=0.5) = %.1f ADC}",t1fine_05),"");
        leg->AddEntry((TObject*)0,Form("#font[62]{t1fine(qT1=1.5) = %.1f ADC}",t1fine_15),"");
        leg->Draw();

	if(foundRange){
            //TLegend* legRange = new TLegend(0.50,0.65,0.88,0.89);
            TLegend* legRange = new TLegend(0.75,0.60,0.97,0.84);
            legRange->SetBorderSize(1);
            legRange->SetFillStyle(1001);
            legRange->SetTextFont(42);
            legRange->SetTextSize(0.023);
	    legRange->SetTextAlign(12);
            legRange->SetMargin(0.03);

            //legRange->AddEntry((TObject*)0,Form("#font[62]{Measured range -  Vth=%d}",vth),"");
            legRange->AddEntry((TObject*)0,Form("t1fine Min = %.0f",range.t1fineMin),"");
            legRange->AddEntry((TObject*)0,Form("qT1 Min = %.4f",range.qT1AtMin + c.t0),"");
            legRange->AddEntry((TObject*)0,Form("TDC(t1fine Min) = %.4f",qFitMin+ c.t0),"");
            legRange->AddEntry((TObject*)0,Form("t1fine Max = %.0f",range.t1fineMax),"");
            legRange->AddEntry((TObject*)0,Form("qT1 Max = %.4f",range.qT1AtMax+ c.t0),"");
            legRange->AddEntry((TObject*)0,Form("TDC(t1fine Max) = %.4f",qFitMax+ c.t0),"");

            legRange->Draw();
	}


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





        TString outName = Form("%s/TDCinverse_chip%d_ch%d_tac%d_branch%d.png",outDir.c_str(),c.chipID,c.channelID,c.tacID,c.branch);
        canvas->SaveAs(outName);
        ++counter;
        delete canvas;
    }

    //std::cout<< "\nProduced "<< counter<< " plots.\n";
}
