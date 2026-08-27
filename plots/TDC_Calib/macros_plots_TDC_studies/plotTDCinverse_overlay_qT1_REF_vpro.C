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
#include <string>

using namespace std;


//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//
// Usage:
//
// gInterpreter->AddIncludePath(
//   "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
//
// .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/
//    Lab5015Analysis/src/SetTDRStyle.cc
//
// .L plotTDCinverse_overlay_REF_qT1.C
//
// plotTDCinverse_overlay_REF_qT1(7,0);
//
// The REF histograms are available only for bar 7.
//
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


//============================================================================
// Channel ID -> bar ID and side
//============================================================================

bool GetBarInfo(int channelID,
                int& barID,
                std::string& side)
{
    static const std::map<int,std::pair<int,std::string>> channelMap =
    {
        {4, { 0,"L"}}, {29,{ 0,"R"}},
        {1, { 1,"L"}}, {25,{ 1,"R"}},
        {0, { 2,"L"}}, {24,{ 2,"R"}},
        {3, { 3,"L"}}, {30,{ 3,"R"}},
        {2, { 4,"L"}}, {31,{ 4,"R"}},
        {6, { 5,"L"}}, {28,{ 5,"R"}},
        {7, { 6,"L"}}, {27,{ 6,"R"}},
        {9, { 7,"L"}}, {22,{ 7,"R"}},
        {5, { 8,"L"}}, {26,{ 8,"R"}},
        {11,{ 9,"L"}}, {21,{ 9,"R"}},
        {8, {10,"L"}}, {23,{10,"R"}},
        {12,{11,"L"}}, {20,{11,"R"}},
        {10,{12,"L"}}, {19,{12,"R"}},
        {14,{13,"L"}}, {18,{13,"R"}},
        {15,{14,"L"}}, {16,{14,"R"}},
        {13,{15,"L"}}, {17,{15,"R"}}
    };

    const auto it = channelMap.find(channelID);

    if(it == channelMap.end())
        return false;

    barID = it->second.first;
    side  = it->second.second;

    return true;
}


//============================================================================
// TDC calibration information
//============================================================================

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


//============================================================================
// Main function
//============================================================================

void plotTDCinverse_overlay_REF_qT1(int requestedBar = 7,
                                    int requestedTac = 1)
{
    setTDRStyle();

    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    //------------------------------------------------------------------------
    // Input checks
    //------------------------------------------------------------------------

    if(requestedBar != 7)
    {
        std::cout
            << "[ERROR] REF TH2F and TProfile are available only for bar 7."
            << std::endl;

        return;
    }

    if(requestedTac < 0 || requestedTac > 7)
    {
        std::cout
            << "[ERROR] requestedTac must be between 0 and 7."
            << std::endl;

        return;
    }

    //------------------------------------------------------------------------
    // Files
    //------------------------------------------------------------------------

    const std::string calibFile =
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";

    const TString rootFile =
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
        "Lab5015Analysis/plots/PKU_AA_83/"
        "refCharacterization/with_moreDataClass_channelID/"
        "moduleCharacterization_step2_PKU_AA_"
        "config83_Vov3.00_T18C.root";

    const TString outDir =
        "/eos/home-c/cgiraldi/www/MTD/"
        "MTDTB_CERN_Sep25/TDC_pres/REF/Overlay_REF_vpro";

    gSystem->mkdir(outDir,kTRUE);

    //------------------------------------------------------------------------
    // Open ROOT file
    //------------------------------------------------------------------------

    TFile* fin = TFile::Open(rootFile,"READ");

    if(fin == nullptr || fin->IsZombie())
    {
        std::cout
            << "[ERROR] Cannot open ROOT file: "
            << rootFile
            << std::endl;

        if(fin != nullptr)
        {
            fin->Close();
            delete fin;
        }

        return;
    }

    //------------------------------------------------------------------------
    // Read TDC calibration file
    //------------------------------------------------------------------------

    std::ifstream infile(calibFile);

    if(!infile.is_open())
    {
        std::cout
            << "[ERROR] Cannot open calibration file: "
            << calibFile
            << std::endl;

        fin->Close();
        delete fin;

        return;
    }

    std::vector<TDCCalib> selectedCalibs;

    std::string line;

    while(std::getline(infile,line))
    {
        if(line.empty())
            continue;

        const std::size_t firstNonSpace =
            line.find_first_not_of(" \t\r\n");

        if(firstNonSpace == std::string::npos)
            continue;

        if(line[firstNonSpace] == '#')
            continue;

        std::stringstream ss(line);

        TDCCalib calib;

        if(!(ss >> calib.portID
                >> calib.slaveID
                >> calib.chipID
                >> calib.channelID
                >> calib.tacID
                >> calib.branch
                >> calib.t0
                >> calib.a0
                >> calib.a1
                >> calib.a2
                >> calib.sigma))
        {
            std::cout
                << "[WARNING] Bad calibration line: "
                << line
                << std::endl;

            continue;
        }

        // Branch 1 corresponds to T1.
        if(calib.branch != 1)
            continue;

        // REF module ASIC.
        if(calib.chipID != 4)
            continue;

        if(calib.tacID != requestedTac)
            continue;

        int barID = -1;
        std::string side;

        if(!GetBarInfo(calib.channelID,barID,side))
        {
            std::cout
                << "[WARNING] Unknown channel ID "
                << calib.channelID
                << std::endl;

            continue;
        }

        if(barID != requestedBar)
            continue;

        selectedCalibs.push_back(calib);
    }

    infile.close();

    if(selectedCalibs.size() != 2)
    {
        std::cout
            << "[ERROR] Expected two REF calibrations, one for L and one for R."
            << " Found "
            << selectedCalibs.size()
            << " entries."
            << std::endl;

        fin->Close();
        delete fin;

        return;
    }

    //------------------------------------------------------------------------
    // Loop over L and R calibration entries
    //------------------------------------------------------------------------

    for(const auto& calib : selectedCalibs)
    {
        int barID = -1;
        std::string side;

        if(!GetBarInfo(calib.channelID,barID,side))
            continue;

        const TString tacIDString =
            Form("%02d",requestedTac);

        TString h2name;
        TString p1name;

        if(side == "L")
        {
            h2name = Form(
                "h2_t1fineL_vs_qTL_REFVov3.00_th10_tacID%s",
                tacIDString.Data());

            p1name = Form(
                "p1_t1fineL_vs_qTL_REFVov3.00_th10_tacID%s",
                tacIDString.Data());
        }
        else if(side == "R")
        {
            h2name = Form(
                "h2_t1fineR_vs_qTR_REFVov3.00_th10_tacID%s",
                tacIDString.Data());

            p1name = Form(
                "p1_t1fineR_vs_qTR_REFVov3.00_th10_tacID%s",
                tacIDString.Data());
        }
        else
        {
            std::cout
                << "[WARNING] Invalid side: "
                << side
                << std::endl;

            continue;
        }

        TH2F* h2 =
            dynamic_cast<TH2F*>(fin->Get(h2name));

        TProfile* p1 =
            dynamic_cast<TProfile*>(fin->Get(p1name));

        if(h2 == nullptr || p1 == nullptr)
        {
            std::cout
                << "[ERROR] Cannot find "
                << h2name
                << " or "
                << p1name
                << std::endl;

            continue;
        }

        //--------------------------------------------------------------------
        // Canvas
        //--------------------------------------------------------------------

        TCanvas* canvas = new TCanvas(
            Form("c_REF_bar%d_%s_TAC%d",
                 barID,
                 side.c_str(),
                 requestedTac),
            "",
            900,
            700);

        canvas->SetGridx();
        canvas->SetGridy();
        canvas->SetRightMargin(0.14);

        //--------------------------------------------------------------------
        // Draw original TH2F: no t0 shift
        //--------------------------------------------------------------------

        h2->SetTitle("");

        h2->GetXaxis()->SetTitle("t1fine [ADC]");
        h2->GetYaxis()->SetTitle("qT1");

        h2->GetXaxis()->SetRangeUser(0.,1023.);
        h2->GetYaxis()->SetRangeUser(-0.4,2.0);

        h2->Draw("COLZ");

        //--------------------------------------------------------------------
        // Draw original TProfile: no t0 shift
        //--------------------------------------------------------------------

        p1->SetMarkerStyle(20);
        p1->SetMarkerSize(0.55);
        p1->SetMarkerColor(kBlack);
        p1->SetLineColor(kBlack);
        p1->SetLineWidth(1);

        p1->Draw("P SAME");

        //--------------------------------------------------------------------
        // Inverse TDC calibration function without +t0
        //--------------------------------------------------------------------

        TF1* fInv = new TF1(
            Form("fInv_REF_bar%d_%s_TAC%d",
                 barID,
                 side.c_str(),
                 requestedTac),
            "(-[1] + sqrt([1]*[1]-4*[2]*([0]-x)))/(2*[2])",
            0.,
            1023.);

        fInv->SetParameter(0,calib.a0);
        fInv->SetParameter(1,calib.a1);
        fInv->SetParameter(2,calib.a2);

        fInv->SetLineColorAlpha(kRed+1,0.75);
        fInv->SetLineWidth(2);

        fInv->Draw("SAME");

        //--------------------------------------------------------------------
        // Physical targets expressed on the qT1-only axis
        //
        // qT1+t0 = 0.5  -> qT1 = 0.5-t0
        // qT1+t0 = 1.5  -> qT1 = 1.5-t0
        //--------------------------------------------------------------------

        const double qTargetMin = 0.5 - calib.t0;
        const double qTargetMax = 1.5 - calib.t0;

        const double t1fineTargetMin =
            fInv->GetX(qTargetMin,0.,1023.);

        const double t1fineTargetMax =
            fInv->GetX(qTargetMax,0.,1023.);

        //--------------------------------------------------------------------
        // Reference lines
        //--------------------------------------------------------------------

        TLine* lineMinX = new TLine(
            t1fineTargetMin,
            -0.4,
            t1fineTargetMin,
            qTargetMin);

        TLine* lineMinY = new TLine(
            0.,
            qTargetMin,
            t1fineTargetMin,
            qTargetMin);

        TLine* lineMaxX = new TLine(
            t1fineTargetMax,
            -0.4,
            t1fineTargetMax,
            qTargetMax);

        TLine* lineMaxY = new TLine(
            0.,
            qTargetMax,
            t1fineTargetMax,
            qTargetMax);

        for(TLine* refLine :
            {lineMinX,lineMinY,lineMaxX,lineMaxY})
        {
            refLine->SetLineColor(kBlue+4);
            refLine->SetLineStyle(2);
            refLine->SetLineWidth(1);
            refLine->Draw("SAME");
        }

        //--------------------------------------------------------------------
        // Legend
        //--------------------------------------------------------------------

        TLegend* leg =
            new TLegend(0.17,0.56,0.55,0.86);

        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.027);

        leg->AddEntry(fInv,
                      "TDC calibration: qT1(t1fine)",
                      "l");

        leg->AddEntry(p1,
                      "TProfile data",
                      "pl");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("a0 = %.4f",calib.a0),
            "");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("a1 = %.4f",calib.a1),
            "");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("a2 = %.4f",calib.a2),
            "");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("t0 = %.4f",calib.t0),
            "");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("t1fine(qT1+t0=0.5) = %.1f",
                 t1fineTargetMin),
            "");

        leg->AddEntry(
            static_cast<TObject*>(nullptr),
            Form("t1fine(qT1+t0=1.5) = %.1f",
                 t1fineTargetMax),
            "");

        leg->Draw();

        //--------------------------------------------------------------------
        // Labels
        //--------------------------------------------------------------------

        TLatex label;
        label.SetNDC();
        label.SetTextFont(42);
        label.SetTextSize(0.034);

        label.DrawLatex(
            0.19,
            0.89,
            Form("#font[62]{REF - Chip 4 - Bar %d - Side %s - TAC ID %d}",
                 barID,
                 side.c_str(),
                 requestedTac));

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

        //--------------------------------------------------------------------
        // Save
        //--------------------------------------------------------------------

        const TString outName = Form(
            "%s/Overlay_qT1_REF_bar%d_%s_TAC%d_chip4.pdf",
            outDir.Data(),
            barID,
            side.c_str(),
            requestedTac);

        canvas->SaveAs(outName);

        //--------------------------------------------------------------------
        // Cleanup
        //
        // Do not delete h2 or p1: they belong to the input TFile.
        //--------------------------------------------------------------------

        delete leg;

        delete lineMinX;
        delete lineMinY;
        delete lineMaxX;
        delete lineMaxY;

        delete fInv;
        delete canvas;
    }

    fin->Close();
    delete fin;

    std::cout
        << "Plots produced for REF bar "
        << requestedBar
        << ", TAC ID "
        << requestedTac
        << "."
        << std::endl;
}
