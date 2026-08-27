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
#include <TH1F.h>
#include <TProfile.h>
#include <TGraphErrors.h>
#include <TColor.h>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace std;

// Usage:
//   gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
//   .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
//   .L plotTDCinverse_overlay_qT1_with_linear_fixed.C
//   plotTDCinverse_overlay_qT1_with_linear(8,1,10);

bool GetBarInfo(int channelID, int& barID, std::string& side)
{
    static const std::map<int,std::pair<int,std::string>> channelMap =
    {
        {4,{0,"L"}},   {29,{0,"R"}},
        {1,{1,"L"}},   {25,{1,"R"}},
        {0,{2,"L"}},   {24,{2,"R"}},
        {3,{3,"L"}},   {30,{3,"R"}},
        {2,{4,"L"}},   {31,{4,"R"}},
        {6,{5,"L"}},   {28,{5,"R"}},
        {7,{6,"L"}},   {27,{6,"R"}},
        {9,{7,"L"}},   {22,{7,"R"}},
        {5,{8,"L"}},   {26,{8,"R"}},
        {11,{9,"L"}},  {21,{9,"R"}},
        {8,{10,"L"}},  {23,{10,"R"}},
        {12,{11,"L"}}, {20,{11,"R"}},
        {10,{12,"L"}}, {19,{12,"R"}},
        {14,{13,"L"}}, {18,{13,"R"}},
        {15,{14,"L"}}, {16,{14,"R"}},
        {13,{15,"L"}}, {17,{15,"R"}}
    };

    const auto it = channelMap.find(channelID);
    if(it == channelMap.end()) return false;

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
    std::string side;
    int tacID;
    double xMin;
    double xMax;
    double scale;
    double offset;
};

bool GetLinearParameters(const std::vector<LinearInfo>& parameters,
                         int bar,
                         const std::string& side,
                         int tacID,
                         LinearInfo& result)
{
    for(const auto& current : parameters)
    {
        if(current.bar   == bar &&
           current.side  == side &&
           current.tacID == tacID)
        {
            result = current;
            return true;
        }
    }

    std::cerr
        << "[ERROR] No linear correction found for "
        << "bar=" << bar
        << " side=" << side
        << " tacID=" << tacID
        << std::endl;

    return false;
}

void plotTDCinverse_overlay_qT1_with_linear(
    int requestedBar,
    int requestedTac,
    int threshold = 10)
{
    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    const std::string calibFile =
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";

    const TString rootFile =
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
        "Lab5015Analysis/plots/PKU_AA_83/refCharacterization/"
        "with_moreDataClass_channelID/"
        "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

    const TString linearFile = Form(
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
        "Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT/"
        "DUT_t1fine_linearCorrection_th%02d.txt",
        threshold);

    const TString outDir =
        "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/"
        "TDC_pres/linear/Overlay_DUT_with_linear";

    gSystem->mkdir(outDir, kTRUE);

    // ------------------------------------------------------------------
    // Read linear-transformation parameters
    // Expected format:
    // bar side tacID xMin xMax scale offset
    // ------------------------------------------------------------------

    std::ifstream finLinear(linearFile.Data());
    if(!finLinear.is_open())
    {
        std::cerr << "[ERROR] Cannot open " << linearFile << std::endl;
        return;
    }

    std::vector<LinearInfo> linearParameters;
    std::string line;

    while(std::getline(finLinear, line))
    {
        if(line.empty() || line[0] == '#') continue;

        LinearInfo parameters;
        std::stringstream ss(line);

        if(!(ss >> parameters.bar
                >> parameters.side
                >> parameters.tacID
                >> parameters.xMin
                >> parameters.xMax
                >> parameters.scale
                >> parameters.offset))
        {
            std::cerr << "[WARNING] Bad linear-correction line: "
                      << line << std::endl;
            continue;
        }

        linearParameters.push_back(parameters);
    }

    finLinear.close();

    std::cout << "[INFO] Loaded " << linearParameters.size()
              << " linear corrections from " << linearFile << std::endl;

    // ------------------------------------------------------------------
    // Open ROOT file
    // ------------------------------------------------------------------

    TFile* inputROOT = TFile::Open(rootFile, "READ");
    if(inputROOT == nullptr || inputROOT->IsZombie())
    {
        std::cerr << "[ERROR] Cannot open " << rootFile << std::endl;
        return;
    }

    // ------------------------------------------------------------------
    // Read original TDC calibration
    // ------------------------------------------------------------------

    std::ifstream finCalibration(calibFile);
    if(!finCalibration.is_open())
    {
        std::cerr << "[ERROR] Cannot open " << calibFile << std::endl;
        inputROOT->Close();
        delete inputROOT;
        return;
    }

    std::vector<TDCCalib> selectedCalibrations;

    while(std::getline(finCalibration, line))
    {
        if(line.empty() || line[0] == '#') continue;

        TDCCalib calibration;
        std::stringstream ss(line);

        if(!(ss >> calibration.portID
                >> calibration.slaveID
                >> calibration.chipID
                >> calibration.channelID
                >> calibration.tacID
                >> calibration.branch
                >> calibration.t0
                >> calibration.a0
                >> calibration.a1
                >> calibration.a2
                >> calibration.sigma))
        {
            continue;
        }

        if(calibration.branch != 1) continue;
        if(calibration.chipID != 7) continue;
        if(calibration.tacID != requestedTac) continue;

        int barID = -1;
        std::string side;
        if(!GetBarInfo(calibration.channelID, barID, side)) continue;
        if(barID != requestedBar) continue;

        selectedCalibrations.push_back(calibration);
    }

    finCalibration.close();

    if(selectedCalibrations.size() != 2)
    {
        std::cerr
            << "[ERROR] Expected two DUT calibrations (L/R), found "
            << selectedCalibrations.size()
            << " for bar=" << requestedBar
            << " tacID=" << requestedTac
            << std::endl;

        inputROOT->Close();
        delete inputROOT;
        return;
    }

    // ------------------------------------------------------------------
    // Produce one plot for L and one for R
    // ------------------------------------------------------------------

    for(const auto& calibration : selectedCalibrations)
    {
        int barID = -1;
        std::string side;

        if(!GetBarInfo(calibration.channelID, barID, side)) continue;

        LinearInfo linear;
        if(!GetLinearParameters(
            linearParameters,
            barID,
            side,
            requestedTac,
            linear))
        {
            continue;
        }

        const TString barString = Form("%02d", barID);
        const TString tacString = Form("%02d", requestedTac);

        TString profileName;
        if(side == "L")
        {
            profileName = Form(
                "p1_t1fineL_vs_qTL_bar%s_Vov3.00_th%02d_energyBin01_tacID%s",
                barString.Data(), threshold, tacString.Data());
        }
        else
        {
            profileName = Form(
                "p1_t1fineR_vs_qTR_bar%s_Vov3.00_th%02d_energyBin01_tacID%s",
                barString.Data(), threshold, tacString.Data());
        }

        TProfile* profile = dynamic_cast<TProfile*>(inputROOT->Get(profileName));
        if(profile == nullptr)
        {
            std::cerr << "[ERROR] Cannot find " << profileName << std::endl;
            continue;
        }

        // Original and linearly transformed TProfiles.
        TGraphErrors* graphOriginal = new TGraphErrors();
        TGraphErrors* graphCorrected = new TGraphErrors();

        graphOriginal->SetName(Form("gr_original_bar%d_%s_tac%d", barID, side.c_str(), requestedTac));
        graphCorrected->SetName(Form("gr_corrected_bar%d_%s_tac%d", barID, side.c_str(), requestedTac));

        int point = 0;
        for(int bin = 1; bin <= profile->GetNbinsX(); ++bin)
        {
            if(profile->GetBinEntries(bin) <= 0.) continue;

            const double t1fine = profile->GetBinCenter(bin);
            const double qT1 = profile->GetBinContent(bin);
            const double qT1Error = profile->GetBinError(bin);

            if(!std::isfinite(qT1) || !std::isfinite(qT1Error)) continue;

            const double qT1Corrected = linear.scale*qT1 + linear.offset;
            const double qT1CorrectedError = std::abs(linear.scale)*qT1Error;

            graphOriginal->SetPoint(point, t1fine, qT1);
            graphOriginal->SetPointError(point, 0., qT1Error);

            graphCorrected->SetPoint(point, t1fine, qT1Corrected);
            graphCorrected->SetPointError(point, 0., qT1CorrectedError);

            ++point;
        }

        if(point == 0)
        {
            std::cerr << "[ERROR] Empty profile: " << profileName << std::endl;
            delete graphOriginal;
            delete graphCorrected;
            continue;
        }

        // Original inverse TDC calibration:
        // qT1(t1Fine) = (-a1 + sqrt(a1^2 - 4*a2*(a0-t1Fine)))/(2*a2)
        TF1* calibrationOriginal = new TF1(
            Form("f_original_bar%d_%s_tac%d", barID, side.c_str(), requestedTac),
            "(-[1]+sqrt([1]*[1]-4.*[2]*([0]-x)))/(2.*[2])",
            0., 1023.);

        calibrationOriginal->SetParameters(
            calibration.a0,
            calibration.a1,
            calibration.a2);

        // Apply the same linear transformation to the qT1 returned by
        // the original calibration function.
        TF1* calibrationCorrected = new TF1(
            Form("f_corrected_bar%d_%s_tac%d", barID, side.c_str(), requestedTac),
            "[3]*((- [1]+sqrt([1]*[1]-4.*[2]*([0]-x)))/(2.*[2]))+[4]",
            0., 1023.);

        calibrationCorrected->SetParameters(
            calibration.a0,
            calibration.a1,
            calibration.a2,
            linear.scale,
            linear.offset);

        // Style.
        calibrationOriginal->SetLineColor(kRed+1);
        calibrationOriginal->SetLineWidth(3);
        calibrationOriginal->SetLineStyle(2);

        calibrationCorrected->SetLineColor(kRed+1);
        calibrationCorrected->SetLineWidth(3);
        calibrationCorrected->SetLineStyle(1);

        graphOriginal->SetMarkerStyle(20);
        graphOriginal->SetMarkerSize(0.70);
        graphOriginal->SetMarkerColor(kGray+2);
        graphOriginal->SetLineColor(kGray+2);

        graphCorrected->SetMarkerStyle(20);
        graphCorrected->SetMarkerSize(0.70);
        graphCorrected->SetMarkerColor(kBlack);
        graphCorrected->SetLineColor(kBlack);

        TCanvas* canvas = new TCanvas(
            Form("c_bar%d_%s_tac%d", barID, side.c_str(), requestedTac),
            "", 900, 700);

        canvas->SetGridx();
        canvas->SetGridy();
        canvas->SetLeftMargin(0.13);
        canvas->SetRightMargin(0.04);
        canvas->SetBottomMargin(0.12);
        canvas->SetTopMargin(0.11);

        TH1F* frame = canvas->DrawFrame(0., 0.35, 1023., 1.65);
        frame->SetTitle("");
        frame->GetXaxis()->SetTitle("t1Fine [ADC]");
        frame->GetYaxis()->SetTitle("qT1 [clock cycles]");
        frame->GetXaxis()->SetTitleOffset(1.10);
        frame->GetYaxis()->SetTitleOffset(1.25);

        // Expected qT1 boundaries.
        TLine* line05 = new TLine(0., 0.5, 1023., 0.5);
        TLine* line15 = new TLine(0., 1.5, 1023., 1.5);

        for(TLine* boundary : {line05, line15})
        {
            boundary->SetLineColor(kBlue+2);
            boundary->SetLineStyle(3);
            boundary->SetLineWidth(2);
            boundary->Draw("SAME");
        }

        calibrationOriginal->Draw("SAME");
        calibrationCorrected->Draw("SAME");
        graphOriginal->Draw("P SAME");
        graphCorrected->Draw("P SAME");

        // The measured endpoints stored in the correction file map exactly
        // to 0.5 and 1.5 by construction.
        const double mappedMin = linear.scale*linear.xMin + linear.offset;
        const double mappedMax = linear.scale*linear.xMax + linear.offset;

        TLegend* legend = new TLegend(0.16, 0.57, 0.58, 0.85);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.027);

        legend->AddEntry(calibrationOriginal,
                         "Original TDC calibration", "l");
        legend->AddEntry(calibrationCorrected,
                         "Linearly transformed TDC calibration", "l");
        legend->AddEntry(graphOriginal,
                         "Original TProfile", "pe");
        legend->AddEntry(graphCorrected,
                         "Linearly transformed TProfile", "pe");
        legend->AddEntry(line05,
                         "Expected qT1 boundaries", "l");
        legend->AddEntry((TObject*)nullptr,
                         Form("scale = %.6f, offset = %.6f",
                              linear.scale, linear.offset), "");
        legend->AddEntry((TObject*)nullptr,
                         Form("mapped range = [%.4f, %.4f]",
                              mappedMin, mappedMax), "");
        legend->Draw();

        TLatex label;
        label.SetNDC();
        label.SetTextFont(42);
        label.SetTextSize(0.034);
        label.DrawLatex(
            0.18, 0.88,
            Form("#font[62]{DUT bar %d, side %s, TAC ID %d, threshold %d}",
                 barID, side.c_str(), requestedTac, threshold));

        TLatex cms;
        cms.SetNDC();
        cms.SetTextFont(61);
        cms.SetTextSize(0.050);
        cms.DrawLatex(0.14, 0.95, "CMS");

        cms.SetTextFont(52);
        cms.SetTextSize(0.037);
        cms.DrawLatex(0.23, 0.95, "Preliminary");

        cms.SetTextFont(42);
        cms.SetTextSize(0.037);
        cms.DrawLatex(0.66, 0.95, "BTL Test Beam");

        const TString outputBase = Form(
            "%s/Overlay_qT1_bar%02d_%s_TAC%02d_th%02d_chip7",
            outDir.Data(), barID, side.c_str(), requestedTac, threshold);

        canvas->SaveAs(outputBase + ".pdf");
        canvas->SaveAs(outputBase + ".png");

        delete legend;
        delete line05;
        delete line15;
        delete calibrationOriginal;
        delete calibrationCorrected;
        delete graphOriginal;
        delete graphCorrected;
        delete canvas;
    }

    inputROOT->Close();
    delete inputROOT;
}
