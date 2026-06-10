#include <TCanvas.h>
#include <TF1.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TLegend.h>
#include <TStyle.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>

void plotTDCcalibration(int targetChannelID = 0,
                        int targetTacID     = 0,
                        int targetBranch    = 1)
{
    //========================================================
    // Input file
    //========================================================
    std::string filename =
    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    std::ifstream infile(filename);

    if(!infile.is_open()) {
        std::cerr << "ERROR: Cannot open file:\n"
                  << filename << std::endl;
        return;
    }

    //========================================================
    // Variables
    //========================================================
    int portID, slaveID, chipID;
    int channelID, tacID, branch;

    double t0, a0, a1, a2, sigma;

    bool found = false;

    //========================================================
    // Read file
    //========================================================
    std::string line;

    while(std::getline(infile, line)) {

        // Skip comments
        if(line.empty()) continue;
        if(line[0] == '#') continue;

        std::stringstream ss(line);

        ss >> portID
           >> slaveID
           >> chipID
           >> channelID
           >> tacID
           >> branch
           >> t0
           >> a0
           >> a1
           >> a2
           >> sigma;

        if(channelID == targetChannelID &&
           tacID     == targetTacID     &&
           branch    == targetBranch)
        {
            found = true;
            break;
        }
    }

    infile.close();

    if(!found) {
        std::cerr << "Calibration entry NOT FOUND for:\n"
                  << "channelID = " << targetChannelID
                  << ", tacID = "  << targetTacID
                  << ", branch = " << targetBranch
                  << std::endl;
        return;
    }

    //========================================================
    // Print parameters
    //========================================================
    std::cout << "\n=== Calibration found ===\n";
    std::cout << "channelID = " << channelID << "\n";
    std::cout << "tacID     = " << tacID     << "\n";
    std::cout << "branch    = " << branch    << "\n\n";

    std::cout << "t0    = " << t0    << "\n";
    std::cout << "a0    = " << a0    << "\n";
    std::cout << "a1    = " << a1    << "\n";
    std::cout << "a2    = " << a2    << "\n";
    std::cout << "sigma = " << sigma << "\n";

    //========================================================
    // Build TDC calibration function
    //
    // t1fine = a0 + a1*q + a2*q²
    //
    // x-axis  -> qT1 (calibrated fine time)
    // y-axis  -> t1fine RAW
    //========================================================
    TF1 *f_tdc = new TF1(
        "f_tdc",
        "[0] + [1]*x + [2]*x*x",
        0,
        1.2
    );

    f_tdc->SetParameter(0, a0);
    f_tdc->SetParameter(1, a1);
    f_tdc->SetParameter(2, a2);

    //========================================================
    // Canvas
    //========================================================
    gStyle->SetOptStat(0);

    TCanvas *c1 = new TCanvas(
        "c1",
        "TDC Calibration",
        900,
        700
    );

    f_tdc->SetTitle(Form(
        "TDC calibration - ch %d, TAC %d, branch %d",
        channelID,
        tacID,
        branch
    ));

    f_tdc->GetXaxis()->SetTitle("qT1 calibrated fine time");
    f_tdc->GetYaxis()->SetTitle("t1fine RAW");

    f_tdc->SetLineWidth(3);

    f_tdc->Draw();

    //========================================================
    // Save
    //========================================================
    TString outName = Form(
        "TDCcalib_ch%d_tac%d_branch%d.pdf",
        channelID,
        tacID,
        branch
    );

    c1->SaveAs(outName);

    std::cout << "\nSaved plot as:\n"
              << outName << std::endl;
}
