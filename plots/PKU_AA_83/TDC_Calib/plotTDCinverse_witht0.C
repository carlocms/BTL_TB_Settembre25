#include <TCanvas.h>
#include <TF1.h>
#include <TAxis.h>
#include <TStyle.h>

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>

void plotTDCinverse_with_t0(int targetChannelID = 0,
                            int targetTacID     = 0,
                            int targetBranch    = 1)
{
    // ========================================================
    // INPUT FILE
    // ========================================================
    std::string filename =
    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    std::ifstream infile(filename);

    if(!infile.is_open()) {
        std::cerr << "ERROR: Cannot open file:\n"
                  << filename << std::endl;
        return;
    }

    // ========================================================
    // VARIABLES
    // ========================================================
    int portID, slaveID, chipID;
    int channelID, tacID, branch;

    double t0, a0, a1, a2, sigma;

    bool found = false;

    // ========================================================
    // READ FILE
    // ========================================================
    std::string line;

    while(std::getline(infile, line)) {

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
        std::cerr << "Calibration entry NOT FOUND\n";
        return;
    }

    // ========================================================
    // PRINT PARAMETERS
    // ========================================================
    std::cout << "\n=====================================\n";
    std::cout << "Calibration loaded\n";
    std::cout << "channelID = " << channelID << "\n";
    std::cout << "tacID     = " << tacID     << "\n";
    std::cout << "branch    = " << branch    << "\n\n";

    std::cout << "t0    = " << t0    << "\n";
    std::cout << "a0    = " << a0    << "\n";
    std::cout << "a1    = " << a1    << "\n";
    std::cout << "a2    = " << a2    << "\n";
    std::cout << "sigma = " << sigma << "\n";
    std::cout << "=====================================\n";

    // ========================================================
    // FUNZIONE INVERSA CON t0
    //
    // Dal codice:
    //
    // out.time = in.time - qT1 - t0
    //
    // quindi il termine corretto da plottare è:
    //
    // q_corr = qT1 + t0
    //
    // perchè tutto il termine viene sottratto al coarse
    //
    // qT1 = (-a1 + sqrt(a1² - 4*a2*(a0 - t1fine))) / (2*a2)
    //
    // ========================================================

    TF1 *f_inv = new TF1(
        "f_inv",
        "((- [1] + sqrt([1]*[1] - 4*[2]*([0] - x))) / (2*[2])) + [3]",
        0,
        1023
    );

    f_inv->SetParameter(0, a0);
    f_inv->SetParameter(1, a1);
    f_inv->SetParameter(2, a2);
    f_inv->SetParameter(3, t0);

    // ========================================================
    // LOCAL BIN CONVERSION
    // ========================================================

    double q1 = f_inv->Eval(550.0);
    double q2 = f_inv->Eval(551.0);

    double dq = q2 - q1;

    std::cout << "\n=====================================\n";
    std::cout << "Local conversion around RAW=550\n";
    std::cout << "q(550) = " << q1 << "\n";
    std::cout << "q(551) = " << q2 << "\n";
    std::cout << "-------------------------------------\n";
    std::cout << "Δq per RAW bin = " << dq << "\n";
    std::cout << "=====================================\n";

    // ========================================================
    // CANVAS
    // ========================================================

    gStyle->SetOptStat(0);

    TCanvas *c1 = new TCanvas(
        "c1",
        "Inverse TDC calibration with t0",
        900,
        700
    );

    f_inv->SetTitle(Form(
        "Inverse TDC calibration with t0 - ch %d TAC %d branch %d",
        channelID,
        tacID,
        branch
    ));

    f_inv->GetXaxis()->SetTitle("t1fine RAW");
    f_inv->GetYaxis()->SetTitle("qT1 + t0");

    f_inv->SetLineWidth(3);

    f_inv->Draw();

    // ========================================================
    // SAVE
    // ========================================================

    TString outName = Form(
        "TDCinverse_with_t0_ch%d_tac%d_branch%d.pdf",
        channelID,
        tacID,
        branch
    );

    c1->SaveAs(outName);

    std::cout << "\nSaved plot as:\n"
              << outName << std::endl;
}
