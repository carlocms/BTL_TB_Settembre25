#include <TCanvas.h>
#include <TF1.h>
#include <TAxis.h>
#include <TStyle.h>

#include <iostream>

void plotTDCinverse( int targetportID = 0, int targetslaveID = 0, int targetchipID=0,  int targetChannelID = 0,
                    int targetTacID     = 0,
                    int targetBranch    = 1)
{
    // ========================================================
    // PARAMETRI (dal file)
    // ========================================================
    // t1fine = a0 + a1*q + a2*q^2
    //
    // vogliamo: q = f(t1fine)
    //
    // soluzione quadratica:
    //
    // q = (-a1 + sqrt(a1^2 - 4*a2*(a0 - t1fine))) / (2*a2)
    // ========================================================

    // Placeholder (verranno settati dopo input file)
    double a0 = 0, a1 = 1, a2 = 0;

    std::string filename =
    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    std::ifstream infile(filename);

    if(!infile.is_open()) {
        std::cerr << "Cannot open file\n";
        return;
    }

    int portID, slaveID, chipID;
    int channelID, tacID, branch;
    double t0, sigma;

    bool found = false;
    std::string line;

    while(std::getline(infile, line)) {
        if(line.empty() || line[0] == '#') continue;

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

        if(portID == targetportID && slaveID == targetslaveID && chipID == targetchipID && channelID == targetChannelID &&
           tacID     == targetTacID &&
           branch    == targetBranch)
        {
            found = true;
            break;
        }
    }

    infile.close();

    if(!found) {
        std::cerr << "Calibration not found\n";
        return;
    }

    std::cout << "Loaded calibration:\n";
    std::cout << "a0=" << a0 << " a1=" << a1 << " a2=" << a2 << std::endl;

    // ========================================================
    // FUNZIONE INVERSA: qT1 = f(t1fine)
    // ========================================================
    TF1 *f_inv = new TF1(
        "f_inv",
        "(-[1] + sqrt([1]*[1] - 4*[2]*([0] - x))) / (2*[2])",
        0,
        1023
    );

    f_inv->SetParameter(0, a0);
    f_inv->SetParameter(1, a1);
    f_inv->SetParameter(2, a2);

    // ========================================================
    // CANVAS
    // ========================================================
    gStyle->SetOptStat(0);

    TCanvas *c1 = new TCanvas(
        "c1",
        "Inverse TDC Calibration",
        900,
        700
    );

    f_inv->SetTitle(Form(
        "From TDC calibration - ch %d tac %d branch %d",
        targetChannelID,
        targetTacID,
        targetBranch
    ));

    f_inv->GetXaxis()->SetTitle("t1fine [ADC]");
    f_inv->GetYaxis()->SetTitle("qT1 (from TDC calib)");

    c1->SetGridx();
c1->SetGridy();

    f_inv->SetLineWidth(3);
    f_inv->Draw();


    // ========================================================
    // STIMA DELLA RISOLUZIONE LOCALE:
    // quanto vale 1 bin RAW (550 → 551) in qT1
    // ========================================================

    double q1 = f_inv->Eval(550.0);
    double q2 = f_inv->Eval(551.0);

    double dq = q2 - q1;

    std::cout << "\n=====================================\n";
    std::cout << "Local TDC bin conversion:\n";
    std::cout << "t1fine = 550 -> qT1 = " << q1 << "\n";
    std::cout << "t1fine = 551 -> qT1 = " << q2 << "\n";
    std::cout << "-------------------------------------\n";
    std::cout << "ΔqT1 per 1 bin RAW = " << dq << " [time units]\n";
    std::cout << "=====================================\n\n";



    // ========================================================
    // SAVE PDF
    // ========================================================
    TString outName = Form(
        "TDCinverse_ch%d_tac%d_branch%d.pdf",
        targetChannelID,
        targetTacID,
        targetBranch
    );

    c1->SaveAs(outName);

    std::cout << "Saved: " << outName << std::endl;
}
