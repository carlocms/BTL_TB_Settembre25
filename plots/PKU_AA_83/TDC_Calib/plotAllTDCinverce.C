#include <TCanvas.h>
#include <TF1.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TSystem.h>

#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>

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

void plotAllTDCinverse()
{
    gStyle->SetOptStat(0);

    std::string inputFile =
    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    std::string outDir =
    "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_Calibrations";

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

        TF1* f_inv = new TF1(Form("f_inv_%d",counter),"(-[1] + sqrt([1]*[1] - 4*[2]*([0] - x)))/(2*[2])",0,1023);

        f_inv->SetParameter(0,c.a0);
        f_inv->SetParameter(1,c.a1);
        f_inv->SetParameter(2,c.a2);
        f_inv->SetLineWidth(3);
        f_inv->SetTitle(Form("Inverse TDC Calibration"));
        f_inv->GetXaxis()->SetTitle("t1fine [ADC]");
        f_inv->GetYaxis()->SetTitle("qT1");

        f_inv->Draw();

        TLegend* leg =
        new TLegend(0.15,0.65,0.65,0.88);

        leg->SetHeader(
            Form("Port=%d | Slave=%d | Chip=%d | Ch=%d | Tac=%d | Branch=%d",
                 c.portID,
                 c.slaveID,
                 c.chipID,
                 c.channelID,
                 c.tacID,
                 c.branch),
            "C"
        );

        leg->AddEntry((TObject*)0,Form("a0 = %.4f",c.a0),"");
        leg->AddEntry((TObject*)0,Form("a1 = %.4f",c.a1),"");
        leg->AddEntry((TObject*)0,Form("a2 = %.4f",c.a2),"");
        leg->Draw();

        TString outName = Form("%s/TDCinverse_chip%d_ch%d_tac%d_branch%d.pdf",outDir.c_str(),c.chipID,c.channelID,c.tacID,c.branch);
        canvas->SaveAs(outName);
        ++counter;
        delete canvas;
    }

    std::cout
    << "\nProduced "
    << counter
    << " plots.\n";
}
