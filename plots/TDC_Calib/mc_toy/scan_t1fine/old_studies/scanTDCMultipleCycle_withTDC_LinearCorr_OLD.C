#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLine.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TH1D.h>
#include <TLatex.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <algorithm>
#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"


namespace TDCScan
{
    struct TDCCalib
    {
        int portID    = -1;
        int slaveID   = -1;
        int chipID    = -1;
        int channelID = -1;
        int tacID     = -1;
        int branch    = -1;

        double t0    = 0.0;
        double a0    = 0.0;
        double a1    = 0.0;
        double a2    = 0.0;
        double sigma = 0.0;
    };

//-------------------------------------------------------------------------------------------------

    struct T1FineRange
    {
        int barID = -1;
        std::string side;
        int tacID = -1;

        double t1fineMin = 0.0;
        double t1fineMax = 0.0;
        double qT1AtMin  = 0.0;
        double qT1AtMax  = 0.0;
    };

//-------------------------------------------------------------------------------------------------
    
    struct LinearCorrection
    {
        int barID = -1;
        std::string side;
        int tacID = -1;

        double xMin = 0.;
        double xMax = 0.;
        double scale = 1.;
        double offset = 0.;

        bool valid = false;
    };

//-------------------------------------------------------------------------------------------------

    bool GetChannelID(const int barID,const std::string& side,int& channelID)
    {
        static const std::map<std::pair<int,std::string>,int> channelMap =
        {
            {{ 0,"L"}, 4}, {{ 0,"R"},29},
            {{ 1,"L"}, 1}, {{ 1,"R"},25},
            {{ 2,"L"}, 0}, {{ 2,"R"},24},
            {{ 3,"L"}, 3}, {{ 3,"R"},30},
            {{ 4,"L"}, 2}, {{ 4,"R"},31},
            {{ 5,"L"}, 6}, {{ 5,"R"},28},
            {{ 6,"L"}, 7}, {{ 6,"R"},27},
            {{ 7,"L"}, 9}, {{ 7,"R"},22},
            {{ 8,"L"}, 5}, {{ 8,"R"},26},
            {{ 9,"L"},11}, {{ 9,"R"},21},
            {{10,"L"}, 8}, {{10,"R"},23},
            {{11,"L"},12}, {{11,"R"},20},
            {{12,"L"},10}, {{12,"R"},19},
            {{13,"L"},14}, {{13,"R"},18},
            {{14,"L"},15}, {{14,"R"},16},
            {{15,"L"},13}, {{15,"R"},17}
        };

        const auto it = channelMap.find({barID,side});
        if(it == channelMap.end())
            return false;

        channelID = it->second;
        return true;
    }

//-------------------------------------------------------------------------------------------------    

    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr << "[ERROR] Cannot open calibration file: "
                      << fileName << std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front() == '#')
                continue;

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

            if(ss.fail())
                continue;

            if(c.chipID    == chipID &&
               c.channelID == channelID &&
               c.tacID     == tacID &&
               c.branch    == branch)
            {
                selected = c;
                return true;
            }
        }

        std::cerr
            << "[ERROR] Calibration not found for chipID=" << chipID
            << ", channelID=" << channelID
            << ", tacID=" << tacID
            << ", branch=" << branch
            << std::endl;

        return false;
    }
//-------------------------------------------------------------------------------------------------

    bool LoadT1FineRange(const std::string& fileName,const int barID,const std::string& side,const int tacID,T1FineRange& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr << "[ERROR] Cannot open t1fine range file: " << fileName << std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front() == '#')
                continue;

            std::stringstream ss(line);
            T1FineRange r;

            ss >> r.barID
               >> r.side
               >> r.tacID
               >> r.t1fineMin
               >> r.t1fineMax
               >> r.qT1AtMin
               >> r.qT1AtMax;

            if(ss.fail())
                continue;

            if(r.barID == barID &&
               r.side  == side &&
               r.tacID == tacID)
            {
                selected = r;
                return true;
            }
        }

        std::cerr
            << "[ERROR] t1fine range not found for barID=" << barID
            << ", side=" << side
            << ", tacID=" << tacID
            << std::endl;

        return false;
    }

//-------------------------------------------------------------------------------------------------

bool LoadLinearCorrection(const std::string& fileName,int requestedBarID,const std::string& requestedSide,int requestedTacID,LinearCorrection& correction)
{
    std::ifstream inputFile(fileName);

    if(!inputFile.is_open())
    {
        std::cerr
            << "[ERROR] Cannot open linear-correction file: "
            << fileName
            << std::endl;

        return false;
    }

    std::string line;

    while(std::getline(inputFile,line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        std::istringstream parser(line);

        LinearCorrection current;

        parser
            >> current.barID
            >> current.side
            >> current.tacID
            >> current.xMin
            >> current.xMax
            >> current.scale
            >> current.offset;

        if(parser.fail())
            continue;

        if(
            current.barID == requestedBarID &&
            current.side  == requestedSide  &&
            current.tacID == requestedTacID
        )
        {
            current.valid = true;
            correction = current;
            return true;
        }
    }

    std::cerr
        << "[ERROR] No linear correction found for:"
        << " bar = " << requestedBarID
        << ", side = " << requestedSide
        << ", TAC = " << requestedTacID
        << std::endl;

    return false;
}

//-------------------------------------------------------------------------------------------------

double ApplyLinearCorrection(double qRaw, const LinearCorrection& correction)
{
    return correction.scale*qRaw + correction.offset;
}

//-------------------------------------------------------------------------------------------------
    
    double QFromT1fine(const double t1fine,const TDCCalib& c)
    {
        if(std::abs(c.a2) < 1.e-14)
        {
            if(std::abs(c.a1) < 1.e-14)
                throw std::runtime_error("Invalid calibration: both a1 and a2 are zero.");

            return (t1fine-c.a0)/c.a1;
        }

        const double discriminant = c.a1*c.a1 - 4.0*c.a2*(c.a0-t1fine);

        if(discriminant < 0.0)
        {
            throw std::runtime_error(
                Form("Negative discriminant for t1fine=%.6f: %.8g",
                     t1fine,discriminant)
            );
        }

        return (-c.a1 + std::sqrt(discriminant))/(2.0*c.a2);
    }
}

//-------------------------------------------------------------------------------------------------

void DrawCMSLabel()
{
    TLatex latex;
    latex.SetNDC();

    latex.SetTextFont(61);
    latex.SetTextSize(0.05);
    latex.DrawLatex(0.16,0.95,"CMS");

    latex.SetTextFont(52);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.25,0.95,"Private work");

    latex.SetTextFont(42);
    latex.SetTextSize(0.038);
    latex.DrawLatex(0.61,0.95,"BTL Test Beam");
}



//-------------------------------------------------------------------------------------------------
//-------------------------------------------------------------------------------------------------

void scanTDCMultiCycle()
{
    using namespace TDCScan;

    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    // =========================================================================
    // HARDCODED USER PARAMETERS
    // =========================================================================
    const int barID = 8;
    const std::string side = "L";
    const int tacID = 1;

    const int threshold = 10;

    // Scan step in t1fine ADC units.
    const double t1fineStep = 1.0;

    // Number of complete t1fine cycles to cover.
    const int nCycles = 5;

    // DUT mapping used in this TB setup.
    const int chipID = 7;
    const int branch = 1;

    // One complete TDC cycle corresponds to Delta qT1 = 1.
    const double qPeriod = 1.0;

    const std::string calibrationFile ="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string rangeDirectory = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max";
    const std::string rangeFile = Form("%s/DUT_t1fine_ranges_th%02d.txt",rangeDirectory.c_str(),threshold);
    const std::string outputRootFile = Form("scanTDCMultiCycle_bar%02d_%s_TAC%02d_th%02d.root",barID,side.c_str(),tacID,threshold);
    const std::string outputTextFile = Form("scanTDCMultiCycle_bar%02d_%s_TAC%02d_th%02d.txt",barID,side.c_str(),tacID,threshold);
    const std::string linearCorrectionDir = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string linearCorrectionFile = Form("%s/DUT_t1fine_linearCorrection_th%02d.txt",linearCorrectionDir.c_str(),threshold);
    const std::string outputPlotDir = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/mc_toy/plots_scanTDCMultipleCycle_v2";
    gSystem->mkdir(outputPlotDir.c_str(), true);

    if(t1fineStep <= 0.0)
    {
        std::cerr << "[ERROR] t1fineStep must be positive." << std::endl;
        return;
    }

    if(nCycles <= 0)
    {
        std::cerr << "[ERROR] nCycles must be positive." << std::endl;
        return;
    }

    int channelID = -1;
    if(!GetChannelID(barID,side,channelID))
    {
        std::cerr << "[ERROR] Invalid bar/side combination: " << barID << " " << side << std::endl;
        return;
    }

    TDCCalib calib;
    if(!LoadTDCCalibration(calibrationFile,chipID,channelID,tacID,branch,calib))
    {
        return;
    }

    LinearCorrection linearCorrection;
    if(!LoadLinearCorrection(linearCorrectionFile,barID,side,tacID,linearCorrection))
    {
	    return;
    }


    T1FineRange range;
    if(!LoadT1FineRange(rangeFile,barID,side,tacID,range))
    {
        return;
    }

    const double t1fineMin  = range.t1fineMin;
    const double t1fineMax  = range.t1fineMax;
    const double t1fineSpan = t1fineMax-t1fineMin;

    if(t1fineSpan <= 0.0)
    {
        std::cerr << "[ERROR] Invalid t1fine interval: [" << t1fineMin << ", " << t1fineMax << "]" << std::endl;
        return;
    }

    double qStart = 0.0;
     
    try
    {
        qStart = QFromT1fine(t1fineMin,calib);
    }
    catch(const std::exception& error)
    {
        std::cerr<< "[ERROR] Cannot evaluate qT1 at t1fineMin: "<< error.what() << std::endl;
        return;
    }
    const double qStartCorrected = ApplyLinearCorrection(qStart,linearCorrection);

    const double totalScanLength = static_cast<double>(nCycles)*t1fineSpan;
    const int maxScanIndex = static_cast<int>(std::floor(totalScanLength/t1fineStep)); //CONTROLLARE BENE QUA!!!

    std::vector<double> scanIndex;
    std::vector<double> t1fineValues;
    std::vector<double> qLocalValues;
    std::vector<double> qUnwrappedValues;
    std::vector<double> deltaQValues;
    std::vector<int> cycleValues;
    std::vector<double> deltaStepScanIndex;
    std::vector<double> deltaQConsecutive;
 
    std::vector<double> qLocalCorrectedValues;
    std::vector<double> qUnwrappedCorrectedValues;
    std::vector<double> deltaQCorrectedValues;    
    std::vector<double> deltaQConsecutiveCorrected;

    scanIndex.reserve(maxScanIndex+1);
    t1fineValues.reserve(maxScanIndex+1);
    qLocalValues.reserve(maxScanIndex+1);
    qUnwrappedValues.reserve(maxScanIndex+1);
    deltaQValues.reserve(maxScanIndex+1);
    cycleValues.reserve(maxScanIndex+1);

    qLocalCorrectedValues.reserve(maxScanIndex+1);
    qUnwrappedCorrectedValues.reserve(maxScanIndex+1);
    deltaQCorrectedValues.reserve(maxScanIndex+1);

    for(int i = 0; i <= maxScanIndex; ++i)
    {
        const double totalOffset = static_cast<double>(i)*t1fineStep;
        int cycleIndex = static_cast<int>(std::floor(totalOffset/t1fineSpan));
        const double localOffset = totalOffset-static_cast<double>(cycleIndex)*t1fineSpan;
        const double t1fine = t1fineMin+localOffset;

        double qLocal = 0.0;
        try
        {
            qLocal = QFromT1fine(t1fine,calib);
        }
        catch(const std::exception& error)
        {
            std::cerr << "[WARNING] Skipping scan point i=" << i << ": " << error.what() << std::endl;
            continue;
        }

        const double qUnwrapped = qLocal + static_cast<double>(cycleIndex)*qPeriod;
        const double deltaQ = qUnwrapped - qStart;
    
	// Linear-corrected calibration
        const double qLocalCorrected = ApplyLinearCorrection(qLocal,linearCorrection);
        const double qUnwrappedCorrected = qLocalCorrected + static_cast<double>(cycleIndex)*qPeriod;
        const double deltaQCorrected = qUnwrappedCorrected - qStartCorrected;


        scanIndex.push_back(static_cast<double>(i));
        t1fineValues.push_back(t1fine);
        qLocalValues.push_back(qLocal);
        qUnwrappedValues.push_back(qUnwrapped);
        deltaQValues.push_back(deltaQ);
        cycleValues.push_back(cycleIndex);

        qLocalCorrectedValues.push_back(qLocalCorrected);
        qUnwrappedCorrectedValues.push_back(qUnwrappedCorrected);
        deltaQCorrectedValues.push_back(deltaQCorrected);

    }

    if(scanIndex.empty())
    {
        std::cerr << "[ERROR] No valid scan points produced." << std::endl;
        return;
    }

    deltaStepScanIndex.reserve(qUnwrappedValues.size()-1);
    deltaQConsecutive.reserve(qUnwrappedValues.size()-1);

    for(std::size_t i = 0; i+1 < qUnwrappedValues.size(); ++i)
    {
        const double deltaQStep = qUnwrappedValues[i+1]-qUnwrappedValues[i];
	const double deltaQStepCorrected = qUnwrappedCorrectedValues[i+1] - qUnwrappedCorrectedValues[i];

        // Il punto è associato all'indice iniziale della coppia (i,i+1).
        deltaStepScanIndex.push_back(scanIndex[i]);
        deltaQConsecutive.push_back(deltaQStep);
	deltaQConsecutiveCorrected.push_back(deltaQStepCorrected);
    }    

    const double correctedAtXMin = linearCorrection.scale*linearCorrection.xMin + linearCorrection.offset;
    const double correctedAtXMax = linearCorrection.scale*linearCorrection.xMax + linearCorrection.offset;
  

    std::cout
        << "\n=== Multi-cycle TDC scan ===\n"
        << "bar / side / TAC       : "
        << barID << " / " << side << " / " << tacID << "\n"
        << "chip / channel         : "
        << chipID << " / " << channelID << "\n"
        << "threshold              : " << threshold << "\n"
        << "t1fine range           : ["
        << t1fineMin << ", " << t1fineMax << "]\n"
        << "t1fine span            : " << t1fineSpan << "\n"
        << "TXT qT1 at min/max     : "
        << range.qT1AtMin << " / " << range.qT1AtMax << "\n"
        << "Computed qT1 at start  : " << qStart << "\n"
        << "t1fine step            : " << t1fineStep << "\n"
        << "number of cycles       : " << nCycles << "\n"
        << "number of scan points  : " << scanIndex.size() << "\n"
        << "\n===== TDC function paraemter =====\n"
	<< "a2  :" << calib.a2 << "\n"
	<< "a1  :" << calib.a1 << "\n"
	<< "a0  :" << calib.a0 << "\n"
	<< "t0  :" << calib.t0 << "\n"
        << "\n===== Linear correction =====\n"
        << "  qT1 Min   = " << linearCorrection.xMin << "\n"
        << "  qT1 Max   = " << linearCorrection.xMax << "\n"
        << "  scale  = " << linearCorrection.scale << "\n"
        << "  offset = " << linearCorrection.offset << "\n"
        << "  corrected(qT1 Min) = " << correctedAtXMin << "\n"
        << "  corrected(qT1 Max) = " << correctedAtXMax << "\n"
	<< std::endl;


    // -- TGraph gDeltaQ: Delta qT1 [i,0] from the first one vs scan index
    TGraph* gDeltaQ = new TGraph( static_cast<int>(scanIndex.size()),scanIndex.data(),deltaQValues.data());
    gDeltaQ->SetName("gDeltaQ_vs_scanIndex");
    gDeltaQ->SetTitle(";scan index i;#DeltaqT1_{i} = qT1_{i}-qT1_{0}");
    gDeltaQ->SetMarkerStyle(20);
    gDeltaQ->SetMarkerSize(0.6);
    gDeltaQ->SetLineWidth(2);
 

    // -- TH1D hDeltaQConsecutive: histogram of the Delta qT1 [i+1,1] Consecutive
    TH1D* hDeltaQConsecutive = new TH1D("hDeltaQConsecutive",";#Delta qT1 = qT1[i+1]-qT1[i];entries",5000,-1.,1.);
    for(const double value : deltaQConsecutive) hDeltaQConsecutive->Fill(value);
    hDeltaQConsecutive->GetXaxis()->SetRangeUser(-0.1,0.1);
    
    
    // -- TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TGraph* gDeltaQConsecutive = new TGraph(static_cast<int>(deltaStepScanIndex.size()),deltaStepScanIndex.data(),deltaQConsecutive.data());
    gDeltaQConsecutive->SetName("gDeltaQConsecutive_vs_scanIndex");
    gDeltaQConsecutive->SetTitle(";scan index i;qT1[i+1]-qT1[i]");
    gDeltaQConsecutive->SetMarkerStyle(20);
    gDeltaQConsecutive->SetMarkerSize(0.8);
    gDeltaQConsecutive->SetLineWidth(2);


    // -- TGraph gT1fine: t1fine vs scan index
    TGraph* gT1fine = new TGraph(static_cast<int>(scanIndex.size()),scanIndex.data(),t1fineValues.data());
    gT1fine->SetName("gT1fine_vs_scanIndex");
    gT1fine->SetTitle(";scan index i;t1fine");
    gT1fine->SetMarkerStyle(20);
    gT1fine->SetMarkerSize(0.6);
    gT1fine->SetLineWidth(2);




    // -- TGraph gQLocal: qT1 Local vs scan index
    TGraph* gQLocal = new TGraph(static_cast<int>(scanIndex.size()),scanIndex.data(),qLocalValues.data());
    gQLocal->SetName("gQLocal_vs_scanIndex");
    gQLocal->SetTitle(";scan index i;qT1 local");
    gQLocal->SetMarkerStyle(20);
    gQLocal->SetMarkerSize(0.6);
    gQLocal->SetLineWidth(2);


    // -- TGraph gQUnwrapped: qT1 unwrapped vs scan index
    TGraph* gQUnwrapped = new TGraph(static_cast<int>(scanIndex.size()),scanIndex.data(),qUnwrappedValues.data());
    gQUnwrapped->SetName("gQUnwrapped_vs_scanIndex");
    gQUnwrapped->SetTitle(";scan index i;qT1 (continuous)");
    gQUnwrapped->SetMarkerStyle(20);
    gQUnwrapped->SetMarkerSize(0.6);
    gQUnwrapped->SetLineWidth(2);



    // -------------------------------------------------
    // Plots TDC function with linear correction applied
    // -------------------------------------------------
    
    // -- TGraph gDeltaQ: Delta qT1 [i,0] from the first one vs scan index
    TGraph* gDeltaQCorrected= new TGraph( static_cast<int>(scanIndex.size()),scanIndex.data(),deltaQCorrectedValues.data());
    gDeltaQCorrected->SetName("gDeltaQCorrected_vs_scanIndex");
    gDeltaQCorrected->SetTitle(";scan index i;#DeltaqT1_{i} = qT1_{i}-qT1_{0} (Corrected)");
    gDeltaQCorrected->SetMarkerStyle(20);
    gDeltaQCorrected->SetMarkerSize(0.6);
    gDeltaQCorrected->SetLineWidth(2);

    // -- TH1D hDeltaQConsecutive: histogram of the Delta qT1 [i+1,1] Consecutive
    TH1D* hDeltaQConsecutiveCorrected = new TH1D("hDeltaQConsecutiveCorrected",";#Delta qT1 = qT1[i+1]-qT1[i];entries",5000,-1.,1.);
    for(const double value : deltaQConsecutiveCorrected) hDeltaQConsecutiveCorrected->Fill(value);
    hDeltaQConsecutiveCorrected->GetXaxis()->SetRangeUser(-0.1,0.1);

    // -- TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TGraph* gDeltaQConsecutiveCorrected = new TGraph(static_cast<int>(deltaStepScanIndex.size()),deltaStepScanIndex.data(),deltaQConsecutiveCorrected.data());
    gDeltaQConsecutiveCorrected->SetName("gDeltaQConsecutiveCorrected_vs_scanIndex");
    gDeltaQConsecutiveCorrected->SetTitle(";scan index i;qT1[i+1]-qT1[i] (Corrected)");
    gDeltaQConsecutiveCorrected->SetMarkerStyle(20);
    gDeltaQConsecutiveCorrected->SetMarkerSize(0.8);
    gDeltaQConsecutiveCorrected->SetLineWidth(2);
    

    // -- TGraph gQLocal: qT1 Local vs scan index
    TGraph* gQLocalCorrected = new TGraph(static_cast<int>(scanIndex.size()),scanIndex.data(),qLocalCorrectedValues.data());
    gQLocalCorrected->SetName("gQLocalCorrected_vs_scanIndex");
    gQLocalCorrected->SetTitle(";scan index i;qT1 local");
    gQLocalCorrected->SetMarkerStyle(20);
    gQLocalCorrected->SetMarkerSize(0.6);
    gQLocalCorrected->SetLineWidth(2);


    // -- TGraph gQUnwrapped: qT1 unwrapped vs scan index
    TGraph* gQUnwrappedCorrected = new TGraph(static_cast<int>(scanIndex.size()),scanIndex.data(),qUnwrappedCorrectedValues.data());
    gQUnwrappedCorrected->SetName("gQUnwrappedCorrected_vs_scanIndex");
    gQUnwrappedCorrected->SetTitle(";scan index i;qT1 (continuous) (Corrected)");
    gQUnwrappedCorrected->SetMarkerStyle(20);
    gQUnwrappedCorrected->SetMarkerSize(0.6);
    gQUnwrappedCorrected->SetLineWidth(2);
    



    // -------------------------------------------------
    // Canvas
    // -------------------------------------------------
    
    // -- Canvas TGraph gDeltaQ: Delta qT1 [i,0] from the first one vs scan index 
    TCanvas* cDeltaQ =new TCanvas("cDeltaQ","Delta qT1 multi-cycle scan",1000,750);
    gDeltaQ->Draw("AP");
    DrawCMSLabel();
 
    // -- Canvas TH1D hDeltaQConsecutive: histogram of the Delta qT1 [i+1,1] Consecutive
    TCanvas* cHistoDeltaQConsecutive = new TCanvas("cHistoDeltaQConsecutive","Consecutive qT1 differences",900,700);
    cHistoDeltaQConsecutive->SetLogy(1);
    hDeltaQConsecutive->Draw();
    DrawCMSLabel();
  
    // -- Canvas TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TCanvas* cDeltaQConsecutive = new TCanvas("cDeltaQConsecutive","Consecutive qT1 differences",900,700);
    gDeltaQConsecutive->Draw("APL");
    DrawCMSLabel();

    // -- Canvas TGraph gT1fine: t1fine vs scan index
    TCanvas* cT1fine = new TCanvas("cT1fine","t1fine vs scan index",1000,750);
    gT1fine->Draw("AP");
    cT1fine->Update();

    const double xMinT1fine = gT1fine->GetXaxis()->GetXmin();
    const double xMaxT1fine = gT1fine->GetXaxis()->GetXmax();

    TLine* lineT1fineMin = new TLine(xMinT1fine,t1fineMin,xMaxT1fine,t1fineMin);
    lineT1fineMin->SetLineStyle(2);
    lineT1fineMin->SetLineWidth(2);
    lineT1fineMin->SetLineColor(kRed);
    lineT1fineMin->Draw("SAME");
 
    TLine* lineT1fineMax = new TLine(xMinT1fine,t1fineMax,xMaxT1fine,t1fineMax);
    lineT1fineMax->SetLineStyle(2);
    lineT1fineMax->SetLineWidth(2);
    lineT1fineMax->SetLineColor(kRed);
    lineT1fineMax->Draw("SAME");
    DrawCMSLabel();


    // -- Canvas TGraph gQLocal: qT1 Local vs scan index
    TCanvas* cgQLocal = new TCanvas("cgQLocal","qT1 local vs scan index",1000,750);
    gQLocal->Draw("AP");
    cgQLocal->Update();

    const double xMinqT1 = gQLocal->GetXaxis()->GetXmin();
    const double xMaxqT1 = gQLocal->GetXaxis()->GetXmax();
    
    TLine* lineqT1Min = new TLine(xMinqT1,0.5,xMaxqT1,0.5);
    lineqT1Min->SetLineStyle(2);
    lineqT1Min->SetLineWidth(2);
    lineqT1Min->SetLineColor(kRed);
    lineqT1Min->Draw("SAME");

    TLine* lineqT1Max = new TLine(xMinqT1,1.5,xMaxqT1,1.5);
    lineqT1Max->SetLineStyle(2);
    lineqT1Max->SetLineWidth(2);
    lineqT1Max->SetLineColor(kRed);
    lineqT1Max->Draw("SAME");
    DrawCMSLabel();

    // -- Canvas TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TCanvas* c_qT1_unwrapped_vs_scanID = new TCanvas("c_qT1_unwrapped_vs_scanID","qT1 unwrapped vs scan index",900,700);
    gQUnwrapped->Draw("APL");
    DrawCMSLabel();



    // CORRRECTED

    // -- Canvas TGraph gDeltaQ: Delta qT1 [i,0] from the first one vs scan index 
    TCanvas* cDeltaQCorrected =new TCanvas("cDeltaQCorrected","Delta qT1 multi-cycle scan (Corrected)",1000,750);
    gDeltaQCorrected->Draw("AP");
    DrawCMSLabel();

    // -- Canvas TH1D hDeltaQConsecutive: histogram of the Delta qT1 [i+1,1] Consecutive
    TCanvas* cHistoDeltaQConsecutiveCorrected = new TCanvas("cHistoDeltaQConsecutiveCorrected","Consecutive qT1 differences (Corrected)",900,700);
    cHistoDeltaQConsecutiveCorrected->SetLogy(1);
    hDeltaQConsecutiveCorrected->Draw();
    DrawCMSLabel();

    // -- Canvas TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TCanvas* cDeltaQConsecutiveCorrected = new TCanvas("cDeltaQConsecutiveCorrected","Consecutive qT1 differences (Corrected)",900,700);
    gDeltaQConsecutiveCorrected->Draw("APL");
    DrawCMSLabel();


    // -- Canvas TGraph gQLocal: qT1 Local vs scan index
    TCanvas* cgQLocalCorrected = new TCanvas("cgQLocalCorrected","qT1 local vs scan index (Corrected)",1000,750);
    gQLocalCorrected->Draw("AP");
    cgQLocalCorrected->Update();

    const double xMinqT1Corrected = gQLocalCorrected->GetXaxis()->GetXmin();
    const double xMaxqT1Corrected = gQLocalCorrected->GetXaxis()->GetXmax();

    TLine* lineqT1MinCorrected = new TLine(xMinqT1Corrected,0.5,xMaxqT1Corrected,0.5);
    lineqT1MinCorrected->SetLineStyle(2);
    lineqT1MinCorrected->SetLineWidth(2);
    lineqT1MinCorrected->SetLineColor(kRed);
    lineqT1MinCorrected->Draw("SAME");

    TLine* lineqT1MaxCorrected = new TLine(xMinqT1Corrected,1.5,xMaxqT1Corrected,1.5);
    lineqT1MaxCorrected->SetLineStyle(2);
    lineqT1MaxCorrected->SetLineWidth(2);
    lineqT1MaxCorrected->SetLineColor(kRed);
    lineqT1MaxCorrected->Draw("SAME");
    DrawCMSLabel();

    // -- Canvas TGraph gDeltaQConsecutive: Delta qT1 [i+1,1] Consecutive vs scan index
    TCanvas* c_qT1_unwrapped_vs_scanIDCorrected = new TCanvas("c_qT1_unwrapped_vs_scanIDCorrected","qT1 unwrapped vs scan index (Corrected)",900,700);
    gQUnwrappedCorrected->Draw("APL");
    DrawCMSLabel();


/*

    std::ofstream outputText(outputTextFile);
    if(!outputText.is_open())
    {
        std::cerr<< "[WARNING] Cannot create text output file: "<< outputTextFile << std::endl;
    }
    else
    {
        outputText
            << "# i"
            << "\tcycle"
            << "\tt1fine"
            << "\tqLocal"
            << "\tqUnwrapped"
            << "\tdeltaQ\n";

        outputText << std::setprecision(12);

        for(std::size_t i = 0; i < scanIndex.size(); ++i)
        {
            outputText
                << static_cast<long long>(scanIndex[i]) << "\t"
                << cycleValues[i] << "\t"
                << t1fineValues[i] << "\t"
                << qLocalValues[i] << "\t"
                << qUnwrappedValues[i] << "\t"
                << deltaQValues[i] << "\n";
        }

        outputText.close();
    }

    TFile* outputFile = TFile::Open(outputRootFile.c_str(),"RECREATE");

    if(!outputFile || outputFile->IsZombie())
    {
        std::cerr << "[ERROR] Cannot create ROOT output file: " << outputRootFile << std::endl;
        return;
    }

    gDeltaQ->Write();
    gT1fine->Write();
    gQLocal->Write();
    gQUnwrapped->Write();

    cDeltaQ->Write();
    cDiagnostics->Write();

    outputFile->Close();
 */
    cDeltaQ->SaveAs(Form("%s/DeltaQ_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cHistoDeltaQConsecutive ->SaveAs(Form("%s/HistoDeltaQConsecutive_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cDeltaQConsecutive ->SaveAs(Form("%s/DeltaQConsecutive_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cT1fine->SaveAs(Form("%s/T1fine_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cgQLocal->SaveAs(Form("%s/gQLocal_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    c_qT1_unwrapped_vs_scanID->SaveAs(Form("%s/qT1_unwrapped_vs_scanID_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));

    cDeltaQCorrected->SaveAs(Form("%s/DeltaQCorrected_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cHistoDeltaQConsecutiveCorrected ->SaveAs(Form("%s/HistoDeltaQConsecutiveCorrected_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cDeltaQConsecutiveCorrected ->SaveAs(Form("%s/DeltaQConsecutiveCorrected_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    cgQLocalCorrected->SaveAs(Form("%s/gQLocalCorrected_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));
    c_qT1_unwrapped_vs_scanIDCorrected->SaveAs(Form("%s/qT1_unwrapped_vs_scanIDCorrected_bar%02d_%s_TAC%02d_th%02d.pdf",outputPlotDir.c_str(),barID,side.c_str(),tacID,threshold));


std::cout << "[OK] Plots saved in: " << outputPlotDir << std::endl;

}
