#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace DUTOnlyToy
{
    constexpr double kClockPeriodPs = 6250.0;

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

    struct LinearCorrection
    {
        int barID = -1;
        std::string side;
        int tacID = -1;

        double qRawMin = 0.0;
        double qRawMax = 0.0;
        double scale   = 1.0;
        double offset  = 0.0;

        bool valid = false;
    };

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

    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr << "[ERROR] Cannot open TDC calibration file: "<< fileName << std::endl;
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

        std::cerr << "[ERROR] Calibration not found for:"
                  << " chipID=" << chipID
                  << " channelID=" << channelID
                  << " tacID=" << tacID
                  << " branch=" << branch
                  << std::endl;

        return false;
    }

//----------------------------------------------------------------------------------------    

    bool LoadLinearCorrection(const std::string& fileName,
                              const int requestedBarID,
                              const std::string& requestedSide,
                              const int requestedTacID,
                              LinearCorrection& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr << "[ERROR] Cannot open linear-correction file: "
                      << fileName << std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front() == '#')
                continue;

            std::stringstream ss(line);
            LinearCorrection c;

            ss >> c.barID
               >> c.side
               >> c.tacID
               >> c.qRawMin
               >> c.qRawMax
               >> c.scale
               >> c.offset;

            if(ss.fail())
                continue;

            if(c.barID == requestedBarID &&
               c.side  == requestedSide &&
               c.tacID == requestedTacID)
            {
                c.valid = true;
                selected = c;
                return true;
            }
        }

        std::cerr << "[ERROR] Linear correction not found for bar="
                  << requestedBarID
                  << ", side=" << requestedSide
                  << ", TAC=" << requestedTacID
                  << std::endl;
        return false;
    }

//----------------------------------------------------------------------------------------

    double ApplyLinearCorrection(const double qRaw,
                                 const LinearCorrection& c)
    {
        return c.scale*qRaw + c.offset;
    }

//----------------------------------------------------------------------------------------

    double RemoveLinearCorrection(const double qCorrected,
                                  const LinearCorrection& c)
    {
        if(std::abs(c.scale) < 1.e-14)
            throw std::runtime_error(
                "Invalid linear correction: scale is zero."
            );

        return (qCorrected-c.offset)/c.scale;
    }

//----------------------------------------------------------------------------------------

    double T1fineFromQ(const double q, const TDCCalib& c)
    {
        return c.a0 + c.a1*q + c.a2*q*q;
    }

//----------------------------------------------------------------------------------------

    double QFromT1fine(const double t1fine, const TDCCalib& c)
    {
        if(std::abs(c.a2) < 1.e-14)
        {
            if(std::abs(c.a1) < 1.e-14)
                throw std::runtime_error(
                    "Invalid calibration: both a1 and a2 are zero."
                );

            return (t1fine-c.a0)/c.a1;
        }

        const double discriminant =c.a1*c.a1 - 4.0*c.a2*(c.a0-t1fine);

        if(discriminant < 0.0)
        {
            throw std::runtime_error(Form("Negative discriminant for t1fine=%.6f: %.8g",t1fine, discriminant));
        }

        // Same inverse branch used in the user's TDC-calibration plotting macro.
        return (-c.a1 + std::sqrt(discriminant))/(2.0*c.a2);
    }

//----------------------------------------------------------------------------------------

    int FirstPopulatedBin(const TH1* h)
    {
        for(int bin = 1; bin <= h->GetNbinsX(); ++bin)
        {
            if(h->GetBinContent(bin) > 0.0)
                return bin;
        }
        return -1;
    }

//----------------------------------------------------------------------------------------    

    int LastPopulatedBin(const TH1* h)
    {
        for(int bin = h->GetNbinsX(); bin >= 1; --bin)
        {
            if(h->GetBinContent(bin) > 0.0)
                return bin;
        }
        return -1;
    }

//----------------------------------------------------------------------------------------

    double UseBinCenter(const TH1* h, const double value)
    {
        int bin = h->GetXaxis()->FindFixBin(value);
        bin = std::max(1,std::min(bin,h->GetNbinsX()));
        return h->GetXaxis()->GetBinCenter(bin);
    }

}


// =============================================================================
// DUT-only Toy Monte Carlo
//
// The true variable is a physical time interval. The corresponding ideal phase
// is represented by qCorrected in [0.5,1.5]. The nominal TDC parabola is the
// measured raw response. The same generated t1fine pair is reconstructed with:
//
//   base:      t1fine -> qRaw
//   corrected: t1fine -> qRaw -> scale*qRaw + offset
//
// This isolates the timing distortion caused by the imperfect raw qT1 range,
// both inside a cycle and across a TCoarse transition.
// =============================================================================
void toyMC_TDC_DUT_only(Long64_t nToyEvents = 1000000,int randomSeed = 12345)
{
    using namespace DUTOnlyToy;

    gStyle->SetOptStat(0);

    // -------------------------------------------------------------------------
    // HARDCODED USER CONFIGURATION
    // -------------------------------------------------------------------------
    const int dutBarID = 8;
    const std::string dutSide = "L";
    const int dutTacID = 1;

    const int dutChipID = 7;
    const int tdcBranch = 1;

    const double vov = 3.00;
    const int threshold = 10;

    // Constant true time interval between hit 1 and hit 2.
    // It must be smaller than one clock period for the present one-wrap model.
    const double deltaTimeTruePs = 100.0;

    // Clean calibration-only test: keep false.
    // Set true only in a second study to add t1fine discretisation.
    const bool quantizeT1fineToBinCenter = false;

    // Ideal physical qT1 coordinate: exactly one clock cycle.
    const double qCorrectedMin = 0.5;
    const double qCorrectedMax = 1.5;
    const double qCorrectedPeriod = qCorrectedMax-qCorrectedMin;

    const std::string calibrationFile ="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string linearCorrectionFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/""linear_transformation_DUT/DUT_t1fine_linearCorrection_th%02d.txt",threshold);
    const std::string inputRootFile ="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/with_moreDataClass_channelID/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_base.root";
    const std::string inputHistogramName = Form("h1_t1fineDUT_%s_bar%02d_Vov%.2f_th%02d_TACID_%02d",dutSide.c_str(),dutBarID,vov,threshold,dutTacID);
    const std::string outputRootFile = Form("toyMC_TDC_DUTonly_bar%02d_%s_TAC%02d_dt%.0fps.root",dutBarID,dutSide.c_str(),dutTacID,deltaTimeTruePs);

    // -------------------------------------------------------------------------
    // Basic checks
    // -------------------------------------------------------------------------
    if(deltaTimeTruePs <= 0.0 ||deltaTimeTruePs >= kClockPeriodPs)
    {
        std::cerr<< "[ERROR] deltaTimeTruePs must be in the interval (0,6250) ps."<< std::endl;
        return;
    }

    int dutChannelID = -1;
    if(!GetChannelID(dutBarID,dutSide,dutChannelID))
    {
        std::cerr << "[ERROR] Invalid DUT bar/side combination: bar "<< dutBarID << ", side " << dutSide << std::endl;
        return;
    }

    TDCCalib tdcCalib;
    if(!LoadTDCCalibration(calibrationFile,dutChipID,dutChannelID,dutTacID,tdcBranch,tdcCalib))
    {
        return;
    }

    LinearCorrection correction;
    if(!LoadLinearCorrection(linearCorrectionFile,dutBarID,dutSide,dutTacID,correction))
    {
        return;
    }

    TFile* inputFile = TFile::Open(inputRootFile.c_str(),"READ");
    if(!inputFile || inputFile->IsZombie())
    {
        std::cerr << "[ERROR] Cannot open ROOT file: "<< inputRootFile << std::endl;
        return;
    }

    TH1* hInputOriginal = dynamic_cast<TH1*>(inputFile->Get(inputHistogramName.c_str()));

    if(!hInputOriginal)
    {
        std::cerr << "[ERROR] Cannot find TH1: "<< inputHistogramName<< " in " << inputRootFile << std::endl;
        inputFile->Close();
        return;
    }

    TH1* hInput =dynamic_cast<TH1*>(hInputOriginal->Clone("hInputT1fineDUT"));
    hInput->SetDirectory(nullptr);
    inputFile->Close();

    if(hInput->Integral(1,hInput->GetNbinsX()) <= 0.0)
    {
        std::cerr << "[ERROR] Input t1fine histogram is empty." << std::endl;
        return;
    }

    const double qRawMin = std::min(correction.qRawMin,correction.qRawMax);
    const double qRawMax = std::max(correction.qRawMin,correction.qRawMax);
    const double qRawSpan = qRawMax-qRawMin;
    const double deltaQTrue = deltaTimeTruePs/kClockPeriodPs;
    const double expectedSameCoarseResidualPs = deltaTimeTruePs*(1.0/correction.scale-1.0);
    const double expectedBoundaryExtraPs = (1.0-qRawSpan)*kClockPeriodPs;

    std::cout
        << "\n=== DUT-only physical-time Toy configuration ===\n"
        << "Input ROOT file       : " << inputRootFile << "\n"
        << "Input TH1             : " << inputHistogramName << "\n"
        << "Calibration TSV       : " << calibrationFile << "\n"
        << "Linear correction     : " << linearCorrectionFile << "\n\n"
        << "DUT bar/side          : " << dutBarID << " " << dutSide << "\n"
        << "chip/channel          : " << dutChipID << " / " << dutChannelID << "\n"
        << "TAC / branch          : " << dutTacID << " / " << tdcBranch << "\n"
        << "True Delta t          : " << deltaTimeTruePs << " ps\n"
        << "True corrected Delta q: " << deltaQTrue << "\n"
        << "Quantise t1fine       : "
        << (quantizeT1fineToBinCenter ? "yes" : "no") << "\n\n"
        << "Raw q range           : [" << qRawMin << ", " << qRawMax << "]\n"
        << "Raw q span            : " << qRawSpan << "\n"
        << "Linear scale          : " << correction.scale << "\n"
        << "Linear offset         : " << correction.offset << "\n"
        << "Corrected endpoints   : "
        << ApplyLinearCorrection(qRawMin,correction) << " / "
        << ApplyLinearCorrection(qRawMax,correction) << "\n\n"
        << "Expected base residual (same coarse): "
        << expectedSameCoarseResidualPs << " ps\n"
        << "Expected extra boundary effect      : "
        << expectedBoundaryExtraPs << " ps\n"
        << std::endl;

    // -------------------------------------------------------------------------
    // Histograms
    // -------------------------------------------------------------------------
    const double timeWindowHalfWidth = std::max(100.0,0.20*deltaTimeTruePs);

    auto* hT1finePair = new TH2D("hT1finePair",";t1fine_{1};t1fine_{2}",hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax(),hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax());

    auto* hQPair = new TH2D("hQPair",";q_{1,true}^{corr};q_{2,true}^{corr}",500,qCorrectedMin,qCorrectedMax,500,qCorrectedMin,qCorrectedMax);

    auto* hDeltaTBase = new TH1D("hDeltaTBase",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-timeWindowHalfWidth,deltaTimeTruePs+timeWindowHalfWidth);

    auto* hDeltaTCorrected = new TH1D("hDeltaTCorrected",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);
 
    auto* hErrorBase = new TH1D("hErrorBase",";#Deltat_{reco}-#Deltat_{true} [ps];Events",800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);
 
    auto* hErrorCorrected = new TH1D("hErrorCorrected",";#Deltat_{reco}-#Deltat_{true} [ps];Events",800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);
  
    auto* hDeltaTBaseSame = new TH1D("hDeltaTBaseSameCoarse",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);   

    auto* hDeltaTBaseJump = new TH1D("hDeltaTBaseCoarseJump",";#Deltat_{reco} [ps];Events",800, deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);  

    auto* hErrorBaseVsQ1 = new TH2D("hErrorBaseVsQ1",";q_{1,true}^{corr};#Deltat_{reco}-#Deltat_{true} [ps]",500,qCorrectedMin,qCorrectedMax,800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);  

    auto* hErrorVsT1fine1 = new TH2D("hErrorVsT1fine1",";t1fine_{1};#Deltat_{reco}-#Deltat_{true} [ps]",hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax(),800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);

    auto* hErrorVsT1fine2 = new TH2D("hErrorVsT1fine2",";t1fine_{2};#Deltat_{reco}-#Deltat_{true} [ps]",hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax(),800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);

    auto* hEventClass = new TH1D("hEventClass",";Event class;Events",2,-0.5,1.5);
    hEventClass->GetXaxis()->SetBinLabel(1,"same coarse");
    hEventClass->GetXaxis()->SetBinLabel(2,"coarse jump +1");

    // -------------------------------------------------------------------------
    // Toy loop
    // -------------------------------------------------------------------------
    TRandom3 random(randomSeed);
    gRandom = &random;

    Long64_t nSame = 0;
    Long64_t nJump = 0;
    Long64_t nRejected = 0;

    auto* hDeltaTCorrectedSame = new TH1D("hDeltaTCorrectedSameCoarse",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);
    
    auto* hDeltaTCorrectedJump = new TH1D("hDeltaTCorrectedCoarseJump",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);
  
    for(Long64_t iEvent = 0; iEvent < nToyEvents; ++iEvent)
    {
        // First measured code sampled from data.
        double t1fine1 = hInput->GetRandom();

        if(quantizeT1fineToBinCenter)
            t1fine1 = UseBinCenter(hInput,t1fine1);

        double q1RawTrue = 0.0;
        double q1CorrectedTrue = 0.0;

        try
        {
            q1RawTrue = QFromT1fine(t1fine1,tdcCalib);
            q1CorrectedTrue = ApplyLinearCorrection(q1RawTrue,correction);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        if(q1CorrectedTrue < qCorrectedMin || q1CorrectedTrue > qCorrectedMax)
        {
            ++nRejected;
            continue;
        }

        // Second physical hit exactly DeltaT_true later.
        double q2CorrectedTrue = q1CorrectedTrue - deltaQTrue;
        int deltaTCoarse = 0;

        if(q2CorrectedTrue < qCorrectedMin)
        {
            q2CorrectedTrue += qCorrectedPeriod;
            deltaTCoarse = 1;
        }

        double q2RawTrue = 0.0;
        double t1fine2 = 0.0;

        try
        {
            q2RawTrue = RemoveLinearCorrection(q2CorrectedTrue,correction);
            t1fine2 = T1fineFromQ(q2RawTrue,tdcCalib);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        if(quantizeT1fineToBinCenter)
            t1fine2 = UseBinCenter(hInput,t1fine2);

        double q1RawReco = 0.0;
        double q2RawReco = 0.0;

        try
        {
            q1RawReco = QFromT1fine(t1fine1,tdcCalib);
            q2RawReco = QFromT1fine(t1fine2,tdcCalib);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        const double q1CorrectedReco = ApplyLinearCorrection(q1RawReco,correction);
        const double q2CorrectedReco = ApplyLinearCorrection(q2RawReco,correction);
        const double deltaTBase = (static_cast<double>(deltaTCoarse) - q2RawReco+q1RawReco)*kClockPeriodPs;
        const double deltaTCorrected = (static_cast<double>(deltaTCoarse) - q2CorrectedReco+q1CorrectedReco)*kClockPeriodPs;
        const double errorBase = deltaTBase-deltaTimeTruePs;
        const double errorCorrected = deltaTCorrected-deltaTimeTruePs;

        hT1finePair->Fill(t1fine1,t1fine2);
        hQPair->Fill(q1CorrectedTrue,q2CorrectedTrue);

        hDeltaTBase->Fill(deltaTBase);
        hDeltaTCorrected->Fill(deltaTCorrected);

        hErrorBase->Fill(errorBase);
        hErrorCorrected->Fill(errorCorrected);

        hErrorBaseVsQ1->Fill(q1CorrectedTrue,errorBase);
        hErrorVsT1fine1->Fill(t1fine1,errorBase);
        hErrorVsT1fine2->Fill(t1fine2,errorBase);

        hEventClass->Fill(deltaTCoarse);

        if(deltaTCoarse == 0)
        {
            ++nSame;
            hDeltaTBaseSame->Fill(deltaTBase);
            hDeltaTCorrectedSame->Fill(deltaTCorrected);
        }
        else
        {
            ++nJump;
            hDeltaTBaseJump->Fill(deltaTBase);
            hDeltaTCorrectedJump->Fill(deltaTCorrected);
        }
    }

    auto* pErrorBaseVsQ1 =hErrorBaseVsQ1->ProfileX("pErrorBaseVsQ1");
    auto* pErrorVsT1fine1 =hErrorVsT1fine1->ProfileX("pErrorVsT1fine1");
    auto* pErrorVsT1fine2 =hErrorVsT1fine2->ProfileX("pErrorVsT1fine2");

    // -------------------------------------------------------------------------
    // Summary
    // -------------------------------------------------------------------------
    std::cout
        << "=== Toy summary ===\n"
        << "Requested events      : " << nToyEvents << "\n"
        << "Accepted same coarse  : " << nSame << "\n"
        << "Accepted coarse jump  : " << nJump << "\n"
        << "Rejected events       : " << nRejected << "\n\n"
        << "Base calibration:\n"
        << "  mean Delta t        : " << hDeltaTBase->GetMean() << " ps\n"
        << "  mean error          : " << hErrorBase->GetMean() << " ps\n"
        << "  RMS error           : " << hErrorBase->GetRMS() << " ps\n\n"
        << "Linear-corrected calibration:\n"
        << "  mean Delta t        : " << hDeltaTCorrected->GetMean() << " ps\n"
        << "  mean error          : " << hErrorCorrected->GetMean() << " ps\n"
        << "  RMS error           : " << hErrorCorrected->GetRMS() << " ps\n";

    if(hDeltaTBaseSame->GetEntries() > 0)
    {
        std::cout << "  same-coarse mean    : " << hDeltaTBaseSame->GetMean() << " ps\n";
    }

    if(hDeltaTBaseJump->GetEntries() > 0)
    {
        std::cout<< "  coarse-jump mean    : " << hDeltaTBaseJump->GetMean() << " ps\n";
    }

    if(hDeltaTBaseSame->GetEntries() > 0 && hDeltaTBaseJump->GetEntries() > 0)
    {
        std::cout<< "  base jump - same    : "
                 << hDeltaTBaseJump->GetMean()-hDeltaTBaseSame->GetMean()
                 << " ps\n";
    }

    if(hDeltaTCorrectedSame->GetEntries() > 0)
    {
        std::cout << "  corrected same mean : "
                  << hDeltaTCorrectedSame->GetMean() << " ps\n";
    }

    if(hDeltaTCorrectedJump->GetEntries() > 0)
    {
        std::cout << "  corrected jump mean : "
                  << hDeltaTCorrectedJump->GetMean() << " ps\n";
    }

    if(hDeltaTCorrectedSame->GetEntries() > 0 &&
       hDeltaTCorrectedJump->GetEntries() > 0)
    {
        std::cout << "  corrected jump-same : "
                  << hDeltaTCorrectedJump->GetMean()
                    -hDeltaTCorrectedSame->GetMean()
                  << " ps\n";
    }

    std::cout << std::endl;

    // -------------------------------------------------------------------------
    // Canvases
    // -------------------------------------------------------------------------
    auto* cInputAndPairs = new TCanvas("cInputAndPairs","Input and generated pairs",1500,500);cInputAndPairs->Divide(3,1);

    cInputAndPairs->cd(1);
    hInput->SetTitle("Measured DUT t1fine;t1fine;Entries");
    hInput->Draw("HIST");

    cInputAndPairs->cd(2);
    hT1finePair->SetTitle("Generated constant-time pairs;t1fine_{1};t1fine_{2}");
    hT1finePair->Draw("COLZ");

    cInputAndPairs->cd(3);
    hQPair->SetTitle("True corrected-q pairs;q_{1,true}^{corr};q_{2,true}^{corr}");
    hQPair->Draw("COLZ");

    auto* cDeltaT = new TCanvas("cDeltaT","Reconstructed constant interval",900,700);

    hDeltaTBase->SetLineWidth(2);
    hDeltaTCorrected->SetLineWidth(2);

    const double maxDeltaT = std::max(hDeltaTBase->GetMaximum(),hDeltaTCorrected->GetMaximum());

    hDeltaTBase->SetMaximum(1.20*maxDeltaT);
    hDeltaTBase->Draw("HIST");
    hDeltaTCorrected->Draw("HIST SAME");

    auto* trueTimeLine = new TLine(deltaTimeTruePs,0.0,deltaTimeTruePs,1.20*maxDeltaT);
    trueTimeLine->SetLineStyle(2);
    trueTimeLine->SetLineWidth(2);
    trueTimeLine->Draw("SAME");

    auto* legendDeltaT = new TLegend(0.55,0.72,0.88,0.88);
    legendDeltaT->SetBorderSize(0);
    legendDeltaT->AddEntry(hDeltaTBase,"Base TDC calibration","l");
    legendDeltaT->AddEntry(hDeltaTCorrected,"Linear-corrected calibration","l");
    legendDeltaT->AddEntry(trueTimeLine,"True interval","l");
    legendDeltaT->Draw();

    auto* cSameVsJump = new TCanvas("cSameVsJump","Same coarse versus jump",900,700);

    hDeltaTBaseSame->SetLineWidth(2);
    hDeltaTBaseJump->SetLineWidth(2);

    const double maxClass = std::max(hDeltaTBaseSame->GetMaximum(),hDeltaTBaseJump->GetMaximum());

    hDeltaTBaseSame->SetMaximum(1.20*maxClass);
    hDeltaTBaseSame->Draw("HIST");
    hDeltaTBaseJump->Draw("HIST SAME");

    auto* legendClass = new TLegend(0.55,0.72,0.88,0.88);
    legendClass->SetBorderSize(0);
    legendClass->AddEntry(hDeltaTBaseSame,"Same TCoarse","l");
    legendClass->AddEntry(hDeltaTBaseJump,"#DeltaTCoarse = +1","l");
    legendClass->Draw();

    auto* cErrorProfiles = new TCanvas("cErrorProfiles","Calibration error profiles",1500,500);
    cErrorProfiles->Divide(3,1);

    cErrorProfiles->cd(1);
    hErrorBaseVsQ1->Draw("COLZ");
    pErrorBaseVsQ1->SetLineWidth(2);
    pErrorBaseVsQ1->Draw("SAME");

    cErrorProfiles->cd(2);
    hErrorVsT1fine1->Draw("COLZ");
    pErrorVsT1fine1->SetLineWidth(2);
    pErrorVsT1fine1->Draw("SAME");

    cErrorProfiles->cd(3);
    hErrorVsT1fine2->Draw("COLZ");
    pErrorVsT1fine2->SetLineWidth(2);
    pErrorVsT1fine2->Draw("SAME");

    // -------------------------------------------------------------------------
    // Save
    // -------------------------------------------------------------------------
    TFile* outputFile = TFile::Open(outputRootFile.c_str(),"RECREATE");
    if(!outputFile || outputFile->IsZombie())
    {
        std::cerr << "[ERROR] Cannot create output file: " << outputRootFile << std::endl;
        return;
    }

    hInput->Write();

    hT1finePair->Write();
    hQPair->Write();

    hDeltaTBase->Write();
    hDeltaTCorrected->Write();
    hErrorBase->Write();
    hErrorCorrected->Write();

    hDeltaTBaseSame->Write();
    hDeltaTBaseJump->Write();
    hDeltaTCorrectedSame->Write();
    hDeltaTCorrectedJump->Write();
    hEventClass->Write();

    hErrorBaseVsQ1->Write();
    hErrorVsT1fine1->Write();
    hErrorVsT1fine2->Write();

    pErrorBaseVsQ1->Write();
    pErrorVsT1fine1->Write();
    pErrorVsT1fine2->Write();

    cInputAndPairs->Write();
    cDeltaT->Write();
    cSameVsJump->Write();
    cErrorProfiles->Write();

    outputFile->Close();
    std::cout << "[OK] Output written to: " << outputRootFile << std::endl;
}
