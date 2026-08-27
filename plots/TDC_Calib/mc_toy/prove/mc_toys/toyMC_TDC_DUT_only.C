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

    double T1fineFromQ(const double q, const TDCCalib& c)
    {
        return c.a0 + c.a1*q + c.a2*q*q;
    }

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

    int FirstPopulatedBin(const TH1* h)
    {
        for(int bin = 1; bin <= h->GetNbinsX(); ++bin)
        {
            if(h->GetBinContent(bin) > 0.0)
                return bin;
        }
        return -1;
    }

    int LastPopulatedBin(const TH1* h)
    {
        for(int bin = h->GetNbinsX(); bin >= 1; --bin)
        {
            if(h->GetBinContent(bin) > 0.0)
                return bin;
        }
        return -1;
    }

    double UseBinCenter(const TH1* h, const double value)
    {
        int bin = h->GetXaxis()->FindFixBin(value);
        bin = std::max(1,std::min(bin,h->GetNbinsX()));
        return h->GetXaxis()->GetBinCenter(bin);
    }

    TDCCalib MakeRecoCalibration(const TDCCalib& nominal,const double deltaA0,const double relativeA1,const double relativeA2)
    {
        TDCCalib reco = nominal;
        reco.a0 = nominal.a0 + deltaA0;
        reco.a1 = nominal.a1*(1.0+relativeA1);
        reco.a2 = nominal.a2*(1.0+relativeA2);
        return reco;
    }
}


// =============================================================================
// DUT-only Toy Monte Carlo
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

    // qT1 is periodic over one clock cycle.
    const double qPeriod = 1.0;

    // Use the centre of the corresponding t1fine histogram bin, both for the
    // sampled first hit and for the generated second hit.
    const bool quantizeT1fineToBinCenter = true;

    // -------------------------------------------------------------------------
    // Imperfect reconstruction calibration.
    //
    // Generation uses the nominal TSV calibration.
    // Reconstruction is performed both with:
    //   1) the nominal calibration;
    //   2) a deliberately perturbed calibration.
    //
    // Set all three values to zero to recover the ideal case.
    // -------------------------------------------------------------------------
    const double recoDeltaA0    = 0.0;    // absolute shift in a0
    const double recoRelativeA1 = 0.002;  // e.g. 0.002 = +0.2%
    const double recoRelativeA2 = 0.0;    // relative variation of a2

    const std::string calibrationFile ="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    const std::string inputRootFile ="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";
 
    const std::string inputHistogramName = Form(
        "h1_t1fineDUT_%s_bar%02d_Vov%.2f_th%02d_TACID_%02d",
        dutSide.c_str(),
        dutBarID,
        vov,
        threshold,
        dutTacID);

    const std::string outputRootFile = Form(
        "toyMC_TDC_DUTonly_bar%02d_%s_TAC%02d_dt%.0fps.root",
        dutBarID,
        dutSide.c_str(),
        dutTacID,
        deltaTimeTruePs);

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

    TDCCalib trueCalib;
    if(!LoadTDCCalibration(calibrationFile,dutChipID,dutChannelID,dutTacID,tdcBranch,trueCalib))
    {
        return;
    }

    const TDCCalib recoCalib =MakeRecoCalibration(trueCalib,recoDeltaA0,recoRelativeA1,recoRelativeA2);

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

    const int firstBin = FirstPopulatedBin(hInput);
    const int lastBin  = LastPopulatedBin(hInput);

    if(firstBin < 0 || lastBin < 0)
    {
        std::cerr << "[ERROR] No populated regular bins in input histogram."<< std::endl;
        return;
    }

    const double t1fineEdgeA =hInput->GetXaxis()->GetBinCenter(firstBin);
    const double t1fineEdgeB =hInput->GetXaxis()->GetBinCenter(lastBin);
    double qEdgeA = 0.0;
    double qEdgeB = 0.0;

    try
    {
        qEdgeA = QFromT1fine(t1fineEdgeA,trueCalib);
        qEdgeB = QFromT1fine(t1fineEdgeB,trueCalib);
    }
    catch(const std::exception& error)
    {
        std::cerr << "[ERROR] Cannot infer q range from TH1: "<< error.what() << std::endl;
        return;
    }

    const double qMin = std::min(qEdgeA,qEdgeB);
    const double qMax = std::max(qEdgeA,qEdgeB);
    const double deltaQTrue = deltaTimeTruePs/kClockPeriodPs;

    std::cout
        << "\n=== DUT-only Toy configuration ===\n"
        << "Input ROOT file : " << inputRootFile << "\n"
        << "Input TH1       : " << inputHistogramName << "\n"
        << "Calibration TSV : " << calibrationFile << "\n\n"
        << "DUT bar/side    : " << dutBarID << " " << dutSide << "\n"
        << "chip/channel    : " << dutChipID << " / " << dutChannelID << "\n"
        << "TAC / branch    : " << dutTacID << " / " << tdcBranch << "\n"
        << "Nominal calib   : t0=" << trueCalib.t0
        << " a0=" << trueCalib.a0
        << " a1=" << trueCalib.a1
        << " a2=" << trueCalib.a2 << "\n"
        << "Reco calib      : t0=" << recoCalib.t0
        << " a0=" << recoCalib.a0
        << " a1=" << recoCalib.a1
        << " a2=" << recoCalib.a2 << "\n\n"
        << "Populated t1fine range : ["
        << t1fineEdgeA << ", " << t1fineEdgeB << "]\n"
        << "Inferred q range       : ["
        << qMin << ", " << qMax << "]\n"
        << "True Delta t           : "
        << deltaTimeTruePs << " ps\n"
        << "True Delta q           : "
        << deltaQTrue << "\n"
        << "q wrapping period      : "
        << qPeriod << "\n"
        << std::endl;

    // -------------------------------------------------------------------------
    // Histograms
    // -------------------------------------------------------------------------
    const double timeWindowHalfWidth = std::max(100.0,0.20*deltaTimeTruePs);

    auto* hT1finePair = new TH2D("hT1finePair",";t1fine_{1};t1fine_{2}",hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax(),hInput->GetNbinsX(),hInput->GetXaxis()->GetXmin(),hInput->GetXaxis()->GetXmax());

    auto* hQPair = new TH2D("hQPair",";q_{1,true};q_{2,true}",500,qMin,qMax,500,qMin,qMax);

    auto* hDeltaTPerfect = new TH1D("hDeltaTPerfect",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-timeWindowHalfWidth,deltaTimeTruePs+timeWindowHalfWidth);

    auto* hDeltaTImperfect = new TH1D("hDeltaTImperfect",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);
 
    auto* hErrorPerfect = new TH1D("hErrorPerfect",";#Deltat_{reco}-#Deltat_{true} [ps];Events",800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);
 
    auto* hErrorImperfect = new TH1D("hErrorImperfect",";#Deltat_{reco}-#Deltat_{true} [ps];Events",800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);
  
    auto* hDeltaTSame = new TH1D("hDeltaTImperfectSameCoarse",";#Deltat_{reco} [ps];Events",800,deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);   

    auto* hDeltaTJump = new TH1D("hDeltaTImperfectCoarseJump",";#Deltat_{reco} [ps];Events",800, deltaTimeTruePs-5.0*timeWindowHalfWidth,deltaTimeTruePs+5.0*timeWindowHalfWidth);  

    auto* hErrorVsQ1 = new TH2D("hErrorVsQ1",";q_{1,true};#Deltat_{reco}-#Deltat_{true} [ps]",500,qMin,qMax,800,-5.0*timeWindowHalfWidth,5.0*timeWindowHalfWidth);  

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

    for(Long64_t iEvent = 0; iEvent < nToyEvents; ++iEvent)
    {
        // First hit sampled according to the measured DUT t1fine distribution.
        double t1fine1 = hInput->GetRandom();

        if(quantizeT1fineToBinCenter)
            t1fine1 = UseBinCenter(hInput,t1fine1);

        double q1True = 0.0;
        try
        {
            q1True = QFromT1fine(t1fine1,trueCalib);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        /*
          Time convention:
             t = (TCoarse - q - t0)*6250 ps

          Requiring:
             t2 - t1 = DeltaT_true > 0

          gives, for the same coarse counter:
             q2 = q1 - Deltaq.

          If q2 falls below the lower q boundary, hit 2 belongs to the next
          coarse period:
             DeltaTCoarse = +1
             q2 -> q2 + qPeriod.
        */
        double q2True = q1True-deltaQTrue;
        int deltaTCoarse = 0;

        if(q2True < qMin)
        {
            q2True += qPeriod;
            deltaTCoarse = 1;
        }

        // Protect against a q range inconsistent with the assumed period.
        if(q2True < qMin || q2True > qMax)
        {
            ++nRejected;
            continue;
        }

        // Generate the second ADC value with the nominal ("true") calibration.
        double t1fine2 = T1fineFromQ(q2True,trueCalib);

        if(quantizeT1fineToBinCenter) t1fine2 = UseBinCenter(hInput,t1fine2);

        double q1Perfect = 0.0;
        double q2Perfect = 0.0;
        double q1Reco = 0.0;
        double q2Reco = 0.0;

        try
        {
            q1Perfect = QFromT1fine(t1fine1,trueCalib);
            q2Perfect = QFromT1fine(t1fine2,trueCalib);

            q1Reco = QFromT1fine(t1fine1,recoCalib);
            q2Reco = QFromT1fine(t1fine2,recoCalib);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        // t0 cancels because both times refer to the same channel and TAC.
        const double deltaTPerfect =(static_cast<double>(deltaTCoarse)- q2Perfect + q1Perfect)*kClockPeriodPs;
        const double deltaTReco = (static_cast<double>(deltaTCoarse) - q2Reco + q1Reco)*kClockPeriodPs;

        const double errorPerfect = deltaTPerfect-deltaTimeTruePs;
        const double errorReco = deltaTReco-deltaTimeTruePs;

        hT1finePair->Fill(t1fine1,t1fine2);
        hQPair->Fill(q1True,q2True);

        hDeltaTPerfect->Fill(deltaTPerfect);
        hDeltaTImperfect->Fill(deltaTReco);

        hErrorPerfect->Fill(errorPerfect);
        hErrorImperfect->Fill(errorReco);

        hErrorVsQ1->Fill(q1True,errorReco);
        hErrorVsT1fine1->Fill(t1fine1,errorReco);
        hErrorVsT1fine2->Fill(t1fine2,errorReco);

        hEventClass->Fill(deltaTCoarse);

        if(deltaTCoarse == 0)
        {
            ++nSame;
            hDeltaTSame->Fill(deltaTReco);
        }
        else
        {
            ++nJump;
            hDeltaTJump->Fill(deltaTReco);
        }
    }

    auto* pErrorVsQ1 =hErrorVsQ1->ProfileX("pErrorVsQ1");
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
        << "Perfect calibration:\n"
        << "  mean Delta t        : " << hDeltaTPerfect->GetMean() << " ps\n"
        << "  mean error          : " << hErrorPerfect->GetMean() << " ps\n"
        << "  RMS error           : " << hErrorPerfect->GetRMS() << " ps\n\n"
        << "Imperfect calibration:\n"
        << "  mean Delta t        : " << hDeltaTImperfect->GetMean() << " ps\n"
        << "  mean error          : " << hErrorImperfect->GetMean() << " ps\n"
        << "  RMS error           : " << hErrorImperfect->GetRMS() << " ps\n";

    if(hDeltaTSame->GetEntries() > 0)
    {
        std::cout << "  same-coarse mean    : " << hDeltaTSame->GetMean() << " ps\n";
    }

    if(hDeltaTJump->GetEntries() > 0)
    {
        std::cout<< "  coarse-jump mean    : " << hDeltaTJump->GetMean() << " ps\n";
    }

    if(hDeltaTSame->GetEntries() > 0 && hDeltaTJump->GetEntries() > 0)
    {
        std::cout<< "  jump - same shift   : "<< hDeltaTJump->GetMean()-hDeltaTSame->GetMean()<< " ps\n";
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
    hQPair->SetTitle("True q pairs;q_{1,true};q_{2,true}");
    hQPair->Draw("COLZ");

    auto* cDeltaT = new TCanvas("cDeltaT","Reconstructed constant interval",900,700);

    hDeltaTPerfect->SetLineWidth(2);
    hDeltaTImperfect->SetLineWidth(2);

    const double maxDeltaT = std::max(hDeltaTPerfect->GetMaximum(),hDeltaTImperfect->GetMaximum());

    hDeltaTPerfect->SetMaximum(1.20*maxDeltaT);
    hDeltaTPerfect->Draw("HIST");
    hDeltaTImperfect->Draw("HIST SAME");

    auto* trueTimeLine = new TLine(deltaTimeTruePs,0.0,deltaTimeTruePs,1.20*maxDeltaT);
    trueTimeLine->SetLineStyle(2);
    trueTimeLine->SetLineWidth(2);
    trueTimeLine->Draw("SAME");

    auto* legendDeltaT = new TLegend(0.55,0.72,0.88,0.88);
    legendDeltaT->SetBorderSize(0);
    legendDeltaT->AddEntry(hDeltaTPerfect,"Nominal calibration","l");
    legendDeltaT->AddEntry(hDeltaTImperfect,"Perturbed calibration","l");
    legendDeltaT->AddEntry(trueTimeLine,"True interval","l");
    legendDeltaT->Draw();

    auto* cSameVsJump = new TCanvas("cSameVsJump","Same coarse versus jump",900,700);

    hDeltaTSame->SetLineWidth(2);
    hDeltaTJump->SetLineWidth(2);

    const double maxClass = std::max(hDeltaTSame->GetMaximum(),hDeltaTJump->GetMaximum());

    hDeltaTSame->SetMaximum(1.20*maxClass);
    hDeltaTSame->Draw("HIST");
    hDeltaTJump->Draw("HIST SAME");

    auto* legendClass = new TLegend(0.55,0.72,0.88,0.88);
    legendClass->SetBorderSize(0);
    legendClass->AddEntry(hDeltaTSame,"Same TCoarse","l");
    legendClass->AddEntry(hDeltaTJump,"#DeltaTCoarse = +1","l");
    legendClass->Draw();

    auto* cErrorProfiles = new TCanvas("cErrorProfiles","Calibration error profiles",1500,500);
    cErrorProfiles->Divide(3,1);

    cErrorProfiles->cd(1);
    hErrorVsQ1->Draw("COLZ");
    pErrorVsQ1->SetLineWidth(2);
    pErrorVsQ1->Draw("SAME");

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

    hDeltaTPerfect->Write();
    hDeltaTImperfect->Write();
    hErrorPerfect->Write();
    hErrorImperfect->Write();

    hDeltaTSame->Write();
    hDeltaTJump->Write();
    hEventClass->Write();

    hErrorVsQ1->Write();
    hErrorVsT1fine1->Write();
    hErrorVsT1fine2->Write();

    pErrorVsQ1->Write();
    pErrorVsT1fine1->Write();
    pErrorVsT1fine2->Write();

    cInputAndPairs->Write();
    cDeltaT->Write();
    cSameVsJump->Write();
    cErrorProfiles->Write();

    outputFile->Close();
    std::cout << "[OK] Output written to: " << outputRootFile << std::endl;
}
