#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TRandom3.h>
#include <TSpectrum.h>
#include <TStyle.h>
#include <TMath.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

/*
  Toy Monte Carlo: DUT vs REF TDC calibration

  1) Sample a correlated pair (t1fine_DUT, t1fine_REF) from an experimental TH2.
  2) Convert both values to qT1 with the inverse TDC calibration.
  3) Use Delta qT1 = qT1_DUT - qT1_REF to separate the two populations.
  4) Reconstruct
       DeltaT = [DeltaTCoarse - qDUT + qREF - t0DUT + t0REF] * 6250 ps
     with DeltaTCoarse=0 for the main population and +1 for the island.
*/

namespace ToyTDC
{
    constexpr double kClockPeriodPs = 6250.0;

    struct ChannelConfig
    {
        std::string label;
        int t1fineMin = 0;
        int t1fineMax = 1023;
        double qAtT1fineMin = 0.5;
        double qAtT1fineMax = 1.5;
        double t0 = 0.0;
        double a0 = 0.0;
        double a1 = 1.0;
        double a2 = 0.0;
    };

    struct ClassificationConfig
    {
        bool autoFindPeaks = true;
        double sameCoarseCenter = 0.0;
        double coarseJumpCenter = 1.0;
        double maxDistanceFromCenter = 0.35;
        double spectrumSigma = 2.0;
        double spectrumThreshold = 0.05;
    };

    double InverseTDC(const double t1fine, const ChannelConfig& c)
    {
        const double qLow  = std::min(c.qAtT1fineMin, c.qAtT1fineMax);
        const double qHigh = std::max(c.qAtT1fineMin, c.qAtT1fineMax);
        const double qMid  = 0.5*(qLow + qHigh);
        const double tolerance = 0.05;

        if(std::abs(c.a2) < 1.e-14)
        {
            if(std::abs(c.a1) < 1.e-14)
                throw std::runtime_error("Invalid calibration: a1=a2=0");
            return (t1fine-c.a0)/c.a1;
        }

        const double discriminant = c.a1*c.a1 - 4.0*c.a2*(c.a0-t1fine);
        if(discriminant < 0.0)
            throw std::runtime_error("Negative inverse-calibration discriminant");

        const double sqrtD = std::sqrt(discriminant);
        const double q1 = (-c.a1 + sqrtD)/(2.0*c.a2);
        const double q2 = (-c.a1 - sqrtD)/(2.0*c.a2);

        const bool q1Physical = (q1 >= qLow-tolerance && q1 <= qHigh+tolerance);
        const bool q2Physical = (q2 >= qLow-tolerance && q2 <= qHigh+tolerance);

        if(q1Physical && !q2Physical) return q1;
        if(q2Physical && !q1Physical) return q2;
        return (std::abs(q1-qMid) < std::abs(q2-qMid)) ? q1 : q2;
    }

    bool IsInsideMeasuredRange(const double t1fine, const ChannelConfig& c)
    {
        return t1fine >= c.t1fineMin && t1fine <= c.t1fineMax;
    }

    TH1D* BuildDeltaQDistribution(const TH2* hInput,
                                  const ChannelConfig& dut,
                                  const ChannelConfig& ref)
    {
        auto* h = new TH1D("hDeltaQFromInput",
                           ";#DeltaqT1=qT1_{DUT}-qT1_{REF};Weighted entries",
                           800,-2.0,2.0);

        for(int ix=1; ix<=hInput->GetNbinsX(); ++ix)
        {
            const double tDUT = hInput->GetXaxis()->GetBinCenter(ix);
            if(!IsInsideMeasuredRange(tDUT,dut)) continue;

            for(int iy=1; iy<=hInput->GetNbinsY(); ++iy)
            {
                const double weight = hInput->GetBinContent(ix,iy);
                if(weight<=0.0) continue;

                const double tREF = hInput->GetYaxis()->GetBinCenter(iy);
                if(!IsInsideMeasuredRange(tREF,ref)) continue;

                try
                {
                    h->Fill(InverseTDC(tDUT,dut)-InverseTDC(tREF,ref),weight);
                }
                catch(const std::exception&) {}
            }
        }
        return h;
    }

    bool FindTwoDeltaQPeaks(TH1D* h,
                            const ClassificationConfig& cfg,
                            double& sameCenter,
                            double& jumpCenter)
    {
        TSpectrum spectrum(8);
        const int nFound = spectrum.Search(h,cfg.spectrumSigma,"goff",cfg.spectrumThreshold);
        if(nFound<2) return false;

        std::vector<std::pair<double,double>> peaks;
        const double* x = spectrum.GetPositionX();
        for(int i=0; i<nFound; ++i)
            peaks.emplace_back(h->GetBinContent(h->FindBin(x[i])),x[i]);

        std::sort(peaks.begin(),peaks.end(),
                  [](const auto& a,const auto& b){ return a.first>b.first; });

        sameCenter = std::min(peaks[0].second,peaks[1].second);
        jumpCenter = std::max(peaks[0].second,peaks[1].second);
        return true;
    }

    int ClassifyEvent(const double deltaQ,
                      const double sameCenter,
                      const double jumpCenter,
                      const ClassificationConfig& cfg)
    {
        const double dSame = std::abs(deltaQ-sameCenter);
        const double dJump = std::abs(deltaQ-jumpCenter);

        if(cfg.maxDistanceFromCenter>0.0 &&
           std::min(dSame,dJump)>cfg.maxDistanceFromCenter)
            return -1;

        return dSame<=dJump ? 0 : 1;
    }
}

void toyMC_TDC_DUT_REF(const char* inputRootFile="INPUT.root",
                       const char* inputTH2Name="h_t1fine_DUT_vs_REF",
                       const char* outputRootFile="toyMC_TDC_DUT_REF.root",
                       Long64_t nToyEvents=1000000,
                       int randomSeed=12345)
{
    using namespace ToyTDC;
    gStyle->SetOptStat(0);

    // ------------------------------------------------------------------
    // TODO: replace with the selected DUT and REF values.
    // Convention: t1fine = a0 + a1*qT1 + a2*qT1^2
    // ------------------------------------------------------------------
    ChannelConfig dut;
    dut.label = "DUT bar 8 L TAC 1";
    dut.t1fineMin = 300;
    dut.t1fineMax = 800;
    dut.qAtT1fineMin = 0.50;
    dut.qAtT1fineMax = 1.50;
    dut.t0 = 0.0;
    dut.a0 = 0.0;
    dut.a1 = 500.0;
    dut.a2 = -5.0;

    ChannelConfig ref;
    ref.label = "REF central bar L TAC 1";
    ref.t1fineMin = 300;
    ref.t1fineMax = 850;
    ref.qAtT1fineMin = 0.50;
    ref.qAtT1fineMax = 1.50;
    ref.t0 = 0.0;
    ref.a0 = 0.0;
    ref.a1 = 500.0;
    ref.a2 = -5.0;

    ClassificationConfig classCfg;
    classCfg.autoFindPeaks = true;
    classCfg.sameCoarseCenter = 0.0; // fallback
    classCfg.coarseJumpCenter = 1.0; // fallback
    classCfg.maxDistanceFromCenter = 0.35;

    TFile* inFile = TFile::Open(inputRootFile,"READ");
    if(!inFile || inFile->IsZombie())
    {
        std::cerr << "[ERROR] Cannot open " << inputRootFile << std::endl;
        return;
    }

    TH2* hInput = dynamic_cast<TH2*>(inFile->Get(inputTH2Name));
    if(!hInput)
    {
        std::cerr << "[ERROR] Cannot find " << inputTH2Name << std::endl;
        inFile->Close();
        return;
    }

    TH2* hInputClone = dynamic_cast<TH2*>(hInput->Clone("hInputT1fineCorrelation"));
    hInputClone->SetDirectory(nullptr);
    hInputClone->GetXaxis()->SetRangeUser(dut.t1fineMin,dut.t1fineMax);
    hInputClone->GetYaxis()->SetRangeUser(ref.t1fineMin,ref.t1fineMax);
    inFile->Close();

    TH1D* hDeltaQFromInput = BuildDeltaQDistribution(hInputClone,dut,ref);

    double sameCenter = classCfg.sameCoarseCenter;
    double jumpCenter = classCfg.coarseJumpCenter;
    if(classCfg.autoFindPeaks &&
       !FindTwoDeltaQPeaks(hDeltaQFromInput,classCfg,sameCenter,jumpCenter))
    {
        std::cerr << "[WARNING] Peak finding failed; using fallback centers.\n";
    }

    const double splitDeltaQ = 0.5*(sameCenter+jumpCenter);

    std::cout << "same-coarse center = " << sameCenter << "\n"
              << "jump center        = " << jumpCenter << "\n"
              << "split              = " << splitDeltaQ << std::endl;

    auto* hToyT1fine = new TH2D("hToyT1fine",";t1fine DUT;t1fine REF",
                                hInputClone->GetNbinsX(),
                                hInputClone->GetXaxis()->GetXmin(),
                                hInputClone->GetXaxis()->GetXmax(),
                                hInputClone->GetNbinsY(),
                                hInputClone->GetYaxis()->GetXmin(),
                                hInputClone->GetYaxis()->GetXmax());

    auto* hToyT1fineSame = dynamic_cast<TH2D*>(hToyT1fine->Clone("hToyT1fineSame"));
    auto* hToyT1fineJump = dynamic_cast<TH2D*>(hToyT1fine->Clone("hToyT1fineJump"));
    hToyT1fineSame->Reset();
    hToyT1fineJump->Reset();

    auto* hDeltaQSame = new TH1D("hDeltaQSame",";#DeltaqT1;Events",600,-2,2);
    auto* hDeltaQJump = dynamic_cast<TH1D*>(hDeltaQSame->Clone("hDeltaQJump"));
    hDeltaQJump->Reset();

    auto* hDeltaTSame = new TH1D("hDeltaTSame",";#Deltat [ps];Events",800,-4000,4000);
    auto* hDeltaTJump = dynamic_cast<TH1D*>(hDeltaTSame->Clone("hDeltaTJump"));
    auto* hDeltaTAll  = dynamic_cast<TH1D*>(hDeltaTSame->Clone("hDeltaTAll"));
    hDeltaTJump->Reset();
    hDeltaTAll->Reset();

    auto* hDeltaTvsT1fineDUT = new TH2D("hDeltaTvsT1fineDUT",
        ";t1fine DUT;#Deltat [ps]",512,dut.t1fineMin,dut.t1fineMax+1,800,-4000,4000);
    auto* hDeltaTvsT1fineREF = new TH2D("hDeltaTvsT1fineREF",
        ";t1fine REF;#Deltat [ps]",512,ref.t1fineMin,ref.t1fineMax+1,800,-4000,4000);
    auto* hDeltaTvsDeltaQ = new TH2D("hDeltaTvsDeltaQ",
        ";#DeltaqT1;#Deltat [ps]",600,-2,2,800,-4000,4000);

    TRandom3 random(randomSeed);
    gRandom = &random;

    Long64_t nSame=0, nJump=0, nRejected=0;

    for(Long64_t i=0; i<nToyEvents; ++i)
    {
        double t1fineDUT=0.0, t1fineREF=0.0;
        hInputClone->GetRandom2(t1fineDUT,t1fineREF);

        if(!IsInsideMeasuredRange(t1fineDUT,dut) ||
           !IsInsideMeasuredRange(t1fineREF,ref))
        {
            ++nRejected;
            continue;
        }

        double qDUT=0.0, qREF=0.0;
        try
        {
            qDUT = InverseTDC(t1fineDUT,dut);
            qREF = InverseTDC(t1fineREF,ref);
        }
        catch(const std::exception&)
        {
            ++nRejected;
            continue;
        }

        const double deltaQ = qDUT-qREF;
        const int eventClass = ClassifyEvent(deltaQ,sameCenter,jumpCenter,classCfg);
        if(eventClass<0)
        {
            ++nRejected;
            continue;
        }

        const int deltaTCoarse = eventClass; // 0 or +1
        const double deltaT = (deltaTCoarse-qDUT+qREF-dut.t0+ref.t0)*kClockPeriodPs;

        hToyT1fine->Fill(t1fineDUT,t1fineREF);
        hDeltaTAll->Fill(deltaT);
        hDeltaTvsT1fineDUT->Fill(t1fineDUT,deltaT);
        hDeltaTvsT1fineREF->Fill(t1fineREF,deltaT);
        hDeltaTvsDeltaQ->Fill(deltaQ,deltaT);

        if(eventClass==0)
        {
            ++nSame;
            hToyT1fineSame->Fill(t1fineDUT,t1fineREF);
            hDeltaQSame->Fill(deltaQ);
            hDeltaTSame->Fill(deltaT);
        }
        else
        {
            ++nJump;
            hToyT1fineJump->Fill(t1fineDUT,t1fineREF);
            hDeltaQJump->Fill(deltaQ);
            hDeltaTJump->Fill(deltaT);
        }
    }

    auto* pDeltaTvsT1fineDUT = hDeltaTvsT1fineDUT->ProfileX("pDeltaTvsT1fineDUT");
    auto* pDeltaTvsT1fineREF = hDeltaTvsT1fineREF->ProfileX("pDeltaTvsT1fineREF");

    std::cout << "Accepted same coarse = " << nSame << "\n"
              << "Accepted jump +1     = " << nJump << "\n"
              << "Rejected             = " << nRejected << "\n";

    if(hDeltaTSame->GetEntries()>0 && hDeltaTJump->GetEntries()>0)
    {
        std::cout << "Mean same = " << hDeltaTSame->GetMean() << " ps\n"
                  << "Mean jump = " << hDeltaTJump->GetMean() << " ps\n"
                  << "Shift     = " << hDeltaTJump->GetMean()-hDeltaTSame->GetMean()
                  << " ps\n";
    }

    TCanvas* cCorrelation = new TCanvas("cCorrelation","Correlation",1500,500);
    cCorrelation->Divide(3,1);
    cCorrelation->cd(1); hInputClone->Draw("COLZ");
    cCorrelation->cd(2); hToyT1fineSame->Draw("COLZ");
    cCorrelation->cd(3); hToyT1fineJump->Draw("COLZ");

    TCanvas* cDeltaQ = new TCanvas("cDeltaQ","Delta qT1",900,700);
    hDeltaQFromInput->Draw("HIST");
    TLine* lSame = new TLine(sameCenter,0,sameCenter,1.05*hDeltaQFromInput->GetMaximum());
    TLine* lJump = new TLine(jumpCenter,0,jumpCenter,1.05*hDeltaQFromInput->GetMaximum());
    TLine* lSplit = new TLine(splitDeltaQ,0,splitDeltaQ,1.05*hDeltaQFromInput->GetMaximum());
    lSame->SetLineStyle(2); lJump->SetLineStyle(2); lSplit->SetLineStyle(3);
    lSame->Draw("SAME"); lJump->Draw("SAME"); lSplit->Draw("SAME");

    TCanvas* cDeltaT = new TCanvas("cDeltaT","Delta T",900,700);
    hDeltaTSame->SetLineWidth(2);
    hDeltaTJump->SetLineWidth(2);
    hDeltaTSame->SetMaximum(1.2*std::max(hDeltaTSame->GetMaximum(),hDeltaTJump->GetMaximum()));
    hDeltaTSame->Draw("HIST");
    hDeltaTJump->Draw("HIST SAME");
    TLegend* leg = new TLegend(0.58,0.73,0.88,0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(hDeltaTSame,"#DeltaTCoarse = 0","l");
    leg->AddEntry(hDeltaTJump,"#DeltaTCoarse = +1","l");
    leg->Draw();

    TCanvas* cProfiles = new TCanvas("cProfiles","Profiles",1200,500);
    cProfiles->Divide(2,1);
    cProfiles->cd(1); hDeltaTvsT1fineDUT->Draw("COLZ"); pDeltaTvsT1fineDUT->Draw("SAME");
    cProfiles->cd(2); hDeltaTvsT1fineREF->Draw("COLZ"); pDeltaTvsT1fineREF->Draw("SAME");

    TFile* out = TFile::Open(outputRootFile,"RECREATE");
    hInputClone->Write();
    hDeltaQFromInput->Write();
    hToyT1fine->Write();
    hToyT1fineSame->Write();
    hToyT1fineJump->Write();
    hDeltaQSame->Write();
    hDeltaQJump->Write();
    hDeltaTSame->Write();
    hDeltaTJump->Write();
    hDeltaTAll->Write();
    hDeltaTvsT1fineDUT->Write();
    hDeltaTvsT1fineREF->Write();
    hDeltaTvsDeltaQ->Write();
    pDeltaTvsT1fineDUT->Write();
    pDeltaTvsT1fineREF->Write();
    cCorrelation->Write();
    cDeltaQ->Write();
    cDeltaT->Write();
    cProfiles->Write();
    out->Close();

    std::cout << "[OK] Written " << outputRootFile << std::endl;
}
