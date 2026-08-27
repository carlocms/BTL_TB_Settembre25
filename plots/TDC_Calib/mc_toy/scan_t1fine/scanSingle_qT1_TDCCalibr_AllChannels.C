#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"
#include "interface/TDCScanUtils.h"

namespace TDCScanByQT1
{
    using namespace TDCScanByT1fine;

    struct QScanResults
    {
        std::vector<double> scanIndex;
        std::vector<double> cycleIndex;
        std::vector<double> Tcoarse;

        std::vector<double> qBase;
        std::vector<double> qCorrected;

        std::vector<double> timeBasePs;
        std::vector<double> timeCorrectedPs;

        std::vector<double> deltaTimeBaseFromFirstPs;
        std::vector<double> deltaTimeCorrectedFromFirstPs;

        std::vector<double> stepIndex;
        std::vector<double> consecutiveTimeBasePs;
        std::vector<double> consecutiveTimeCorrectedPs;

        std::vector<double> transitionStepIndex;
        std::vector<double> transitionTimeBasePs;
        std::vector<double> transitionTimeCorrectedPs;

        std::vector<double> nonTransitionTimeBasePs;
        std::vector<double> nonTransitionTimeCorrectedPs;
    };

    struct QTransitionSummary
    {
        int barID=-1;
        std::string side;
        int tacID=-1;

        double qMinBase=0.;
        double qMaxBase=0.;
        double qRangeBase=0.;
        double qRangeDefect=0.;

        double qMinCorrected=0.;
        double qMaxCorrected=0.;
        double qRangeCorrected=0.;
        double qRangeDefectCorrected=0.;

        double expectedBulkStepBasePs=0.;
        double expectedBulkStepCorrectedPs=0.;

        double transitionMeanBasePs=0.;
        double transitionRmsBasePs=0.;
        double transitionMeanCorrectedPs=0.;
        double transitionRmsCorrectedPs=0.;

        int nTransitions=0;
    };


    void MeanAndRMS(const std::vector<double>& values,
                    double& mean,
                    double& rms)
    {
        mean=0.;
        rms=0.;

        if(values.empty())
            return;

        for(const double value : values)
            mean+=value;

        mean/=static_cast<double>(values.size());

        for(const double value : values)
            rms+=(value-mean)*(value-mean);

        rms=std::sqrt(
            rms/static_cast<double>(values.size())
        );
    }


    // =========================================================================
    // Scan directly in qT1 BASE.
    //
    // scanDirection = -1:
    //   q decreases inside the clock cycle.
    //   When q goes below qMin, the residual part of the q-step is carried
    //   across the boundary:
    //
    //     qCurrent = qMin + epsilon
    //     qTrial   = qCurrent - qStep < qMin
    //
    //     overshoot = qMin - qTrial
    //     qNext     = qMax - overshoot
    //     Tcoarse  += 1
    //
    // Therefore the BASE q scan always has exactly the requested qStep,
    // including intervals crossing the Tcoarse boundary.
    //
    // The linear correction is then applied only after the BASE q value
    // has been generated.
    // =========================================================================

    QScanResults RunQT1Scan(const TDCCalib& calibration,
                            const LinearCorrection& correction,
                            const double qMinBase,
                            const double qMaxBase,
                            const double qStartBase,
                            const double qStep,
                            const int nCycles,
                            const int scanDirection)
    {
        if(qMaxBase<=qMinBase)
            throw std::runtime_error("Invalid qT1 base range.");

        if(qStep<=0.)
            throw std::runtime_error("qStep must be positive.");

        if(qStep>=(qMaxBase-qMinBase))
            throw std::runtime_error("qStep must be smaller than the qT1 range.");

        if(qStartBase<qMinBase || qStartBase>qMaxBase)
            throw std::runtime_error("qStartBase outside qT1 range.");

        if(nCycles<=0)
            throw std::runtime_error("nCycles must be positive.");

        if(scanDirection!=+1 && scanDirection!=-1)
            throw std::runtime_error("scanDirection must be +1 or -1.");

        QScanResults result;

        double qBase=qStartBase;
        int Tcoarse=0;
        int cycleIndex=0;
        int completedTransitions=0;
        int scanIndex=0;

        double firstTimeBasePs=0.;
        double firstTimeCorrectedPs=0.;

        while(true)
        {
            const double qCorrected=
                ApplyLinearCorrection(
                    qBase,
                    correction
                );

            const double timeBasePs=
                (
                    static_cast<double>(Tcoarse)
                    -qBase
                    -calibration.t0
                )*kClockPeriodPs;

            const double timeCorrectedPs=
                (
                    static_cast<double>(Tcoarse)
                    -qCorrected
                    -calibration.t0
                )*kClockPeriodPs;

            if(scanIndex==0)
            {
                firstTimeBasePs=timeBasePs;
                firstTimeCorrectedPs=timeCorrectedPs;
            }

            result.scanIndex.push_back(
                static_cast<double>(scanIndex)
            );

            result.cycleIndex.push_back(
                static_cast<double>(cycleIndex)
            );

            result.Tcoarse.push_back(
                static_cast<double>(Tcoarse)
            );

            result.qBase.push_back(qBase);
            result.qCorrected.push_back(qCorrected);

            result.timeBasePs.push_back(timeBasePs);
            result.timeCorrectedPs.push_back(timeCorrectedPs);

            result.deltaTimeBaseFromFirstPs.push_back(
                timeBasePs-firstTimeBasePs
            );

            result.deltaTimeCorrectedFromFirstPs.push_back(
                timeCorrectedPs-firstTimeCorrectedPs
            );

            // Save the first point after the final requested transition,
            // then stop. This is needed to calculate the last transition dt.
            if(completedTransitions>=nCycles)
                break;


            // -----------------------------------------------------------------
            // Advance by exactly qStep, carrying the residual step across
            // the q-range boundary.
            // -----------------------------------------------------------------

            if(scanDirection<0)
            {
                double qTrial=
                    qBase-qStep;

                if(qTrial<qMinBase)
                {
                    const double overshoot=
                        qMinBase-qTrial;

                    qBase=
                        qMaxBase-overshoot;

                    ++Tcoarse;
                    ++cycleIndex;
                    ++completedTransitions;
                }
                else
                {
                    qBase=qTrial;
                }
            }
            else
            {
                double qTrial=
                    qBase+qStep;

                if(qTrial>qMaxBase)
                {
                    const double overshoot=
                        qTrial-qMaxBase;

                    qBase=
                        qMinBase+overshoot;

                    --Tcoarse;
                    ++cycleIndex;
                    ++completedTransitions;
                }
                else
                {
                    qBase=qTrial;
                }
            }

            ++scanIndex;
        }


        // =====================================================================
        // Differences between consecutive scan points
        // =====================================================================

        for(std::size_t i=0;i+1<result.timeBasePs.size();++i)
        {
            const double dtBase=
                result.timeBasePs[i+1]
                -result.timeBasePs[i];

            const double dtCorrected=
                result.timeCorrectedPs[i+1]
                -result.timeCorrectedPs[i];

            result.stepIndex.push_back(
                static_cast<double>(i)
            );

            result.consecutiveTimeBasePs.push_back(
                dtBase
            );

            result.consecutiveTimeCorrectedPs.push_back(
                dtCorrected
            );

            const bool isTransition=
                result.Tcoarse[i+1]
                !=result.Tcoarse[i];

            if(isTransition)
            {
                result.transitionStepIndex.push_back(
                    static_cast<double>(i)
                );

                result.transitionTimeBasePs.push_back(
                    dtBase
                );

                result.transitionTimeCorrectedPs.push_back(
                    dtCorrected
                );
            }
            else
            {
                result.nonTransitionTimeBasePs.push_back(
                    dtBase
                );

                result.nonTransitionTimeCorrectedPs.push_back(
                    dtCorrected
                );
            }
        }

        return result;
    }


    QTransitionSummary BuildSummary(const int barID,
                                    const std::string& side,
                                    const int tacID,
                                    const LinearCorrection& correction,
                                    const double qMinBase,
                                    const double qMaxBase,
                                    const double qStep,
                                    const QScanResults& result)
    {
        QTransitionSummary summary;

        summary.barID=barID;
        summary.side=side;
        summary.tacID=tacID;

        summary.qMinBase=qMinBase;
        summary.qMaxBase=qMaxBase;
        summary.qRangeBase=qMaxBase-qMinBase;
        summary.qRangeDefect=1.-summary.qRangeBase;

        summary.qMinCorrected=
            ApplyLinearCorrection(
                qMinBase,
                correction
            );

        summary.qMaxCorrected=
            ApplyLinearCorrection(
                qMaxBase,
                correction
            );

        summary.qRangeCorrected=
            summary.qMaxCorrected
            -summary.qMinCorrected;

        summary.qRangeDefectCorrected=
            1.-summary.qRangeCorrected;

        summary.expectedBulkStepBasePs=
            qStep*kClockPeriodPs;

        summary.expectedBulkStepCorrectedPs=
            correction.scale*qStep*kClockPeriodPs;

        MeanAndRMS(
            result.transitionTimeBasePs,
            summary.transitionMeanBasePs,
            summary.transitionRmsBasePs
        );

        MeanAndRMS(
            result.transitionTimeCorrectedPs,
            summary.transitionMeanCorrectedPs,
            summary.transitionRmsCorrectedPs
        );

        summary.nTransitions=
            static_cast<int>(
                result.transitionTimeBasePs.size()
            );

        return summary;
    }


    TH1D* MakeHistogram(const std::string& name,
                        const std::string& title,
                        const std::vector<double>& values,
                        const int nBins=160)
    {
        if(values.empty())
            return nullptr;

        const auto minmax=
            std::minmax_element(
                values.begin(),
                values.end()
            );

        double xMin=*minmax.first;
        double xMax=*minmax.second;

        double pad=
            0.10*(xMax-xMin);

        if(pad<=0.)
            pad=1.;

        TH1D* histogram=
            new TH1D(
                name.c_str(),
                title.c_str(),
                nBins,
                xMin-pad,
                xMax+pad
            );

        histogram->SetDirectory(nullptr);

        for(const double value : values)
            histogram->Fill(value);

        return histogram;
    }


    void SaveOverlayGraph(const QScanResults& result,
                          const std::string& outputFile,
                          const int barID,
                          const std::string& side,
                          const int tacID)
    {
        TGraph* gBase=
            new TGraph(
                result.stepIndex.size(),
                result.stepIndex.data(),
                result.consecutiveTimeBasePs.data()
            );

        TGraph* gCorr=
            new TGraph(
                result.stepIndex.size(),
                result.stepIndex.data(),
                result.consecutiveTimeCorrectedPs.data()
            );

        gBase->SetTitle(
            ";scan index i;t[i+1]-t[i] [ps]"
        );

        StyleGraph(gBase,kRed+1,20,0.55);
        StyleGraph(gCorr,kBlue+1,24,0.55);

        TGraph* gTransBase=nullptr;
        TGraph* gTransCorr=nullptr;

        if(!result.transitionStepIndex.empty())
        {
            gTransBase=
                new TGraph(
                    result.transitionStepIndex.size(),
                    result.transitionStepIndex.data(),
                    result.transitionTimeBasePs.data()
                );

            gTransCorr=
                new TGraph(
                    result.transitionStepIndex.size(),
                    result.transitionStepIndex.data(),
                    result.transitionTimeCorrectedPs.data()
                );

            StyleGraph(gTransBase,kBlack,29,1.35);
            StyleGraph(gTransCorr,kBlack,29,1.35);
        }

        SaveOverlay(
            Form("cConsecutiveQScan_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            gBase,
            gCorr,
            outputFile,
            barID,
            side,
            tacID,
            gTransBase,
            gTransCorr,
            0.30
        );

        delete gBase;
        delete gCorr;

        if(gTransBase) delete gTransBase;
        if(gTransCorr) delete gTransCorr;
    }


    void SaveConsecutiveHistograms(const QScanResults& result,
                                   const std::string& outputDirectory,
                                   const int barID,
                                   const std::string& side,
                                   const int tacID)
    {


	    TH1D* hBase = nullptr;
TH1D* hCorr = nullptr;

MakeHistogramPair(
    result.consecutiveTimeBasePs,
    result.consecutiveTimeCorrectedPs,

    Form(
        "hQScanStepBase_bar%02d_%s_TAC%02d",
        barID,
        side.c_str(),
        tacID
    ),

    Form(
        "hQScanStepCorr_bar%02d_%s_TAC%02d",
        barID,
        side.c_str(),
        tacID
    ),

    ";t[i+1]-t[i] [ps];entries",

    hBase,
    hCorr,

    160
);

        if(!hBase || !hCorr)
            return;

        // Individual histograms
        SaveSingleHistogram(
            Form("cQScanHBase_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            hBase,
            outputDirectory+
            Form("/consecutive_time_base_bar%02d_%s_TAC%02d.pdf",
                 barID,side.c_str(),tacID),
            barID,
            side,
            tacID,
            kRed+1,
            true
        );

        SaveSingleHistogram(
            Form("cQScanHCorr_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            hCorr,
            outputDirectory+
            Form("/consecutive_time_corrected_bar%02d_%s_TAC%02d.pdf",
                 barID,side.c_str(),tacID),
            barID,
            side,
            tacID,
            kBlue+1,
            true
        );

        // Overlay
        hBase->SetLineColor(kRed+1);
        hBase->SetLineWidth(2);

        hCorr->SetLineColor(kBlue+1);
        hCorr->SetLineWidth(2);

        TCanvas* canvas=
            new TCanvas(
                Form("cQScanHistOverlay_bar%02d_%s_TAC%02d",
                     barID,side.c_str(),tacID),
                "",
                1000,
                750
            );

        PrepareCanvas(canvas);
        canvas->SetLogy();

        const double maximum=
            std::max(
                hBase->GetMaximum(),
                hCorr->GetMaximum()
            );

        hBase->SetMaximum(
            2.0*maximum
        );

        hBase->SetMinimum(0.5);

        hBase->Draw("HIST");
        hCorr->Draw("HIST SAME");

        TLegend* legend=
            new TLegend(
                0.20,
                0.67,
                0.58,
                0.83
            );

        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.033);

        legend->AddEntry(
            hBase,
            "base TDC calibration",
            "l"
        );

        legend->AddEntry(
            hCorr,
            "linear-corrected TDC calibration",
            "l"
        );

        legend->Draw();

        DrawChannelLabel(
            barID,
            side,
            tacID
        );

        DrawCMSLabel();

        canvas->SaveAs(
            (
                outputDirectory+
                Form("/consecutive_time_overlay_bar%02d_%s_TAC%02d.pdf",
                     barID,side.c_str(),tacID)
            ).c_str()
        );

        delete canvas;
        delete hBase;
        delete hCorr;
    }


    void SaveQScanVariables(const QScanResults& result,
                            const std::string& outputDirectory,
                            const int barID,
                            const std::string& side,
                            const int tacID,
                            const double qMinBase,
                            const double qMaxBase)
    {
        TGraph* gQBase=
            new TGraph(
                result.scanIndex.size(),
                result.scanIndex.data(),
                result.qBase.data()
            );

        gQBase->SetTitle(
            ";scan index i;qT1_{base}"
        );

        StyleGraph(gQBase,kRed+1,20,0.55);

        SaveGraphWithMinMaxLines(
            Form("cQBase_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            gQBase,
            outputDirectory+
            Form("/qT1_base_vs_scanIndex_bar%02d_%s_TAC%02d.pdf",
                 barID,side.c_str(),tacID),
            barID,
            side,
            tacID,
            Form("qT1_{min}^{base} = %.6f",qMinBase),
            Form("qT1_{max}^{base} = %.6f",qMaxBase),
            kGray+2,
            true
        );


        TGraph* gQCorr=
            new TGraph(
                result.scanIndex.size(),
                result.scanIndex.data(),
                result.qCorrected.data()
            );

        gQCorr->SetTitle(
            ";scan index i;qT1_{corrected}"
        );

        StyleGraph(gQCorr,kBlue+1,24,0.55);

        SaveGraphWithMinMaxLines(
            Form("cQCorr_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            gQCorr,
            outputDirectory+
            Form("/qT1_corrected_vs_scanIndex_bar%02d_%s_TAC%02d.pdf",
                 barID,side.c_str(),tacID),
            barID,
            side,
            tacID,
            "qT1_{min}^{corr} = 0.5",
            "qT1_{max}^{corr} = 1.5",
            kGray+2,
            true
        );


        TGraph* gCoarse=
            new TGraph(
                result.scanIndex.size(),
                result.scanIndex.data(),
                result.Tcoarse.data()
            );

        gCoarse->SetTitle(
            ";scan index i;T_{coarse}"
        );

        StyleGraph(gCoarse,kBlack,20,0.55);

        SaveSingleGraph(
            Form("cQScanCoarse_bar%02d_%s_TAC%02d",
                 barID,side.c_str(),tacID),
            gCoarse,
            outputDirectory+
            Form("/Tcoarse_vs_scanIndex_bar%02d_%s_TAC%02d.pdf",
                 barID,side.c_str(),tacID),
            barID,
            side,
            tacID,
            true,
            false
        );


        delete gQBase;
        delete gQCorr;
        delete gCoarse;
    }


    void SaveTransitionSummary(const std::vector<QTransitionSummary>& summaries,
                               const std::string& side,
                               const std::string& outputFile,
                               const int tacID)
    {
        std::vector<double> bar;
        std::vector<double> base;
        std::vector<double> corrected;

        for(const auto& summary : summaries)
        {
            if(summary.side!=side)
                continue;

            bar.push_back(summary.barID);
            base.push_back(summary.transitionMeanBasePs);
            corrected.push_back(summary.transitionMeanCorrectedPs);
        }

        if(bar.empty())
            return;

        TGraph* gBase=
            new TGraph(
                bar.size(),
                bar.data(),
                base.data()
            );

        TGraph* gCorr=
            new TGraph(
                bar.size(),
                bar.data(),
                corrected.data()
            );

        gBase->SetTitle(
            ";DUT bar ID;#LTt[i+1]-t[i]#GT at T_{coarse} transition [ps]"
        );

        StyleGraph(gBase,kRed+1,20,1.0);
        StyleGraph(gCorr,kBlue+1,24,1.0);

        TCanvas* canvas=
            new TCanvas(
                Form("cQTransitionSummary_%s",side.c_str()),
                "",
                1000,
                750
            );

        PrepareCanvas(canvas);

        double yMin=
            std::min(
                TMath::MinElement(gBase->GetN(),gBase->GetY()),
                TMath::MinElement(gCorr->GetN(),gCorr->GetY())
            );

        double yMax=
            std::max(
                TMath::MaxElement(gBase->GetN(),gBase->GetY()),
                TMath::MaxElement(gCorr->GetN(),gCorr->GetY())
            );

        double dy=yMax-yMin;
        if(dy<=0.) dy=1.;

        gBase->GetYaxis()->SetRangeUser(
            yMin-0.15*dy,
            yMax+0.30*dy
        );

        gBase->Draw("APL");
        gBase->GetXaxis()->SetLimits(-0.5,15.5);
        gCorr->Draw("PL SAME");

        TLegend* legend=
            new TLegend(
                0.20,
                0.72,
                0.58,
                0.87
            );

        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.033);

        legend->AddEntry(
            gBase,
            "base TDC calibration",
            "lp"
        );

        legend->AddEntry(
            gCorr,
            "linear-corrected TDC calibration",
            "lp"
        );

        legend->Draw();

        TLatex info;
        info.SetNDC();
        info.SetTextFont(42);
        info.SetTextSize(0.035);

        info.DrawLatex(
            0.68,
            0.84,
            Form("%s side, TAC ID %d",
                 side.c_str(),tacID)
        );

        DrawCMSLabel();

        canvas->SaveAs(
            outputFile.c_str()
        );

        delete canvas;
        delete gBase;
        delete gCorr;
    }

} // namespace TDCScanByQT1



void scanAllChannels_qT1_TDCcalib()
{
    using namespace TDCScanByT1fine;
    using namespace TDCScanByQT1;

    gROOT->SetBatch(kTRUE);

    setTDRStyle();
    gROOT->ForceStyle();

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);


    // =========================================================================
    // USER PARAMETERS
    // =========================================================================

    const int tacID=1;
    const int threshold=10;
    const int chipID=7;
    const int branch=1;

    const int nCycles=5;

    // Same physical scan direction as the original t1fine toy:
    // qT1 decreases inside each clock cycle, then wraps qMin -> qMax
    // while Tcoarse increases by one.
    const int scanDirection=-1;

    // -------------------------------------------------------------------------
    // qT1 BASE scan step.
    //
    // Example:
    //   qStep = 0.001  -> nominal BASE time increment = 6.25 ps
    //   qStep = 0.002  -> nominal BASE time increment = 12.5 ps
    //   qStep = 0.005  -> nominal BASE time increment = 31.25 ps
    //   qStep = 0.010  -> nominal BASE time increment = 62.5 ps
    // -------------------------------------------------------------------------

    const double qStep=0.002;

    // Start from the middle of each measured BASE q range.
    const bool useRangeMidpointAsStart=true;
    const double commonQStart=1.0;

    const bool makePerChannelPlots=true;


    // =========================================================================
    // INPUT FILES
    // =========================================================================

    const std::string calibrationFile =
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";


    const std::string linearCorrectionFile =
        Form(
            "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
            "TDC_Calib/linear_transformation/linear_transformation_DUT/"
            "DUT_linearCorrection_th%02d.txt",
            threshold
        );


    const std::string t1fineRangeFile =
        Form(
            "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
            "TDC_Calib/RANGES_DUT_min_max/"
            "DUT_t1fine_ranges_th%02d.txt",
            threshold
        );


    // =========================================================================
    // OUTPUT
    // =========================================================================

    const std::string outputDir =
        Form(
            "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/"
            "scanTDCByQT1_allChannels/"
            "qStep%.4f/th%02d_TAC%02d",
            qStep,
            threshold,
            tacID
        );


    const std::string summaryDir=
        outputDir+"/summary";

    const std::string channelPlotDir=
        outputDir+"/per_channel";


    gSystem->mkdir(
        summaryDir.c_str(),
        true
    );

    gSystem->mkdir(
        channelPlotDir.c_str(),
        true
    );


    std::vector<QTransitionSummary> summaries;


    // =========================================================================
    // LOOP OVER ALL DUT CHANNELS
    // =========================================================================

    for(int barID=0;barID<16;++barID)
    {
        for(const std::string side :
            {std::string("L"),std::string("R")})
        {
            int channelID=-1;

            if(!GetChannelID(
                   barID,
                   side,
                   channelID))
            {
                std::cerr
                    <<"[WARNING] Invalid bar/side: "
                    <<barID<<" "<<side
                    <<std::endl;

                continue;
            }


            TDCCalib calibration;
            LinearCorrection correction;
            T1fineRange range;


            if(!LoadTDCCalibration(
                   calibrationFile,
                   chipID,
                   channelID,
                   tacID,
                   branch,
                   calibration))
            {
                continue;
            }


            if(!LoadLinearCorrection(
                   linearCorrectionFile,
                   barID,
                   side,
                   tacID,
                   correction))
            {
                continue;
            }


            if(!LoadT1fineRange(
                   t1fineRangeFile,
                   barID,
                   side,
                   tacID,
                   range))
            {
                continue;
            }


            // -----------------------------------------------------------------
            // BASE qT1 measured range.
            //
            // Use both values stored in the t1fine-range file and sort them,
            // so the code does not depend on which t1fine edge corresponds
            // to qMin or qMax.
            // -----------------------------------------------------------------

            const double qMinBase=
                std::min(
                    range.qT1AtMin,
                    range.qT1AtMax
                );

            const double qMaxBase=
                std::max(
                    range.qT1AtMin,
                    range.qT1AtMax
                );


            if(qMaxBase<=qMinBase)
            {
                std::cerr
                    <<"[WARNING] Invalid q range for bar "
                    <<barID<<" side "<<side
                    <<std::endl;

                continue;
            }


            if(qStep>=(qMaxBase-qMinBase))
            {
                std::cerr
                    <<"[WARNING] qStep too large for bar "
                    <<barID<<" side "<<side
                    <<std::endl;

                continue;
            }


            const double qStartBase =
                useRangeMidpointAsStart
                ? 0.5*(qMinBase+qMaxBase)
                : commonQStart;


            if(qStartBase<qMinBase ||
               qStartBase>qMaxBase)
            {
                std::cerr
                    <<"[WARNING] qStart outside range for bar "
                    <<barID<<" side "<<side
                    <<std::endl;

                continue;
            }


            // -----------------------------------------------------------------
            // Run scan
            // -----------------------------------------------------------------

            QScanResults result;

            try
            {
                result=
                    RunQT1Scan(
                        calibration,
                        correction,
                        qMinBase,
                        qMaxBase,
                        qStartBase,
                        qStep,
                        nCycles,
                        scanDirection
                    );
            }
            catch(const std::exception& error)
            {
                std::cerr
                    <<"[WARNING] qT1 scan failed for bar "
                    <<barID<<" side "<<side
                    <<": "<<error.what()
                    <<std::endl;

                continue;
            }


            const QTransitionSummary summary=
                BuildSummary(
                    barID,
                    side,
                    tacID,
                    correction,
                    qMinBase,
                    qMaxBase,
                    qStep,
                    result
                );


            summaries.push_back(
                summary
            );


            std::cout
                <<"[CHANNEL] bar="<<barID
                <<" side="<<side
                <<" channelID="<<channelID
                <<" qBase=["<<qMinBase<<","<<qMaxBase<<"]"
                <<" qRangeDefect="<<summary.qRangeDefect
                <<" qStep="<<qStep
                <<" expected bulk base dt="
                <<summary.expectedBulkStepBasePs<<" ps"
                <<" expected bulk corrected dt="
                <<summary.expectedBulkStepCorrectedPs<<" ps"
                <<" transition base="
                <<summary.transitionMeanBasePs<<" ps"
                <<" transition corrected="
                <<summary.transitionMeanCorrectedPs<<" ps"
                <<std::endl;


            if(makePerChannelPlots)
            {
                const std::string thisChannelDir=
                    Form(
                        "%s/bar%02d_%s_TAC%02d",
                        channelPlotDir.c_str(),
                        barID,
                        side.c_str(),
                        tacID
                    );


                const std::string dirScan=
                    thisChannelDir+"/scan_variables";

                const std::string dirStep=
                    thisChannelDir+"/consecutive_steps";

                const std::string dirHist=
                    thisChannelDir+"/histograms";


                gSystem->mkdir(
                    dirScan.c_str(),
                    true
                );

                gSystem->mkdir(
                    dirStep.c_str(),
                    true
                );

                gSystem->mkdir(
                    dirHist.c_str(),
                    true
                );


                SaveQScanVariables(
                    result,
                    dirScan,
                    barID,
                    side,
                    tacID,
                    qMinBase,
                    qMaxBase
                );


                SaveOverlayGraph(
                    result,
                    dirStep+
                    Form(
                        "/consecutive_time_overlay_bar%02d_%s_TAC%02d.pdf",
                        barID,
                        side.c_str(),
                        tacID
                    ),
                    barID,
                    side,
                    tacID
                );


                SaveConsecutiveHistograms(
                    result,
                    dirHist,
                    barID,
                    side,
                    tacID
                );
            }
        }
    }


    // =========================================================================
    // SUMMARY
    // =========================================================================

    SaveTransitionSummary(
        summaries,
        "L",
        summaryDir+
        Form(
            "/transitionTime_base_corrected_vs_barID_L_th%02d_TAC%02d_qStep%.4f.pdf",
            threshold,
            tacID,
            qStep
        ),
        tacID
    );


    SaveTransitionSummary(
        summaries,
        "R",
        summaryDir+
        Form(
            "/transitionTime_base_corrected_vs_barID_R_th%02d_TAC%02d_qStep%.4f.pdf",
            threshold,
            tacID,
            qStep
        ),
        tacID
    );


    std::cout
        <<"\n[OK] qT1-scan plots saved in:\n"
        <<outputDir
        <<std::endl;
}
