#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"
#include "interface/TDCScanUtils.h"

void scanAllChannels_t1fine_TDCcalib()
{
    using namespace TDCScanByT1fine;
    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    
    // =====================================================================
    // USER PARAMETERS
    // =====================================================================

    // The scan is performed for all 16 bars and both sides at one fixed TAC.
    const int tacID=1;
    const int threshold=10;
    const int chipID=7;
    const int branch=1;
    const int nCycles=5;
    const int scanDirection=-1;


    // Distance in scan indices used for the additional DeltaT study.
//
// 1 -> t[i+1] - t[i]
// 5 -> t[i+5] - t[i]
//
// The underlying t1fine scan always remains at 1 ADC/count.
const int comparisonStep=5;


    // A channel-dependent midpoint is used as starting t1fine value. This
    // guarantees that the starting value lies inside every measured range.
    const bool useRangeMidpointAsStart=true;
    const int commonT1fineStart=700;

    // Produce the complete set of per-channel plots from the single-channel
    // macro. Set false when only the two summary TGraphErrors are needed.
    const bool makePerChannelPlots=true;

    // Input files path
    const std::string calibrationFile =
	    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
  
    const std::string linearCorrectionFile = 
	    Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);
  
    const std::string t1fineRangeFile =
	    Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",threshold);
    
    // Output files path
    const std::string outputDir = 
	    Form("/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/scanTDCByT1fine_allChannels/th%02d_TAC%02d",threshold,tacID);
 
    const std::string summaryDir=outputDir+"/summary";
    const std::string channelPlotDir=outputDir+"/per_channel";

    gSystem->mkdir(outputDir.c_str(),true);
    gSystem->mkdir(summaryDir.c_str(),true);
    gSystem->mkdir(channelPlotDir.c_str(),true);

    std::vector<ChannelTransitionSummary> summaries;
    std::ofstream summaryText(summaryDir+Form( "/transition_summary_th%02d_TAC%02d.txt",threshold,tacID));
 
  summaryText
    <<"# bar side tacID channelID "
    <<"t1fineMin t1fineMax "
    <<"qRangeBase qRangeDefect "
    <<"qRangeCorrected qRangeDefectCorrected "
    <<"transitionMeanBasePs "
    <<"transitionRmsBasePs "
    <<"transitionMeanErrorBasePs "
    <<"transitionMeanCorrectedPs "
    <<"transitionRmsCorrectedPs "
    <<"transitionMeanErrorCorrectedPs "
    <<"nTransitions\n";


    // -- loop sulle barre
    for(int barID=0;barID<16;++barID)
    {
	// -- loop sui canali L - R    
        for(const std::string side : {std::string("L"),std::string("R")})
        {
	    // -- ricava il channel ID	
            int channelID=-1;
            if(!GetChannelID(barID,side,channelID))
            {
                std::cerr <<"[WARNING] Invalid bar/side combination: " <<barID<<" "<<side<<std::endl;
                continue;
            }

	    // -- ricava i paramteri della TDC calib, lin corr, ranges
            TDCCalib calibration;
            LinearCorrection correction;
            T1fineRange range;

            if(!LoadTDCCalibration(calibrationFile,chipID,channelID,tacID,branch,calibration)) continue;
            if(!LoadLinearCorrection(linearCorrectionFile,barID,side,tacID,correction)) continue;
            if(!LoadT1fineRange(t1fineRangeFile,barID,side,tacID,range)) continue;


	    // -- definisce il valore iniziale del t1fine per lo scan
            const int t1fineStart = useRangeMidpointAsStart ? (range.t1fineMin + range.t1fineMax)/2 : commonT1fineStart;
            if(t1fineStart<range.t1fineMin || t1fineStart>range.t1fineMax)
            {
                std::cerr <<"[WARNING] Skipping bar "<<barID<<" side "<<side<<": t1fineStart="<<t1fineStart<<" outside ["<<range.t1fineMin<<", "<<range.t1fineMax<<"]"<<std::endl;
                continue;
            }


	    // -- esecuzione dello scan in t1fine
            ToyResults results;
            try
            {
                results = RunT1fineScan( calibration, correction, range, t1fineStart, nCycles, scanDirection);
            }
            catch(const std::exception& error)
            {
                std::cerr <<"[WARNING] Scan failed for bar "<<barID<<" side "<<side<<": "<<error.what()<<std::endl;
                continue;
            }

            const ChannelTransitionSummary summary = BuildTransitionSummary(barID,side,tacID,calibration,correction,range,results);
	    summaries.push_back(summary);

	    summaryText
            <<barID<<" "
            <<side<<" "
            <<tacID<<" "
            <<channelID<<" "
            <<range.t1fineMin<<" "
            <<range.t1fineMax<<" "
            <<summary.qRangeBase<<" "
            <<summary.qRangeDefect<<" "
            <<summary.qRangeCorrected<<" "
            <<summary.qRangeDefectCorrected<<" "
            <<summary.transitionMeanBasePs<<" "
            <<summary.transitionRmsBasePs<<" "
            <<summary.transitionMeanErrorBasePs<<" "
            <<summary.transitionMeanCorrectedPs<<" "
            <<summary.transitionRmsCorrectedPs<<" "
            <<summary.transitionMeanErrorCorrectedPs<<" "
            <<summary.nTransitions
            <<"\n";


	    std::cout
            <<"[CHANNEL] bar="<<barID
            <<" side="<<side
            <<" channelID="<<channelID
            <<" q-range defect="<<summary.qRangeDefect
            <<" transition base=" <<summary.transitionMeanBasePs<<" ps"
            <<" transition corrected="<<summary.transitionMeanCorrectedPs <<" ps"
            <<std::endl;

            if(makePerChannelPlots)
            {
                const std::string thisChannelDir=Form("%s/bar%02d_%s_TAC%02d",channelPlotDir.c_str(),barID,side.c_str(),tacID);
                gSystem->mkdir(thisChannelDir.c_str(),true);
                MakePlots(results,thisChannelDir,barID,side,tacID,threshold,t1fineStart,nCycles,range.t1fineMin,range.t1fineMax,comparisonStep);
            }
        }
    }

    summaryText.close();

    SaveTransitionCorrelationGraph(summaries,"L",tacID,threshold,summaryDir+Form("/transitionTime_vs_qRangeDefect_L_th%02d_TAC%02d.pdf",threshold,tacID));

    SaveTransitionCorrelationGraph(summaries,"R",tacID,threshold,summaryDir+Form("/transitionTime_vs_qRangeDefect_R_th%02d_TAC%02d.pdf",threshold,tacID));
 
    SaveTransitionCorrelationBaseCorrected(summaries,"L",tacID,threshold,summaryDir + Form("/transitionTime_base_corrected_vs_qRangeDefect_L_th%02d_TAC%02d.pdf",threshold,tacID));
 
    SaveTransitionCorrelationBaseCorrected(summaries,"R",tacID,threshold,summaryDir + Form("/transitionTime_base_corrected_vs_qRangeDefect_R_th%02d_TAC%02d.pdf",threshold,tacID));

    SaveTransitionVsBarID(summaries,"L",tacID,threshold,summaryDir+ Form("/transitionTime_vs_barID_L_th%02d_TAC%02d.pdf",threshold,tacID));
 
    SaveTransitionVsBarID(summaries,"R",tacID,threshold,summaryDir + Form("/transitionTime_vs_barID_R_th%02d_TAC%02d.pdf",threshold,tacID));
    
    
    
    std::cout <<"\n[OK] All-channel plots saved in:\n" <<outputDir <<std::endl;
}
