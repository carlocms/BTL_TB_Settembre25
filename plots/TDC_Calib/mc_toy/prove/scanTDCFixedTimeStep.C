#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLine.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

namespace FixedTimeTDCScan
{

    constexpr double kClockPeriodPs = 6250.0;
    
//----------------------------------------------------------------------------------------------------------------
    struct TDCCalib
    {
        int portID=-1, slaveID=-1, chipID=-1, channelID=-1, tacID=-1, branch=-1;
        double t0=0.0, a0=0.0, a1=0.0, a2=0.0, sigma=0.0;
    };

//----------------------------------------------------------------------------------------------------------------    
    struct T1FineRange
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        double t1fineMin=0.0, t1fineMax=0.0, qT1AtMin=0.0, qT1AtMax=0.0;
    };

 //----------------------------------------------------------------------------------------------------------------   
    struct LinearCorrection
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        double xMin=0.0, xMax=0.0, scale=1.0, offset=0.0;
        bool valid=false;
    };

//----------------------------------------------------------------------------------------------------------------    
    struct ScanResults
    {
        std::vector<double> scanIndex, idealDeltaTimePs, coarseCounter;
        std::vector<double> qGeneratedLocal, t1fineContinuous, t1fineADC;
        std::vector<double> qRecoLocal, qRecoUnwrapped, deltaQReco;
        std::vector<double> recoDeltaTimePs, timeResidualPs, generatedTimeResidualPs;
        std::vector<double> stepScanIndex, consecutiveDeltaQ, consecutiveTimeStepPs;
    };

//----------------------------------------------------------------------------------------------------------------    
    bool GetChannelID(const int barID,const std::string& side,int& channelID)
    {
        static const std::map<std::pair<int,std::string>,int> channelMap =
        {
            {{ 0,"L"}, 4}, {{ 0,"R"},29}, {{ 1,"L"}, 1}, {{ 1,"R"},25},
            {{ 2,"L"}, 0}, {{ 2,"R"},24}, {{ 3,"L"}, 3}, {{ 3,"R"},30},
            {{ 4,"L"}, 2}, {{ 4,"R"},31}, {{ 5,"L"}, 6}, {{ 5,"R"},28},
            {{ 6,"L"}, 7}, {{ 6,"R"},27}, {{ 7,"L"}, 9}, {{ 7,"R"},22},
            {{ 8,"L"}, 5}, {{ 8,"R"},26}, {{ 9,"L"},11}, {{ 9,"R"},21},
            {{10,"L"}, 8}, {{10,"R"},23}, {{11,"L"},12}, {{11,"R"},20},
            {{12,"L"},10}, {{12,"R"},19}, {{13,"L"},14}, {{13,"R"},18},
            {{14,"L"},15}, {{14,"R"},16}, {{15,"L"},13}, {{15,"R"},17}
        };
        const auto it=channelMap.find({barID,side});
        if(it==channelMap.end()) return false;
        channelID=it->second;
        return true;
    }

//----------------------------------------------------------------------------------------------------------------    
    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open calibration file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front()=='#') continue;
            std::stringstream ss(line);
            TDCCalib c;
            ss>>c.portID>>c.slaveID>>c.chipID>>c.channelID>>c.tacID>>c.branch>>c.t0>>c.a0>>c.a1>>c.a2>>c.sigma;
            if(ss.fail()) continue;
            if(c.chipID==chipID && c.channelID==channelID && c.tacID==tacID && c.branch==branch) { selected=c; return true; }
        }
        std::cerr<<"[ERROR] Calibration not found for chipID="<<chipID<<", channelID="<<channelID<<", tacID="<<tacID<<", branch="<<branch<<std::endl;
        return false;
    }

//----------------------------------------------------------------------------------------------------------------    
    bool LoadT1FineRange(const std::string& fileName,const int barID,const std::string& side,const int tacID,T1FineRange& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open t1fine range file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front()=='#') continue;
            std::stringstream ss(line);
            T1FineRange r;
            ss>>r.barID>>r.side>>r.tacID>>r.t1fineMin>>r.t1fineMax>>r.qT1AtMin>>r.qT1AtMax;
            if(ss.fail()) continue;
            if(r.barID==barID && r.side==side && r.tacID==tacID) { selected=r; return true; }
        }
        std::cerr<<"[ERROR] t1fine range not found for barID="<<barID<<", side="<<side<<", tacID="<<tacID<<std::endl;
        return false;
    }

//----------------------------------------------------------------------------------------------------------------    
    bool LoadLinearCorrection(const std::string& fileName,const int requestedBarID,const std::string& requestedSide,const int requestedTacID,LinearCorrection& correction)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open linear-correction file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front()=='#') continue;
            std::istringstream ss(line);
            LinearCorrection c;
            ss>>c.barID>>c.side>>c.tacID>>c.xMin>>c.xMax>>c.scale>>c.offset;
            if(ss.fail()) continue;
            if(c.barID==requestedBarID && c.side==requestedSide && c.tacID==requestedTacID) { c.valid=true; correction=c; return true; }
        }
        std::cerr<<"[ERROR] No linear correction found for bar="<<requestedBarID<<", side="<<requestedSide<<", TAC="<<requestedTacID<<std::endl;
        return false;
    }

//----------------------------------------------------------------------------------------------------------------    
    double T1fineFromQ(const double q,const TDCCalib& c) { return c.a0+c.a1*q+c.a2*q*q; }

//----------------------------------------------------------------------------------------------------------------    
    double QFromT1fine(const double t1fine,const TDCCalib& c)
    {
        if(std::abs(c.a2)<1.e-14)
        {
            if(std::abs(c.a1)<1.e-14) throw std::runtime_error("Invalid calibration: both a1 and a2 are zero.");
            return (t1fine-c.a0)/c.a1;
        }
        const double d=c.a1*c.a1-4.0*c.a2*(c.a0-t1fine);
        if(d<0.0) throw std::runtime_error(Form("Negative discriminant for t1fine=%.6f: %.8g",t1fine,d));
        return (-c.a1+std::sqrt(d))/(2.0*c.a2);
    }

//----------------------------------------------------------------------------------------------------------------    
    double ApplyLinearCorrection(const double qRaw,const LinearCorrection& c) { return c.scale*qRaw+c.offset; }

//----------------------------------------------------------------------------------------------------------------
    double RemoveLinearCorrection(const double qCorrected,const LinearCorrection& c)
    {
        if(std::abs(c.scale)<1.e-14) throw std::runtime_error("Invalid linear correction: scale is zero.");
        return (qCorrected-c.offset)/c.scale;
    }

//----------------------------------------------------------------------------------------------------------------    
    void DrawCMSLabel()
    {
        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(61); latex.SetTextSize(0.05);  latex.DrawLatex(0.16,0.95,"CMS");
        latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.25,0.95,"Preliminary");
        latex.SetTextFont(42); latex.SetTextSize(0.038); latex.DrawLatex(0.61,0.95,"BTL Test Beam");
    }

//----------------------------------------------------------------------------------------------------------------    
    void StyleGraph(TGraph* g,const double markerSize=0.65)
    {
        g->SetMarkerStyle(20); g->SetMarkerSize(markerSize); g->SetLineWidth(2);
    }

//----------------------------------------------------------------------------------------------------------------    
    TH1D* BuildHistogram(const std::string& name,const std::string& title,const std::vector<double>& values,const int nBins=200)
    {
        if(values.empty()) return nullptr;
        const auto mm=std::minmax_element(values.begin(),values.end());
        double xMin=*mm.first, xMax=*mm.second;
        double padding=0.10*(xMax-xMin);
        if(padding<=0.0) padding=std::max(1.e-6,0.05*std::abs(xMin));
        return new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);
    }

//----------------------------------------------------------------------------------------------------------------    
    void SaveGraph(const std::string& canvasName,const std::string& canvasTitle,TGraph* graph,const std::string& outputFile,const bool drawLine=true)
    {
        TCanvas* c=new TCanvas(canvasName.c_str(),canvasTitle.c_str(),1000,750);
        graph->Draw(drawLine ? "APL" : "AP");
        DrawCMSLabel();
        c->SaveAs(outputFile.c_str());
    }

//----------------------------------------------------------------------------------------------------------------    
    void SaveHistogram(const std::string& canvasName,const std::string& canvasTitle,TH1D* h,const std::string& outputFile,const bool logY=false)
    {
        if(!h) return;
        TCanvas* c=new TCanvas(canvasName.c_str(),canvasTitle.c_str(),1000,750);
        if(logY) c->SetLogy();
        h->Draw("HIST");
        DrawCMSLabel();
        c->SaveAs(outputFile.c_str());
    }
 
//----------------------------------------------------------------------------------------------------------------
    ScanResults RunScan(const TDCCalib& calib,const LinearCorrection& correction,const bool useLinearCorrection,
                        const double qStartLocal,const double qLocalMin,const double qLocalMax,
                        const double timeStepPs,const int nIntervals,const bool quantizeT1fine)
    {
        ScanResults r;
        const double qStep = timeStepPs/kClockPeriodPs; // passo dello scan in qT1
        const double localSpan = qLocalMax-qLocalMin;   //rane qT1 max - min misurati
        if(localSpan<=0.0) throw std::runtime_error("Invalid local qT1 interval.");
        if(qStartLocal<qLocalMin || qStartLocal>qLocalMax) throw std::runtime_error("qStartLocal is outside the scan interval.");

        const int nPoints=nIntervals+1;
        double qLocal=qStartLocal;//parte dal valore arbitrario che gli ho fornito di qT1 
        int coarse=0;
        double firstRecoTimePs=0.0, firstGeneratedTimePs=0.0, firstRecoUnwrappedQ=0.0;

        for(int i=0;i<nPoints;++i)
        {
            const double idealDeltaTimePs = static_cast<double>(i)*timeStepPs;
            const double qRawGenerated = useLinearCorrection ? RemoveLinearCorrection(qLocal,correction) : qLocal;
            const double t1fineCont = T1fineFromQ(qRawGenerated,calib);
            const double t1fineDigitized = quantizeT1fine ? static_cast<double>(std::lround(t1fineCont)) : t1fineCont;
            const double qRawReco = QFromT1fine(t1fineDigitized,calib);
            const double qRecoLocal = useLinearCorrection ? ApplyLinearCorrection(qRawReco,correction) : qRawReco;

            const double qRecoUnwrapped=qRecoLocal-static_cast<double>(coarse);
            const double recoTimePs=(static_cast<double>(coarse)-qRecoLocal-calib.t0)*kClockPeriodPs;
            const double generatedTimePs=(static_cast<double>(coarse)-qLocal-calib.t0)*kClockPeriodPs;

            if(i==0)
            {
                firstRecoTimePs=recoTimePs;
                firstGeneratedTimePs=generatedTimePs;
                firstRecoUnwrappedQ=qRecoUnwrapped;
            }

            const double recoDeltaTimePs=recoTimePs-firstRecoTimePs;
            const double generatedDeltaTimePs=generatedTimePs-firstGeneratedTimePs;

            r.scanIndex.push_back(static_cast<double>(i));
            r.idealDeltaTimePs.push_back(idealDeltaTimePs);
            r.coarseCounter.push_back(static_cast<double>(coarse));
            r.qGeneratedLocal.push_back(qLocal);
            r.t1fineContinuous.push_back(t1fineCont);
            r.t1fineADC.push_back(t1fineDigitized);
            r.qRecoLocal.push_back(qRecoLocal);
            r.qRecoUnwrapped.push_back(qRecoUnwrapped);
            r.deltaQReco.push_back(qRecoUnwrapped-firstRecoUnwrappedQ);
            r.recoDeltaTimePs.push_back(recoDeltaTimePs);
            r.timeResidualPs.push_back(recoDeltaTimePs-idealDeltaTimePs);
            r.generatedTimeResidualPs.push_back(generatedDeltaTimePs-idealDeltaTimePs);

            qLocal-=qStep;
            while(qLocal<qLocalMin)
            {
                qLocal+=localSpan;
                ++coarse;
            }
        }

        for(std::size_t i=0;i+1<r.qRecoUnwrapped.size();++i)
        {
            r.stepScanIndex.push_back(r.scanIndex[i]);
            r.consecutiveDeltaQ.push_back(r.qRecoUnwrapped[i+1]-r.qRecoUnwrapped[i]);
            r.consecutiveTimeStepPs.push_back(r.recoDeltaTimePs[i+1]-r.recoDeltaTimePs[i]);
        }
        return r;
    }
//----------------------------------------------------------------------------------------------------------------


    void MakePlots(const ScanResults& r,const std::string& tag,const std::string& label,const std::string& outputDir,
                   const int barID,const std::string& side,const int tacID,const int threshold,
                   const double qLocalMin,const double qLocalMax,const double idealTimeStepPs)
    {
        const std::string suffix=Form("_bar%02d_%s_TAC%02d_th%02d.pdf",barID,side.c_str(),tacID,threshold);

        TGraph* gQGeneratedLocal=new TGraph((int)r.scanIndex.size(),r.scanIndex.data(),r.qGeneratedLocal.data());
        gQGeneratedLocal->SetName(Form("gQGeneratedLocal_%s",tag.c_str()));
        gQGeneratedLocal->SetTitle(Form(";scan index i;generated local qT1 (%s)",label.c_str()));
        StyleGraph(gQGeneratedLocal);
        TCanvas* cQGeneratedLocal=new TCanvas(Form("cQGeneratedLocal_%s",tag.c_str()),"Generated local qT1",1000,750);
        gQGeneratedLocal->Draw("AP");
        cQGeneratedLocal->Update();
        const double xMin=gQGeneratedLocal->GetXaxis()->GetXmin();
        const double xMax=gQGeneratedLocal->GetXaxis()->GetXmax();
        TLine* lMin=new TLine(xMin,qLocalMin,xMax,qLocalMin); lMin->SetLineStyle(2); lMin->SetLineWidth(2); lMin->SetLineColor(kRed); lMin->Draw("SAME");
        TLine* lMax=new TLine(xMin,qLocalMax,xMax,qLocalMax); lMax->SetLineStyle(2); lMax->SetLineWidth(2); lMax->SetLineColor(kRed); lMax->Draw("SAME");
        DrawCMSLabel();
        cQGeneratedLocal->SaveAs(Form("%s/QGeneratedLocal_%s%s",outputDir.c_str(),tag.c_str(),suffix.c_str()));

        auto makeGraph=[&](const std::vector<double>& x,const std::vector<double>& y,
                           const std::string& name,const std::string& title,const std::string& fileStem,const bool line=true)
        {
            TGraph* g=new TGraph((int)x.size(),x.data(),y.data());
            g->SetName(Form("%s_%s",name.c_str(),tag.c_str()));
            g->SetTitle(title.c_str());
            StyleGraph(g);
            SaveGraph(Form("c_%s_%s",name.c_str(),tag.c_str()),title,g,
                      Form("%s/%s_%s%s",outputDir.c_str(),fileStem.c_str(),tag.c_str(),suffix.c_str()),line);
        };

        makeGraph(r.scanIndex,r.t1fineContinuous,"gT1fineContinuous",Form(";scan index i;t1fine continuous (%s)",label.c_str()),"T1fineContinuous");
        makeGraph(r.scanIndex,r.t1fineADC,"gT1fineADC",Form(";scan index i;t1fine ADC (%s)",label.c_str()),"T1fineADC",false);
        makeGraph(r.scanIndex,r.qRecoLocal,"gQRecoLocal",Form(";scan index i;reconstructed local qT1 (%s)",label.c_str()),"QRecoLocal");
        makeGraph(r.scanIndex,r.qRecoUnwrapped,"gQRecoUnwrapped",Form(";scan index i;reconstructed unwrapped qT1 (%s)",label.c_str()),"QRecoUnwrapped");
        makeGraph(r.scanIndex,r.deltaQReco,"gDeltaQReco",Form(";scan index i;#DeltaqT1_{i}=qT1_{i}-qT1_{0} (%s)",label.c_str()),"DeltaQReco");
        makeGraph(r.stepScanIndex,r.consecutiveDeltaQ,"gConsecutiveDeltaQ",Form(";scan index i;qT1[i+1]-qT1[i] (%s)",label.c_str()),"ConsecutiveDeltaQ");
        makeGraph(r.scanIndex,r.recoDeltaTimePs,"gRecoDeltaTime",Form(";scan index i;reconstructed #Deltat from first point [ps] (%s)",label.c_str()),"RecoDeltaTime");
        makeGraph(r.scanIndex,r.timeResidualPs,"gTimeResidual",Form(";scan index i;#Deltat_{reco}-i#times%.0f ps [ps] (%s)",idealTimeStepPs,label.c_str()),"TimeResidual");
        makeGraph(r.scanIndex,r.generatedTimeResidualPs,"gGeneratedTimeResidual",Form(";scan index i;#Deltat_{generated}-i#times%.0f ps [ps] (%s)",idealTimeStepPs,label.c_str()),"GeneratedTimeResidual");
        makeGraph(r.stepScanIndex,r.consecutiveTimeStepPs,"gConsecutiveTimeStep",Form(";scan index i;t[i+1]-t[i] [ps] (%s)",label.c_str()),"ConsecutiveTimeStep");

        TH1D* hDQ=BuildHistogram(Form("hConsecutiveDeltaQ_%s",tag.c_str()),Form(";qT1[i+1]-qT1[i] (%s);entries",label.c_str()),r.consecutiveDeltaQ,250);
        if(hDQ)
        {
            for(double v:r.consecutiveDeltaQ) hDQ->Fill(v);
            SaveHistogram(Form("cHConsecutiveDeltaQ_%s",tag.c_str()),"Consecutive qT1 differences",hDQ,
                          Form("%s/HConsecutiveDeltaQ_%s%s",outputDir.c_str(),tag.c_str(),suffix.c_str()),true);
        }

        TH1D* hDT=BuildHistogram(Form("hConsecutiveTimeStep_%s",tag.c_str()),Form(";t[i+1]-t[i] [ps] (%s);entries",label.c_str()),r.consecutiveTimeStepPs,250);
        if(hDT)
        {
            for(double v:r.consecutiveTimeStepPs) hDT->Fill(v);
            SaveHistogram(Form("cHConsecutiveTimeStep_%s",tag.c_str()),"Consecutive reconstructed time steps",hDT,
                          Form("%s/HConsecutiveTimeStep_%s%s",outputDir.c_str(),tag.c_str(),suffix.c_str()),true);
        }
    }
}



//=================================================================================================
//=================================================================================================


void scanTDCFixedTimeStep()
{
    using namespace FixedTimeTDCScan;

    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    const int barID=8;
    const std::string side="L";
    const int tacID=1;
    const int threshold=10;
    const int chipID=7;
    const int branch=1;

    const double timeStepPs=100.0;
    const int nCycles=4;
    const double qStartCorrected=1.20;
    const bool quantizeT1fine=true;

    const std::string calibrationFile="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string rangeDirectory="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max";
    const std::string rangeFile=Form("%s/DUT_t1fine_ranges_th%02d.txt",rangeDirectory.c_str(),threshold);
    const std::string linearCorrectionDirectory="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string linearCorrectionFile=Form("%s/DUT_t1fine_linearCorrection_th%02d.txt",linearCorrectionDirectory.c_str(),threshold);
    const std::string outputBaseDir="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/mc_toy/plots_scanTDCFixedTimeStep";
    const std::string outputRawDir=outputBaseDir+"/raw";
    const std::string outputCorrectedDir=outputBaseDir+"/linearCorrected";

    gSystem->mkdir(outputBaseDir.c_str(),true);
    gSystem->mkdir(outputRawDir.c_str(),true);
    gSystem->mkdir(outputCorrectedDir.c_str(),true);

    if(timeStepPs<=0.0 || nCycles<=0)
    {
        std::cerr<<"[ERROR] Invalid timeStepPs or nCycles."<<std::endl;
        return;
    }

    int channelID=-1;
    if(!GetChannelID(barID,side,channelID))
    {
        std::cerr<<"[ERROR] Invalid bar/side combination: "<<barID<<" "<<side<<std::endl;
        return;
    }

    TDCCalib calib;
    if(!LoadTDCCalibration(calibrationFile,chipID,channelID,tacID,branch,calib)) return;

    T1FineRange range;
    if(!LoadT1FineRange(rangeFile,barID,side,tacID,range)) return;

    LinearCorrection correction;
    if(!LoadLinearCorrection(linearCorrectionFile,barID,side,tacID,correction)) return;

    const double qRawMin=std::min(correction.xMin,correction.xMax);
    const double qRawMax=std::max(correction.xMin,correction.xMax);
    const double qCorrectedMin=0.5;
    const double qCorrectedMax=1.5;

    double qStartRaw=0.0;
    try { qStartRaw=RemoveLinearCorrection(qStartCorrected,correction); } // -> dato il valore di qStartCorrected (fissato), mi piglio quello non corretto
    catch(const std::exception& e) { std::cerr<<"[ERROR] "<<e.what()<<std::endl; return; }

    if(qStartRaw<qRawMin || qStartRaw>qRawMax)
    {
        std::cerr<<"[ERROR] qStartRaw="<<qStartRaw<<" is outside ["<<qRawMin<<", "<<qRawMax<<"]."<<std::endl;
        return;
    }

    // Determina lo step nello scan qT1 [timeStepPs = 100 ps, kClockPeriodPs = 6250 ps]
    const double qStep = timeStepPs/kClockPeriodPs;
 
    // determina quanti intervalli da 100 ps sono necessari per coprire 4 cicli del periodo del clock
    const int nIntervals=static_cast<int>(std::lround(static_cast<double>(nCycles)*kClockPeriodPs/timeStepPs));
 
    ScanResults rawResults, correctedResults;
    try
    {
        rawResults = RunScan(calib,correction,false,qStartRaw,qRawMin,qRawMax,timeStepPs,nIntervals,quantizeT1fine);

        correctedResults = RunScan(calib,correction,true,qStartCorrected,qCorrectedMin,qCorrectedMax,timeStepPs,nIntervals,quantizeT1fine);
    }
    catch(const std::exception& e)
    {
        std::cerr<<"[ERROR] Scan failed: "<<e.what()<<std::endl;
        return;
    }

    std::cout
        <<"\n=== Fixed-time-step TDC scan ===\n"
        <<"bar / side / TAC       : "<<barID<<" / "<<side<<" / "<<tacID<<"\n"
        <<"chip / channel         : "<<chipID<<" / "<<channelID<<"\n"
        <<"threshold              : "<<threshold<<"\n"
        <<"time step              : "<<timeStepPs<<" ps\n"
        <<"qT1 step magnitude     : "<<qStep<<"\n"
        <<"number of cycles       : "<<nCycles<<"\n"
        <<"number of intervals    : "<<nIntervals<<"\n"
        <<"number of points       : "<<nIntervals+1<<"\n"
        <<"quantize t1fine        : "<<(quantizeT1fine?"yes":"no")<<"\n"
        <<"raw qT1 range          : ["<<qRawMin<<", "<<qRawMax<<"]\n"
        <<"raw qT1 span           : "<<qRawMax-qRawMin<<"\n"
        <<"corrected qT1 range    : ["<<qCorrectedMin<<", "<<qCorrectedMax<<"]\n"
        <<"qStartRaw / corrected  : "<<qStartRaw<<" / "<<qStartCorrected<<"\n"
        <<"scale / offset         : "<<correction.scale<<" / "<<correction.offset<<"\n"
        <<"a0 / a1 / a2           : "<<calib.a0<<" / "<<calib.a1<<" / "<<calib.a2<<"\n"
        <<"t0                     : "<<calib.t0<<"\n"
        <<std::endl;

    MakePlots(rawResults,"raw","base calibration",outputRawDir,barID,side,tacID,threshold,qRawMin,qRawMax,timeStepPs);
    MakePlots(correctedResults,"linearCorrected","linear-corrected calibration",outputCorrectedDir,barID,side,tacID,threshold,qCorrectedMin,qCorrectedMax,timeStepPs);

    std::cout<<"[OK] Raw plots saved in: "<<outputRawDir<<"\n"
             <<"[OK] Corrected plots saved in: "<<outputCorrectedDir<<std::endl;
}
