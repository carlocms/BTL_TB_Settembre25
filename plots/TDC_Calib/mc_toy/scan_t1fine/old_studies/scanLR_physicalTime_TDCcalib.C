#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMath.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

namespace TDCLRTimeScan
{
    constexpr double kClockPeriodPs = 6250.0;

    enum class GenerationMode
    {
        kBaseIsGenerated,
        kCorrectedIsTruth
    };

    struct TDCCalib
    {
        int portID=-1, slaveID=-1, chipID=-1, channelID=-1, tacID=-1, branch=-1;
        double t0=0.0, a0=0.0, a1=0.0, a2=0.0, sigma=0.0;
    };

    struct LinearCorrection
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        double xMin=0.0, xMax=0.0, scale=1.0, offset=0.0;
        bool valid=false;
    };

    struct T1fineRange
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        int t1fineMin=0, t1fineMax=0;
        double qT1AtMin=0.0, qT1AtMax=0.0;
        bool valid=false;
    };

    struct ChannelPoint
    {
        double trueTimePs=0.0;
        int coarse=0;
        double qPhase=0.0;
        double qBaseGenerated=0.0;
        double t1fineContinuous=0.0;
        double t1fineADC=0.0;
        double qBaseReco=0.0;
        double qCorrectedReco=0.0;
        double timeBaseRecoPs=0.0;
        double timeCorrectedRecoPs=0.0;
    };

    struct LRResults
    {
        std::vector<double> scanIndex, elapsedTimePs;
        std::vector<double> trueTimeL, trueTimeR;
        std::vector<double> t1fineL, t1fineR;
        std::vector<double> coarseL, coarseR, deltaCoarse;
        std::vector<double> qPhaseL, qPhaseR;
        std::vector<double> qBaseGeneratedL, qBaseGeneratedR;
        std::vector<double> qBaseRecoL, qBaseRecoR;
        std::vector<double> qCorrectedRecoL, qCorrectedRecoR;
        std::vector<double> timeBaseL, timeBaseR;
        std::vector<double> timeCorrectedL, timeCorrectedR;
        std::vector<double> deltaTLRTrue, deltaTLRBase, deltaTLRCorrected;
        std::vector<double> residualBase, residualCorrected;
        std::vector<double> scanSameCoarse, scanDifferentCoarse;
        std::vector<double> deltaTLRBaseSameCoarse, deltaTLRCorrectedSameCoarse;
        std::vector<double> deltaTLRBaseDifferentCoarse, deltaTLRCorrectedDifferentCoarse;
        std::vector<double> t1fineLDifferentCoarse, t1fineRDifferentCoarse;
        std::vector<double> deltaTLRBaseDiffVsT1fineL, deltaTLRCorrectedDiffVsT1fineL;
        std::vector<double> deltaTLRBaseDiffVsT1fineR, deltaTLRCorrectedDiffVsT1fineR;
    };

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

    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open TDC calibration file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;
            std::stringstream ss(line);
            TDCCalib c;
            ss>>c.portID>>c.slaveID>>c.chipID>>c.channelID>>c.tacID>>c.branch>>c.t0>>c.a0>>c.a1>>c.a2>>c.sigma;
            if(ss.fail()) continue;
            if(c.chipID==chipID && c.channelID==channelID && c.tacID==tacID && c.branch==branch) { selected=c; return true; }
        }
        std::cerr<<"[ERROR] Missing TDC calibration: chip="<<chipID<<" channel="<<channelID<<" TAC="<<tacID<<" branch="<<branch<<std::endl;
        return false;
    }

    bool LoadLinearCorrection(const std::string& fileName,const int barID,const std::string& side,const int tacID,LinearCorrection& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open linear-correction file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;
            std::stringstream ss(line);
            LinearCorrection c;
            ss>>c.barID>>c.side>>c.tacID>>c.xMin>>c.xMax>>c.scale>>c.offset;
            if(ss.fail()) continue;
            if(c.barID==barID && c.side==side && c.tacID==tacID) { c.valid=true; selected=c; return true; }
        }
        std::cerr<<"[ERROR] Missing linear correction: bar="<<barID<<" side="<<side<<" TAC="<<tacID<<std::endl;
        return false;
    }

    bool LoadT1fineRange(const std::string& fileName,const int barID,const std::string& side,const int tacID,T1fineRange& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open t1fine range file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;
            std::stringstream ss(line);
            T1fineRange r;
            ss>>r.barID>>r.side>>r.tacID>>r.t1fineMin>>r.t1fineMax>>r.qT1AtMin>>r.qT1AtMax;
            if(ss.fail()) continue;
            if(r.barID==barID && r.side==side && r.tacID==tacID) { r.valid=true; selected=r; return true; }
        }
        std::cerr<<"[ERROR] Missing t1fine range: bar="<<barID<<" side="<<side<<" TAC="<<tacID<<std::endl;
        return false;
    }

    double QBaseFromT1fine(const double t1fine,const TDCCalib& c)
    {
        if(std::abs(c.a2)<1.e-14)
        {
            if(std::abs(c.a1)<1.e-14) throw std::runtime_error("Invalid TDC calibration: a1 and a2 are zero.");
            return (t1fine-c.a0)/c.a1;
        }
        const double discr=c.a1*c.a1-4.0*c.a2*(c.a0-t1fine);
        if(discr<0.0) throw std::runtime_error(Form("Negative discriminant for t1fine=%.6f",t1fine));
        return (-c.a1+std::sqrt(discr))/(2.0*c.a2);
    }

    double T1fineFromQBase(const double qBase,const TDCCalib& c)
    {
        return c.a0+c.a1*qBase+c.a2*qBase*qBase;
    }

    double ApplyLinearCorrection(const double qBase,const LinearCorrection& c)
    {
        return c.scale*qBase+c.offset;
    }

    double RemoveLinearCorrection(const double qCorrected,const LinearCorrection& c)
    {
        if(std::abs(c.scale)<1.e-14) throw std::runtime_error("Invalid linear correction: scale is zero.");
        return (qCorrected-c.offset)/c.scale;
    }

// ----------------------------------------------------------------------------------------------------

    void PhaseFromPhysicalTime(const double trueTimePs,const TDCCalib& calib,int& coarse,double& qPhase)
    {
        const double u=trueTimePs/kClockPeriodPs+calib.t0;
        coarse=static_cast<int>(std::ceil(u+0.5-1.e-12));
        qPhase=static_cast<double>(coarse)-u;
        if(qPhase<0.5 && qPhase>0.5-1.e-10) qPhase=0.5;
        if(qPhase>=1.5 && qPhase<1.5+1.e-10) qPhase=std::nextafter(1.5,0.5);
        if(qPhase<0.5 || qPhase>=1.5) throw std::runtime_error(Form("Generated q phase %.12f outside [0.5,1.5).",qPhase));
    }

// ----------------------------------------------------------------------------------------------------

    ChannelPoint BuildChannelPoint(const double trueTimePs,const TDCCalib& calib,const LinearCorrection& correction,const T1fineRange& measuredRange,const bool quantizeT1fine,const GenerationMode generationMode,const bool rejectOutsideMeasuredT1fineRange)
    {
        ChannelPoint point;
        point.trueTimePs=trueTimePs;
        PhaseFromPhysicalTime(trueTimePs,calib,point.coarse,point.qPhase);

        if(generationMode==GenerationMode::kBaseIsGenerated)
            point.qBaseGenerated=point.qPhase;
        else
            point.qBaseGenerated=RemoveLinearCorrection(point.qPhase,correction);

        point.t1fineContinuous=T1fineFromQBase(point.qBaseGenerated,calib);
        point.t1fineADC=quantizeT1fine ? static_cast<double>(std::lround(point.t1fineContinuous)) : point.t1fineContinuous;

        if(rejectOutsideMeasuredT1fineRange)
        {
            if(point.t1fineADC<static_cast<double>(measuredRange.t1fineMin)-0.5 || point.t1fineADC>static_cast<double>(measuredRange.t1fineMax)+0.5)
                throw std::runtime_error(Form("Generated t1fine %.3f outside measured range [%d,%d].",point.t1fineADC,measuredRange.t1fineMin,measuredRange.t1fineMax));
        }

        point.qBaseReco=QBaseFromT1fine(point.t1fineADC,calib);
        point.qCorrectedReco=ApplyLinearCorrection(point.qBaseReco,correction);

        point.timeBaseRecoPs=(static_cast<double>(point.coarse)-point.qBaseReco-calib.t0)*kClockPeriodPs;
        point.timeCorrectedRecoPs=(static_cast<double>(point.coarse)-point.qCorrectedReco-calib.t0)*kClockPeriodPs;
        return point;
    }

// ----------------------------------------------------------------------------------------------------


    LRResults RunLRTimeScan(const TDCCalib& calibL,const TDCCalib& calibR,const LinearCorrection& corrL,const LinearCorrection& corrR,const T1fineRange& rangeL,const T1fineRange& rangeR,const double timeStepPs,const int nCycles,const double physicalTimeOffsetRPs,const double qStartPhaseL,const int coarseStartL,const bool quantizeT1fine,const GenerationMode generationMode,const bool rejectOutsideMeasuredT1fineRange)
    {
        if(timeStepPs<=0.0) throw std::runtime_error("timeStepPs must be positive.");
        if(nCycles<=0) throw std::runtime_error("nCycles must be positive.");
        if(qStartPhaseL<0.5 || qStartPhaseL>=1.5) throw std::runtime_error("qStartPhaseL must belong to [0.5,1.5).");

        const double trueTimeStartLPs=(static_cast<double>(coarseStartL)-qStartPhaseL-calibL.t0)*kClockPeriodPs;
        const double totalScanTimePs=static_cast<double>(nCycles)*kClockPeriodPs;
        const int nIntervals=static_cast<int>(std::floor(totalScanTimePs/timeStepPs));
        const int nPoints=nIntervals+1;

        LRResults result;

        for(int i=0;i<nPoints;++i)
        {
            const double elapsedPs=static_cast<double>(i)*timeStepPs;
            const double trueTimeLPs=trueTimeStartLPs+elapsedPs;
            const double trueTimeRPs=trueTimeLPs+physicalTimeOffsetRPs;

            ChannelPoint pointL, pointR;
            try
            {
                pointL=BuildChannelPoint(trueTimeLPs,calibL,corrL,rangeL,quantizeT1fine,generationMode,rejectOutsideMeasuredT1fineRange);
                pointR=BuildChannelPoint(trueTimeRPs,calibR,corrR,rangeR,quantizeT1fine,generationMode,rejectOutsideMeasuredT1fineRange);
            }
            catch(const std::exception&)
            {
                if(rejectOutsideMeasuredT1fineRange) continue;
                throw;
            }

            const double deltaTrue=trueTimeLPs-trueTimeRPs;
            const double deltaBase=pointL.timeBaseRecoPs-pointR.timeBaseRecoPs;
            const double deltaCorrected=pointL.timeCorrectedRecoPs-pointR.timeCorrectedRecoPs;
            const int deltaCoarse=pointL.coarse-pointR.coarse;

            result.scanIndex.push_back(i);
            result.elapsedTimePs.push_back(elapsedPs);
            result.trueTimeL.push_back(trueTimeLPs);
            result.trueTimeR.push_back(trueTimeRPs);
            result.t1fineL.push_back(pointL.t1fineADC);
            result.t1fineR.push_back(pointR.t1fineADC);
            result.coarseL.push_back(pointL.coarse);
            result.coarseR.push_back(pointR.coarse);
            result.deltaCoarse.push_back(deltaCoarse);
            result.qPhaseL.push_back(pointL.qPhase);
            result.qPhaseR.push_back(pointR.qPhase);
            result.qBaseGeneratedL.push_back(pointL.qBaseGenerated);
            result.qBaseGeneratedR.push_back(pointR.qBaseGenerated);
            result.qBaseRecoL.push_back(pointL.qBaseReco);
            result.qBaseRecoR.push_back(pointR.qBaseReco);
            result.qCorrectedRecoL.push_back(pointL.qCorrectedReco);
            result.qCorrectedRecoR.push_back(pointR.qCorrectedReco);
            result.timeBaseL.push_back(pointL.timeBaseRecoPs);
            result.timeBaseR.push_back(pointR.timeBaseRecoPs);
            result.timeCorrectedL.push_back(pointL.timeCorrectedRecoPs);
            result.timeCorrectedR.push_back(pointR.timeCorrectedRecoPs);
            result.deltaTLRTrue.push_back(deltaTrue);
            result.deltaTLRBase.push_back(deltaBase);
            result.deltaTLRCorrected.push_back(deltaCorrected);
            result.residualBase.push_back(deltaBase-deltaTrue);
            result.residualCorrected.push_back(deltaCorrected-deltaTrue);

            if(deltaCoarse==0)
            {
                result.scanSameCoarse.push_back(i);
                result.deltaTLRBaseSameCoarse.push_back(deltaBase);
                result.deltaTLRCorrectedSameCoarse.push_back(deltaCorrected);
            }
            else
            {
                result.scanDifferentCoarse.push_back(i);
                result.deltaTLRBaseDifferentCoarse.push_back(deltaBase);
                result.deltaTLRCorrectedDifferentCoarse.push_back(deltaCorrected);
                result.t1fineLDifferentCoarse.push_back(pointL.t1fineADC);
                result.t1fineRDifferentCoarse.push_back(pointR.t1fineADC);
                result.deltaTLRBaseDiffVsT1fineL.push_back(deltaBase);
                result.deltaTLRCorrectedDiffVsT1fineL.push_back(deltaCorrected);
                result.deltaTLRBaseDiffVsT1fineR.push_back(deltaBase);
                result.deltaTLRCorrectedDiffVsT1fineR.push_back(deltaCorrected);
            }
        }
        return result;
    }

    void PrepareCanvas(TCanvas* canvas)
    {
        canvas->SetTickx(1); canvas->SetTicky(1);
        canvas->SetLeftMargin(0.14); canvas->SetRightMargin(0.06);
        canvas->SetBottomMargin(0.13); canvas->SetTopMargin(0.10);
    }

    void DrawCMSLabel()
    {
        TLatex latex; latex.SetNDC();
        latex.SetTextFont(61); latex.SetTextSize(0.05); latex.DrawLatex(0.14,0.91,"CMS");
        latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.23,0.91,"Private work");
        latex.SetTextFont(42); latex.SetTextSize(0.038); latex.DrawLatex(0.70,0.91,"BTL Test Beam");
    }

    void DrawConfigurationLabel(const int barID,const int tacIDL,const int tacIDR,const double physicalOffsetRPs,const double timeStepPs,const GenerationMode mode,const double x=0.17,const double y=0.84)
    {
        TLatex latex; latex.SetNDC(); latex.SetTextFont(42); latex.SetTextSize(0.030);
        latex.DrawLatex(x,y,Form("DUT Bar %02d, TAC L/R = %d/%d, #Deltat_{R-L}^{true}=%.0f ps, step=%.0f ps",barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs));
        latex.DrawLatex(x,y-0.045,mode==GenerationMode::kBaseIsGenerated ? "generation: physical phase #equiv qT1_{base/raw}" : "generation: physical phase #equiv qT1_{corrected}");
    }

    void StyleGraph(TGraph* graph,const int color,const int markerStyle,const double markerSize=0.65)
    {
        graph->SetLineColor(color); graph->SetMarkerColor(color); graph->SetMarkerStyle(markerStyle); graph->SetMarkerSize(markerSize); graph->SetLineWidth(2); graph->GetYaxis()->SetTitleOffset(1.2);
    }

    void SetCommonYRange(TGraph* first,TGraph* second,const double bottomFraction=0.08,const double topFraction=0.25)
    {
        if(!first || first->GetN()<=0) return;
        double yMin=TMath::MinElement(first->GetN(),first->GetY());
        double yMax=TMath::MaxElement(first->GetN(),first->GetY());
        if(second && second->GetN()>0)
        {
            yMin=std::min(yMin,TMath::MinElement(second->GetN(),second->GetY()));
            yMax=std::max(yMax,TMath::MaxElement(second->GetN(),second->GetY()));
        }
        double span=yMax-yMin;
        if(span<=0.0) span=std::max(1.0,std::abs(yMin)*0.1);
        first->GetYaxis()->SetRangeUser(yMin-bottomFraction*span,yMax+topFraction*span);
    }

    void SaveDeltaTLRVsScanIndex(const LRResults& r,const std::string& outputFile,const int barID,const int tacIDL,const int tacIDR,const double physicalOffsetRPs,const double timeStepPs,const GenerationMode mode)
    {
        if(r.scanIndex.empty()) return;
        TCanvas* canvas=new TCanvas(Form("cDeltaTLRScan_bar%02d",barID),"",1000,750);
        PrepareCanvas(canvas);
        TGraph* gBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTLRBase.data());
        TGraph* gCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTLRCorrected.data());
        gBase->SetTitle(";scan index i;t_{L}-t_{R} [ps]");
        StyleGraph(gBase,kRed+1,20,0.50); StyleGraph(gCorrected,kBlue+1,24,0.50);
        SetCommonYRange(gBase,gCorrected,0.08,0.28);
        gBase->Draw("APL"); gCorrected->Draw("PL SAME");

        TGraph* gDifferentBase=nullptr; TGraph* gDifferentCorrected=nullptr;
        if(!r.scanDifferentCoarse.empty())
        {
            gDifferentBase=new TGraph(r.scanDifferentCoarse.size(),r.scanDifferentCoarse.data(),r.deltaTLRBaseDifferentCoarse.data());
            gDifferentCorrected=new TGraph(r.scanDifferentCoarse.size(),r.scanDifferentCoarse.data(),r.deltaTLRCorrectedDifferentCoarse.data());
            StyleGraph(gDifferentBase,kBlack,29,1.30); StyleGraph(gDifferentCorrected,kBlack,29,1.30);
            gDifferentBase->Draw("P SAME"); gDifferentCorrected->Draw("P SAME");
        }

        TLegend* legend=new TLegend(0.52,0.70,0.88,0.87);
        legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.032);
        legend->AddEntry(gBase,"base TDC reconstruction","lp");
        legend->AddEntry(gCorrected,"linear-corrected reconstruction","lp");
        if(gDifferentBase) legend->AddEntry(gDifferentBase,"T_{coarse,L} #neq T_{coarse,R}","p");
        legend->Draw();
        DrawConfigurationLabel(barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode); DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas; delete gBase; delete gCorrected; if(gDifferentBase) delete gDifferentBase; if(gDifferentCorrected) delete gDifferentCorrected;
    }

    void SaveDeltaTLRVsT1fine(const std::vector<double>& t1fine,const std::vector<double>& deltaT,const std::vector<double>& t1fineDifferentCoarse,const std::vector<double>& deltaTDifferentCoarse,const std::string& xTitle,const std::string& outputFile,const std::string& canvasName,const int barID,const int tacIDL,const int tacIDR,const double physicalOffsetRPs,const double timeStepPs,const GenerationMode mode,const int color)
    {
        if(t1fine.empty() || deltaT.empty()) return;
        TCanvas* canvas=new TCanvas(canvasName.c_str(),"",1000,750);
        PrepareCanvas(canvas);
        TGraph* graph=new TGraph(t1fine.size(),t1fine.data(),deltaT.data());
        graph->SetTitle(Form(";%s;t_{L}-t_{R} [ps]",xTitle.c_str()));
        StyleGraph(graph,color,20,0.55); graph->Draw("AP");
        TGraph* graphDifferent=nullptr;
        if(!t1fineDifferentCoarse.empty())
        {
            graphDifferent=new TGraph(t1fineDifferentCoarse.size(),t1fineDifferentCoarse.data(),deltaTDifferentCoarse.data());
            StyleGraph(graphDifferent,kBlack,29,1.25); graphDifferent->Draw("P SAME");
        }
        TLegend* legend=new TLegend(0.52,0.72,0.88,0.87);
        legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.032);
        legend->AddEntry(graph,"all scan points","p"); if(graphDifferent) legend->AddEntry(graphDifferent,"T_{coarse,L} #neq T_{coarse,R}","p"); legend->Draw();
        DrawConfigurationLabel(barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode); DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas; delete graph; if(graphDifferent) delete graphDifferent;
    }

    void SaveResidualVsScanIndex(const LRResults& r,const std::string& outputFile,const int barID,const int tacIDL,const int tacIDR,const double physicalOffsetRPs,const double timeStepPs,const GenerationMode mode)
    {
        if(r.scanIndex.empty()) return;
        TCanvas* canvas=new TCanvas(Form("cResidual_bar%02d",barID),"",1000,750); PrepareCanvas(canvas);
        TGraph* gBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualBase.data());
        TGraph* gCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualCorrected.data());
        gBase->SetTitle(";scan index i;#Delta t_{LR}^{reco}-#Delta t_{LR}^{true} [ps]");
        StyleGraph(gBase,kRed+1,20,0.50); StyleGraph(gCorrected,kBlue+1,24,0.50); SetCommonYRange(gBase,gCorrected,0.10,0.25);
        gBase->Draw("APL"); gCorrected->Draw("PL SAME");
        TLine* lineZero=new TLine(r.scanIndex.front(),0.0,r.scanIndex.back(),0.0); lineZero->SetLineStyle(2); lineZero->SetLineWidth(2); lineZero->SetLineColor(kGray+2); lineZero->Draw("SAME");
        TLegend* legend=new TLegend(0.52,0.72,0.88,0.87); legend->SetBorderSize(0); legend->SetFillStyle(0); legend->SetTextFont(42); legend->SetTextSize(0.032); legend->AddEntry(gBase,"base TDC reconstruction","lp"); legend->AddEntry(gCorrected,"linear-corrected reconstruction","lp"); legend->Draw();
        DrawConfigurationLabel(barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode); DrawCMSLabel(); canvas->SaveAs(outputFile.c_str());
        delete canvas; delete gBase; delete gCorrected; delete lineZero;
    }

    void MakePlots(const LRResults& r,const std::string& outputDir,const int barID,const int tacIDL,const int tacIDR,const int threshold,const double physicalOffsetRPs,const double timeStepPs,const int nCycles,const bool quantizeT1fine,const GenerationMode mode)
    {
        const std::string modeLabel=mode==GenerationMode::kBaseIsGenerated ? "baseGenerated" : "correctedTruth";
        const std::string suffix=Form("_bar%02d_TAC_L%02d_TAC_R%02d_th%02d_offsetR%+.0fps_step%.0fps_nCycles%d_quant%d_%s.pdf",barID,tacIDL,tacIDR,threshold,physicalOffsetRPs,timeStepPs,nCycles,static_cast<int>(quantizeT1fine),modeLabel.c_str());
        const std::string dirScan=outputDir+"/deltaTLR_vs_scan";
        const std::string dirT1fine=outputDir+"/deltaTLR_vs_t1fine";
        const std::string dirResidual=outputDir+"/residuals";
        gSystem->mkdir(dirScan.c_str(),true); gSystem->mkdir(dirT1fine.c_str(),true); gSystem->mkdir(dirResidual.c_str(),true);

        SaveDeltaTLRVsScanIndex(r,dirScan+"/deltaTLR_base_corrected_overlay"+suffix,barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode);
        SaveResidualVsScanIndex(r,dirResidual+"/deltaTLR_residual_overlay"+suffix,barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode);

        SaveDeltaTLRVsT1fine(r.t1fineL,r.deltaTLRBase,r.t1fineLDifferentCoarse,r.deltaTLRBaseDiffVsT1fineL,"t1fine_{L} [ADC]",dirT1fine+"/deltaTLR_base_vs_t1fineL"+suffix,Form("cDeltaTLRBaseVsT1fineL_bar%02d",barID),barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode,kRed+1);
        SaveDeltaTLRVsT1fine(r.t1fineL,r.deltaTLRCorrected,r.t1fineLDifferentCoarse,r.deltaTLRCorrectedDiffVsT1fineL,"t1fine_{L} [ADC]",dirT1fine+"/deltaTLR_corrected_vs_t1fineL"+suffix,Form("cDeltaTLRCorrectedVsT1fineL_bar%02d",barID),barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode,kBlue+1);
        SaveDeltaTLRVsT1fine(r.t1fineR,r.deltaTLRBase,r.t1fineRDifferentCoarse,r.deltaTLRBaseDiffVsT1fineR,"t1fine_{R} [ADC]",dirT1fine+"/deltaTLR_base_vs_t1fineR"+suffix,Form("cDeltaTLRBaseVsT1fineR_bar%02d",barID),barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode,kRed+1);
        SaveDeltaTLRVsT1fine(r.t1fineR,r.deltaTLRCorrected,r.t1fineRDifferentCoarse,r.deltaTLRCorrectedDiffVsT1fineR,"t1fine_{R} [ADC]",dirT1fine+"/deltaTLR_corrected_vs_t1fineR"+suffix,Form("cDeltaTLRCorrectedVsT1fineR_bar%02d",barID),barID,tacIDL,tacIDR,physicalOffsetRPs,timeStepPs,mode,kBlue+1);
    }
}

void scanLR_timeDriven_TDCcalib()
{
    using namespace TDCLRTimeScan;

    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

    const int threshold=10;
    const int tacIDL=1;
    const int tacIDR=1;
    const int chipID=7;
    const int branch=1;

    const double timeStepPs=10.0;
    const int nCycles=5;

    // Positive value: tR_true = tL_true + offset.
    // Therefore true(tL-tR) = -offset.
    const double physicalTimeOffsetRPs=40.0;
    const double qStartPhaseL=0.75;
    const int coarseStartL=0;
    const bool quantizeT1fine=false;

    // Latest requested convention: q from physical time is BASE/RAW.
    const GenerationMode generationMode=GenerationMode::kBaseIsGenerated;

    // For the first conceptual test keep false, otherwise empirical range cuts can remove edge points.
    const bool rejectOutsideMeasuredT1fineRange=false;

    const int selectedBar=8;
    // const int selectedBar=-1; // all bars

    const std::string calibrationFile=
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    const std::string linearCorrectionFile=Form(
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",
        threshold);

    const std::string t1fineRangeFile=Form(
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",
        threshold);

    const std::string modeLabel=generationMode==GenerationMode::kBaseIsGenerated ? "baseGenerated" : "correctedTruth";

    const std::string outputBaseDir=Form(
        "/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/scanLR_timeDriven/th%02d_TAC_L%02d_TAC_R%02d_offsetR%+.0fps_step%.0fps_%s",
        threshold,tacIDL,tacIDR,physicalTimeOffsetRPs,timeStepPs,modeLabel.c_str());

    gSystem->mkdir(outputBaseDir.c_str(),true);

    const int firstBar=selectedBar>=0 ? selectedBar : 0;
    const int lastBar =selectedBar>=0 ? selectedBar : 15;

    for(int barID=firstBar;barID<=lastBar;++barID)
    {
        int channelIDL=-1, channelIDR=-1;
        if(!GetChannelID(barID,"L",channelIDL) || !GetChannelID(barID,"R",channelIDR)) { std::cerr<<"[WARNING] Cannot map L/R channels for bar "<<barID<<std::endl; continue; }

        TDCCalib calibL,calibR;
        LinearCorrection corrL,corrR;
        T1fineRange rangeL,rangeR;

        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDL,tacIDL,branch,calibL)) continue;
        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDR,tacIDR,branch,calibR)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacIDL,corrL)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacIDR,corrR)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"L",tacIDL,rangeL)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"R",tacIDR,rangeR)) continue;

        LRResults result;
        try
        {
            result=RunLRTimeScan(calibL,calibR,corrL,corrR,rangeL,rangeR,timeStepPs,nCycles,physicalTimeOffsetRPs,qStartPhaseL,coarseStartL,quantizeT1fine,generationMode,rejectOutsideMeasuredT1fineRange);
        }
        catch(const std::exception& error)
        {
            std::cerr<<"[ERROR] bar "<<barID<<": "<<error.what()<<std::endl;
            continue;
        }

        if(result.scanIndex.empty()) { std::cerr<<"[WARNING] Empty result for bar "<<barID<<std::endl; continue; }

        const std::string outputDir=Form("%s/bar%02d",outputBaseDir.c_str(),barID);
        gSystem->mkdir(outputDir.c_str(),true);

        const double meanBase=std::accumulate(result.deltaTLRBase.begin(),result.deltaTLRBase.end(),0.0)/static_cast<double>(result.deltaTLRBase.size());
        const double meanCorrected=std::accumulate(result.deltaTLRCorrected.begin(),result.deltaTLRCorrected.end(),0.0)/static_cast<double>(result.deltaTLRCorrected.size());

        std::cout<<"\n[BAR "<<barID<<"] L channel="<<channelIDL<<" R channel="<<channelIDR<<" generation="<<modeLabel<<" true(tL-tR)="<<-physicalTimeOffsetRPs<<" ps <base>="<<meanBase<<" ps <corrected>="<<meanCorrected<<" ps points="<<result.scanIndex.size()<<" different-coarse="<<result.scanDifferentCoarse.size()<<std::endl;

        MakePlots(result,outputDir,barID,tacIDL,tacIDR,threshold,physicalTimeOffsetRPs,timeStepPs,nCycles,quantizeT1fine,generationMode);
    }

    std::cout<<"\n[OK] Output written under:\n"<<outputBaseDir<<std::endl;
}
