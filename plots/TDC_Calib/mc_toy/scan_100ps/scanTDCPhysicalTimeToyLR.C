#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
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

namespace TDCPhysicalTimeToyLR
{
    constexpr double kClockPeriodPs = 6250.0;
    constexpr double kQMinCorrected = 0.5;
    constexpr double kQMaxCorrected = 1.5;
    constexpr double kQSpanCorrected = kQMaxCorrected-kQMinCorrected;

    struct TDCCalib
    {
        int portID=-1;
        int slaveID=-1;
        int chipID=-1;
        int channelID=-1;
        int tacID=-1;
        int branch=-1;

        double t0=0.0;
        double a0=0.0;
        double a1=0.0;
        double a2=0.0;
        double sigma=0.0;
    };

    struct LinearCorrection
    {
        int barID=-1;
        std::string side;
        int tacID=-1;

        double xMin=0.0;
        double xMax=0.0;
        double scale=1.0;
        double offset=0.0;

        bool valid=false;
    };

    struct ToyResults
    {
        std::vector<double> scanIndex;
        std::vector<double> trueTimePs;
        std::vector<double> coarse;

        std::vector<double> qTrueCorrected;
        std::vector<double> qTrueRaw;

        std::vector<double> t1fineContinuous;
        std::vector<double> t1fineADC;

        std::vector<double> qRecoRawBase;
        std::vector<double> qRecoCorrected;

        std::vector<double> timeBasePs;
        std::vector<double> timeCorrectedPs;

        std::vector<double> recoDeltaTimeBasePs;
        std::vector<double> recoDeltaTimeCorrectedPs;

        std::vector<double> timeResidualBasePs;
        std::vector<double> timeResidualCorrectedPs;

        std::vector<double> stepIndex;
        std::vector<double> stepTimeBasePs;
        std::vector<double> stepTimeCorrectedPs;
        std::vector<double> stepResidualBasePs;
        std::vector<double> stepResidualCorrectedPs;

        std::vector<double> transitionStepIndex;
        std::vector<double> transitionStepBasePs;
        std::vector<double> transitionStepCorrectedPs;
    };

    struct DeltaTResults
    {
        std::vector<double> scanIndex;
        std::vector<double> trueDeltaTLminusRPs;

        // Absolute channel difference. It contains the arbitrary L/R t0 offset.
        std::vector<double> deltaTBaseAbsolutePs;
        std::vector<double> deltaTCorrectedAbsolutePs;

        // Same curves aligned to the true value at the first scan pair.
        std::vector<double> deltaTBaseAlignedPs;
        std::vector<double> deltaTCorrectedAlignedPs;

        std::vector<double> residualBasePs;
        std::vector<double> residualCorrectedPs;

        std::vector<double> t1fineL;
        std::vector<double> t1fineR;

        std::vector<double> pairStepIndex;
        std::vector<double> deltaTStepBasePs;
        std::vector<double> deltaTStepCorrectedPs;
    };

//------------------------------------------------------------------------------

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

        const auto it=channelMap.find({barID,side});
        if(it==channelMap.end())
            return false;

        channelID=it->second;
        return true;
    }

//------------------------------------------------------------------------------

    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);

        if(!input.is_open())
        {
            std::cerr<<"[ERROR] Cannot open calibration file: "<<fileName<<std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");

            if(first==std::string::npos || line[first]=='#')
                continue;

            std::stringstream ss(line);
            TDCCalib c;

            ss>>c.portID
              >>c.slaveID
              >>c.chipID
              >>c.channelID
              >>c.tacID
              >>c.branch
              >>c.t0
              >>c.a0
              >>c.a1
              >>c.a2
              >>c.sigma;

            if(ss.fail())
                continue;

            if(c.chipID==chipID &&
               c.channelID==channelID &&
               c.tacID==tacID &&
               c.branch==branch)
            {
                selected=c;
                return true;
            }
        }

        std::cerr
            <<"[ERROR] Calibration not found for chipID="<<chipID
            <<", channelID="<<channelID
            <<", tacID="<<tacID
            <<", branch="<<branch
            <<std::endl;

        return false;
    }

//------------------------------------------------------------------------------

    bool LoadLinearCorrection(const std::string& fileName,const int requestedBarID,const std::string& requestedSide,const int requestedTacID,LinearCorrection& correction)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr<<"[ERROR] Cannot open linear-correction file: "<<fileName<<std::endl;
            return false;
        }

        std::string line;

        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");

            if(first==std::string::npos || line[first]=='#')
                continue;

            std::istringstream ss(line);
            LinearCorrection c;

            ss>>c.barID
              >>c.side
              >>c.tacID
              >>c.xMin
              >>c.xMax
              >>c.scale
              >>c.offset;

            if(ss.fail())
                continue;

            if(c.barID==requestedBarID &&
               c.side==requestedSide &&
               c.tacID==requestedTacID)
            {
                c.valid=true;
                correction=c;
                return true;
            }
        }

        std::cerr
            <<"[ERROR] No linear correction found for bar="
            <<requestedBarID
            <<", side="<<requestedSide
            <<", TAC="<<requestedTacID
            <<std::endl;

        return false;
    }

//------------------------------------------------------------------------------

    double T1fineFromQRaw(const double qRaw,const TDCCalib& c)
    {
        return c.a0+c.a1*qRaw+c.a2*qRaw*qRaw;
    }

//------------------------------------------------------------------------------

    double QRawFromT1fine(const double t1fine,const TDCCalib& c)
    {
        if(std::abs(c.a2)<1.e-14)
        {
            if(std::abs(c.a1)<1.e-14)
                throw std::runtime_error("Invalid TDC calibration: a1 and a2 are both zero.");

            return (t1fine-c.a0)/c.a1;
        }

        const double discriminant = c.a1*c.a1-4.0*c.a2*(c.a0-t1fine);

        if(discriminant<0.0)
        {
            throw std::runtime_error(Form("Negative discriminant for t1fine=%.6f: %.8g",t1fine,discriminant));
        }

        return (-c.a1+std::sqrt(discriminant))/(2.0*c.a2);
    }

//------------------------------------------------------------------------------

    double ApplyLinearCorrection(const double qRaw,const LinearCorrection& correction)
    {
        return correction.scale*qRaw+correction.offset;
    }

//------------------------------------------------------------------------------

    double RemoveLinearCorrection(const double qCorrected,const LinearCorrection& correction)
    {
        if(std::abs(correction.scale)<1.e-14)
            throw std::runtime_error("Invalid linear correction: scale is zero.");

        return (qCorrected-correction.offset)/correction.scale;
    }

//------------------------------------------------------------------------------
// Move a corrected qT1 phase forward by deltaTimePs.
// Since t=(coarse-qT1-t0)*6250, increasing physical time decreases qT1.

    void AdvanceCorrectedPhase(double& qCorrected,int& coarse,const double deltaTimePs, const double qRawMin, const double qRawMax)
    {
        qCorrected-=deltaTimePs/kClockPeriodPs;
	double kQSpanBase = qRawMax - qRawMin;

        while(qCorrected<qRawMin)
        {
            qCorrected+=kQSpanBase;
            ++coarse;
        }

        while(qCorrected>qRawMax)
        {
            qCorrected-=kQSpanBase;
            --coarse;
        }
    }

//------------------------------------------------------------------------------

    ToyResults RunToy(const TDCCalib& calib,const LinearCorrection& correction,const double qStartRawAtZero,const double qRawMin, const double qRawMax, const double startOffsetPs,const double timeStepPs,const int nIntervals,const bool quantizeT1fine)
    {
        if(qStartRawAtZero<qRawMin || qStartRawAtZero>qRawMax)
        {
            throw std::runtime_error("qStartBaseAtZero is outside [0.5,1.5].");
        }

        ToyResults r;
 
        double qTrueRaw=qStartRawAtZero; // --> inizializza con il valore inizale di qT1 impostato
        int coarse=0;

        // Apply the requested physical phase shift to the entire scan.
        AdvanceCorrectedPhase(qTrueRaw,coarse,startOffsetPs,qRawMin,qRawMax);

        const int nPoints=nIntervals+1;

        double firstTimeBasePs=0.0;
        double firstTimeCorrectedPs=0.0;

        for(int i=0;i<nPoints;++i)
        {
            const double trueTimePs= startOffsetPs+static_cast<double>(i)*timeStepPs; // --> valore dell'intrvallo temporale teorico cumulativo
            const double qTrueCorrected=ApplyLinearCorrection(qTrueRaw,correction);  // --> Ricava il valore di qT1 Raw da quello Corrected
            const double t1fineContinuous= T1fineFromQRaw(qTrueRaw,calib);            // --> Ricava il valore di t1fine (continuo)
            const double t1fineADC = quantizeT1fine ? static_cast<double>(std::lround(t1fineContinuous)): t1fineContinuous;

            const double qRecoRawBase = QRawFromT1fine(t1fineADC,calib);              // -->Determine il valore di qT1 Raw da t1fine dalla TDC calib
            const double qRecoCorrected = ApplyLinearCorrection(qRecoRawBase,correction); // --> Dal qT1 raw, usa la lin corr per ottenere qT1 Corrected
            const double timeBasePs = (static_cast<double>(coarse) - qRecoRawBase - calib.t0)*kClockPeriodPs; // --> valore del tempo ps (Raw)
            const double timeCorrectedPs = (static_cast<double>(coarse) - qRecoCorrected - calib.t0)*kClockPeriodPs; // --> valore del tempo ps (Corrected)

            if(i==0)
            {
                firstTimeBasePs=timeBasePs; // --> fissa i valori iniziali di tempo ps
                firstTimeCorrectedPs=timeCorrectedPs;
            }

            const double trueDeltaFromFirstPs = static_cast<double>(i)*timeStepPs;    // -->Delta time ps da primo tempo (teorico) [0, 100, 200, etc..]
            const double recoDeltaBasePs = timeBasePs-firstTimeBasePs;                // -->Delta time reco dal primo con qT1 raw
            const double recoDeltaCorrectedPs = timeCorrectedPs-firstTimeCorrectedPs; // -->Delta time reco dal primo con qT1 corr

            r.scanIndex.push_back(static_cast<double>(i));   // --> Scan index
            r.trueTimePs.push_back(trueTimePs);              // --> Valori teorici dello scan in ps 
            r.coarse.push_back(static_cast<double>(coarse)); // --> Valori del TCoarse

            r.qTrueCorrected.push_back(qTrueCorrected);      // --> Valori di qT1 con correzione lungo lo scan
            r.qTrueRaw.push_back(qTrueRaw);                  // --> Valori di qT1 senza correzione lungo lo scan

            r.t1fineContinuous.push_back(t1fineContinuous);  // --> Valori di t1fine lungo lo scan
            r.t1fineADC.push_back(t1fineADC);

            r.qRecoRawBase.push_back(qRecoRawBase);          // --> Valori di qT1 ricostruiti
            r.qRecoCorrected.push_back(qRecoCorrected);      // --> Valori di qT1 ricostruiri e corretti

            r.timeBasePs.push_back(timeBasePs);              // --> valori dei tempi ps ricostruiti lungo lo scan
            r.timeCorrectedPs.push_back(timeCorrectedPs);    // -->valori dei tempi ps ricostruiti lungo lo scan con qT1 corretto

            r.recoDeltaTimeBasePs.push_back(recoDeltaBasePs);           // --> Delta temporale: differenza temporale dal primo tempo 
            r.recoDeltaTimeCorrectedPs.push_back(recoDeltaCorrectedPs); // --> Delta temporale: differenza temporale dal primo tempo con correzione

            r.timeResidualBasePs.push_back(recoDeltaBasePs-trueDeltaFromFirstPs); // --> //Residuo delle differenza temporale dal primo
            r.timeResidualCorrectedPs.push_back(recoDeltaCorrectedPs-trueDeltaFromFirstPs); // --> //Residuo delle differenza temporale dal primo

            AdvanceCorrectedPhase(qTrueRaw,coarse,timeStepPs,qRawMin,qRawMax); // Genstisce il cambio di TCoarse lungo lo scan
        }

        for(std::size_t i=0;i+1<r.scanIndex.size();++i)
        {
            const double stepBase = r.timeBasePs[i+1]-r.timeBasePs[i];               // --> Differenza temporale tempi consecutivi scan
            const double stepCorrected= r.timeCorrectedPs[i+1]-r.timeCorrectedPs[i]; // --> Differenza temporale tempi consecutivi scan con correzione
            const bool isTransition = static_cast<int>(r.coarse[i+1]) != static_cast<int>(r.coarse[i]);

            r.stepIndex.push_back(r.scanIndex[i]);
            r.stepTimeBasePs.push_back(stepBase);
            r.stepTimeCorrectedPs.push_back(stepCorrected);

            r.stepResidualBasePs.push_back(stepBase-timeStepPs);
            r.stepResidualCorrectedPs.push_back(stepCorrected-timeStepPs);

            if(isTransition)
            {
                r.transitionStepIndex.push_back(r.scanIndex[i]);
                r.transitionStepBasePs.push_back(stepBase);
                r.transitionStepCorrectedPs.push_back(stepCorrected);
            }
        }

        return r;
    }

//------------------------------------------------------------------------------
// Pair L[i] with R[i]. This represents the same scan point/event, with R
// delayed by relativeOffsetPs with respect to L.

    DeltaTResults BuildDeltaTResults(const ToyResults& left,const ToyResults& right)
    {
        const std::size_t nPoints = std::min(left.scanIndex.size(),right.scanIndex.size());
        if(nPoints==0) throw std::runtime_error("Cannot build DeltaT from empty scans.");
        DeltaTResults r;

        const double firstTrueDelta = left.trueTimePs[0]-right.trueTimePs[0];                   // --> Differenza temporale teroica tra L e R primo tempo dello scan
        const double firstAbsoluteBase = left.timeBasePs[0]-right.timeBasePs[0];                // --> Differenza misurata BASE tra L e R primo tempo dello scan
        const double firstAbsoluteCorrected = left.timeCorrectedPs[0]-right.timeCorrectedPs[0]; //--> Differenza misurata CORR tra L e R primo tempo dello scan

        for(std::size_t i=0;i<nPoints;++i)
        {
            const double trueDelta = left.trueTimePs[i]-right.trueTimePs[i];                    // --> delta time LR tempi teorici
            const double absoluteBase = left.timeBasePs[i]-right.timeBasePs[i];                 // --> delta time LR tempi misurati BASE
            const double absoluteCorrected = left.timeCorrectedPs[i]-right.timeCorrectedPs[i];  // --> delta time LR tempi misurati CORR

            // Remove the arbitrary constant inter-channel offset while keeping
            // the correct physical DeltaT at the first pair.
            const double alignedBase = absoluteBase-firstAbsoluteBase+firstTrueDelta;                // --> Diff tra delta T LR BASE e TEORICO
            const double alignedCorrected = absoluteCorrected-firstAbsoluteCorrected+firstTrueDelta; // --> Diff tra delta T LR CORR e TEORICO

            r.scanIndex.push_back(static_cast<double>(i));
            r.trueDeltaTLminusRPs.push_back(trueDelta);

            r.deltaTBaseAbsolutePs.push_back(absoluteBase);
            r.deltaTCorrectedAbsolutePs.push_back(absoluteCorrected);

            r.deltaTBaseAlignedPs.push_back(alignedBase);
            r.deltaTCorrectedAlignedPs.push_back(alignedCorrected);

            r.residualBasePs.push_back(alignedBase-trueDelta);          // --> Differenza tra [delta T LR BASE e TEORICO] - delta T teorico
            r.residualCorrectedPs.push_back(alignedCorrected-trueDelta); 

            r.t1fineL.push_back(left.t1fineADC[i]);
            r.t1fineR.push_back(right.t1fineADC[i]);
        }

        for(std::size_t i=0;i+1<nPoints;++i)
        {
            r.pairStepIndex.push_back(static_cast<double>(i));
            r.deltaTStepBasePs.push_back(r.deltaTBaseAlignedPs[i+1]-r.deltaTBaseAlignedPs[i]);
            r.deltaTStepCorrectedPs.push_back(r.deltaTCorrectedAlignedPs[i+1]-r.deltaTCorrectedAlignedPs[i]);
        }

        return r;
    }

//------------------------------------------------------------------------------

    void DrawCMSLabel()
    {
        TLatex latex;
        latex.SetNDC();

        latex.SetTextFont(61);
        latex.SetTextSize(0.05);
        latex.DrawLatex(0.16,0.95,"CMS");

        latex.SetTextFont(52);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.25,0.95,"Preliminary");

        latex.SetTextFont(42);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.61,0.95,"BTL Test Beam");
    }

//------------------------------------------------------------------------------

    void StyleGraph(
        TGraph* graph,
        const int color,
        const int markerStyle,
        const double markerSize=0.65)
    {
        graph->SetLineColor(color);
        graph->SetMarkerColor(color);
        graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerSize(markerSize);
        graph->SetLineWidth(2);
    }

//------------------------------------------------------------------------------

    void PrepareCanvas(TCanvas* canvas)
    {
        canvas->SetTickx(1);
        canvas->SetTicky(1);
        canvas->SetLeftMargin(0.14);
        canvas->SetRightMargin(0.06);
        canvas->SetBottomMargin(0.13);
        canvas->SetTopMargin(0.10);
    }

//------------------------------------------------------------------------------

    TH1D* MakeHistogram(
        const std::string& name,
        const std::string& title,
        const std::vector<double>& values,
        const int nBins=160)
    {
        if(values.empty())
            return nullptr;

        const auto minmax = std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first;
        double xMax=*minmax.second;

        double padding=0.10*(xMax-xMin);

        if(padding<=0.0)
            padding=std::max(1.e-6,0.05*std::abs(xMin));

        TH1D* histogram = new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);

        for(const double value: values)
            histogram->Fill(value);

        return histogram;
    }

//------------------------------------------------------------------------------

    void SaveSingleGraph(
        const std::string& canvasName,
        TGraph* graph,
        const std::string& outputFile,
        const bool drawLine=true)
    {
        TCanvas* canvas=new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);
        PrepareCanvas(canvas);
        graph->Draw(drawLine ? "APL" : "AP");
        DrawCMSLabel();

        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }

//------------------------------------------------------------------------------

    void SaveOverlay(
        const std::string& canvasName,
        TGraph* graphBase,
        TGraph* graphCorrected,
        const std::string& legendBase,
        const std::string& legendCorrected,
        const std::string& outputFile,
        const double referenceY,
        const bool drawReferenceLine,
        TGraph* transitionBase=nullptr,
        TGraph* transitionCorrected=nullptr)
    {
        TCanvas* canvas = new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);

        PrepareCanvas(canvas);
        graphBase->Draw("APL");
        graphCorrected->Draw("PL SAME");

        if(drawReferenceLine)
        {
            canvas->Update();
            const double xMin=graphBase->GetXaxis()->GetXmin();
            const double xMax=graphBase->GetXaxis()->GetXmax();

            TLine* line=new TLine(xMin,referenceY,xMax,referenceY);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");
        }

        if(transitionBase) transitionBase->Draw("P SAME");
        if(transitionCorrected) transitionCorrected->Draw("P SAME");

        TLegend* legend=new TLegend(0.57,0.73,0.88,0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(graphBase,legendBase.c_str(),"lp");
        legend->AddEntry(graphCorrected,legendCorrected.c_str(),"lp");
        if(transitionBase) legend->AddEntry(transitionBase,"coarse transition","p");

        legend->Draw();
        DrawCMSLabel();

        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }

//------------------------------------------------------------------------------
// Per-channel plots, analogous to the original macro.

    void MakeChannelPlots(
        const ToyResults& r,
        const std::string& outputDir,
        const int barID,
        const std::string& side,
        const int tacID,
        const int threshold,
        const double timeStepPs)
    {
        const std::string suffix=Form("_bar%02d_%s_TAC%02d_th%02d.pdf",barID,side.c_str(),tacID,threshold);
        TGraph* gCoarse=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.coarse.data());
        gCoarse->SetTitle(";scan index i;T_{coarse}");
        StyleGraph(gCoarse,kBlack,20);
        SaveSingleGraph("cCoarse_"+side,gCoarse,outputDir+"/CoarseCounter"+suffix);

        TGraph* gQTrueCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qTrueCorrected.data());
        gQTrueCorrected->SetTitle(";scan index i;true corrected qT1");
        StyleGraph(gQTrueCorrected,kBlue+1,20);
        SaveSingleGraph("cQTrueCorrected_"+side,gQTrueCorrected,outputDir+"/QTrueCorrected"+suffix);

        TGraph* gT1fineADC=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineADC.data());
        gT1fineADC->SetTitle(";scan index i;t1fine ADC");
        StyleGraph(gT1fineADC,kBlack,20);
        SaveSingleGraph("cT1fineADC_"+side,gT1fineADC,outputDir+"/T1fineADC"+suffix,false);

        TGraph* gRecoDeltaBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeBasePs.data());
        gRecoDeltaBase->SetTitle(";scan index i;reconstructed #Deltat from first point [ps]");
        StyleGraph(gRecoDeltaBase,kRed+1,20);
	SaveSingleGraph("cgRecoDeltaBase_"+side,gRecoDeltaBase,outputDir+"/gRecoDeltaBase"+suffix,false);

        TGraph* gRecoDeltaCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeCorrectedPs.data());
        gRecoDeltaCorrected->SetTitle(";scan index i;reconstructed #Deltat from first point [ps]");
        StyleGraph(gRecoDeltaCorrected,kBlue+1,24);
	SaveSingleGraph("cgRecoDeltaCorrected_"+side,gRecoDeltaCorrected,outputDir+"/gRecoDeltaCorrected"+suffix,false);
        SaveOverlay("cRecoDelta_"+side,gRecoDeltaBase,gRecoDeltaCorrected,"base calibration","linear-corrected calibration",outputDir+"/RecoDeltaTimeOverlay"+suffix,0.0,false);

        TGraph* gResidualBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.timeResidualBasePs.data());
        gResidualBase->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gResidualBase,kRed+1,20);

        TGraph* gResidualCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.timeResidualCorrectedPs.data());
        gResidualCorrected->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gResidualCorrected,kBlue+1,24);
        SaveOverlay("cResidual_"+side,gResidualBase,gResidualCorrected,"base calibration","linear-corrected calibration",outputDir+"/TimeResidualOverlay"+suffix,0.0,true);

        TGraph* gStepBase=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepTimeBasePs.data());
        gStepBase->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepBase,kRed+1,20);

        TGraph* gStepCorrected=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepTimeCorrectedPs.data());
        gStepCorrected->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepCorrected,kBlue+1,24);

        TGraph* gTransitionBase=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepBasePs.data());
        StyleGraph(gTransitionBase,kBlack,29,1.4);

        TGraph* gTransitionCorrected=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepCorrectedPs.data());
        StyleGraph(gTransitionCorrected,kBlack,29,1.4);
        SaveOverlay("cStep_"+side,gStepBase,gStepCorrected,"base calibration","linear-corrected calibration",outputDir+"/ConsecutiveTimeStepOverlay"+suffix,timeStepPs,true,gTransitionBase,gTransitionCorrected);

        TGraph* gStepResidualBase=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepResidualBasePs.data());
        gStepResidualBase->SetTitle(Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualBase,kRed+1,20);

        TGraph* gStepResidualCorrected=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepResidualCorrectedPs.data());
        gStepResidualCorrected->SetTitle(Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualCorrected,kBlue+1,24);
        SaveOverlay("cStepResidual_"+side,gStepResidualBase,gStepResidualCorrected,"base calibration","linear-corrected calibration",outputDir+"/ConsecutiveTimeStepResidualOverlay"+suffix,0.0,true);
    }

//------------------------------------------------------------------------------

    void MakeDeltaTPlots(
        const DeltaTResults& r,
        const std::string& outputDir,
        const int barID,
        const int tacIDL,
        const int tacIDR,
        const int threshold,
        const double relativeOffsetPs)
    {
        const std::string suffix=Form("_bar%02d_TAC_L%02d_TAC_R%02d_th%02d_offset%.0fps.pdf",barID,tacIDL,tacIDR,threshold,relativeOffsetPs);

        // Absolute L-R. This retains the channel-dependent constant t0 offset.
        TGraph* gAbsoluteBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTBaseAbsolutePs.data());
        gAbsoluteBase->SetTitle(";scan-pair index i;t_{L}-t_{R}, absolute [ps]");
        StyleGraph(gAbsoluteBase,kRed+1,20);

        TGraph* gAbsoluteCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTCorrectedAbsolutePs.data());
        gAbsoluteCorrected->SetTitle(";scan-pair index i;t_{L}-t_{R}, absolute [ps]");
        StyleGraph(gAbsoluteCorrected,kBlue+1,24);
        SaveOverlay("cDeltaTAbsolute",gAbsoluteBase,gAbsoluteCorrected,"base calibration","linear-corrected calibration",outputDir+"/DeltaTAbsoluteOverlay"+suffix,0.0,false);

        // Aligned L-R, suitable for studying only the scan-dependent structure.
        TGraph* gAlignedBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTBaseAlignedPs.data());
        gAlignedBase->SetTitle(";scan-pair index i;aligned t_{L}-t_{R} [ps]");
        StyleGraph(gAlignedBase,kRed+1,20);

        TGraph* gAlignedCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTCorrectedAlignedPs.data());
        gAlignedCorrected->SetTitle(";scan-pair index i;aligned t_{L}-t_{R} [ps]");
        StyleGraph(gAlignedCorrected,kBlue+1,24);
        const double trueDelta=r.trueDeltaTLminusRPs.empty() ? -relativeOffsetPs: r.trueDeltaTLminusRPs.front();
        SaveOverlay("cDeltaTAligned",gAlignedBase,gAlignedCorrected,"base calibration","linear-corrected calibration",outputDir+"/DeltaTAlignedOverlay"+suffix,trueDelta,true);

        // DeltaT residual.
        TGraph* gResidualBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualBasePs.data());
        gResidualBase->SetTitle(";scan-pair index i;(t_{L}-t_{R})_{reco}-(t_{L}-t_{R})_{true} [ps]");
        StyleGraph(gResidualBase,kRed+1,20);

        TGraph* gResidualCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.residualCorrectedPs.data());
        gResidualCorrected->SetTitle(";scan-pair index i;(t_{L}-t_{R})_{reco}-(t_{L}-t_{R})_{true} [ps]");
        StyleGraph(gResidualCorrected,kBlue+1,24);
        SaveOverlay("cDeltaTResidual",gResidualBase,gResidualCorrected,"base calibration","linear-corrected calibration",outputDir+"/DeltaTResidualOverlay"+suffix,0.0,true);

        // Variation of L-R from one pair to the next. The true expectation is 0.
        TGraph* gPairStepBase=new TGraph(r.pairStepIndex.size(),r.pairStepIndex.data(),r.deltaTStepBasePs.data());
        gPairStepBase->SetTitle(";scan-pair index i;#Delta(t_{L}-t_{R}) between pairs [ps]");
        StyleGraph(gPairStepBase,kRed+1,20);

        TGraph* gPairStepCorrected=new TGraph(r.pairStepIndex.size(),r.pairStepIndex.data(),r.deltaTStepCorrectedPs.data());
        gPairStepCorrected->SetTitle(";scan-pair index i;#Delta(t_{L}-t_{R}) between pairs [ps]");
        StyleGraph(gPairStepCorrected,kBlue+1,24);
        SaveOverlay("cDeltaTPairStep",gPairStepBase,gPairStepCorrected,"base calibration","linear-corrected calibration",outputDir+"/DeltaTConsecutivePairStep"+suffix,0.0,true);

        // Residual versus t1fine L.
        {
            TCanvas* canvas=new TCanvas("cDeltaTResidualVsT1fineL","",1000,750);
            PrepareCanvas(canvas);
            TGraph* base=new TGraph(r.t1fineL.size(),r.t1fineL.data(),r.residualBasePs.data());
            base->SetTitle(";t1fine_{L};#DeltaT residual [ps]");
            StyleGraph(base,kRed+1,20);
            
	    TGraph* corrected=new TGraph(r.t1fineL.size(),r.t1fineL.data(),r.residualCorrectedPs.data());
            StyleGraph(corrected,kBlue+1,24);
            base->Draw("AP");
            corrected->Draw("P SAME");

            TLegend* legend=new TLegend(0.57,0.74,0.88,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(base,"base calibration","p");
            legend->AddEntry(corrected,"linear-corrected calibration","p");
            legend->Draw();
            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/DeltaTResidualVsT1fineL"+suffix).c_str());
            delete canvas;
        }

        // Residual versus t1fine R.
        {
            TCanvas* canvas=new TCanvas(
                "cDeltaTResidualVsT1fineR",
                "",
                1000,
                750);

            PrepareCanvas(canvas);

            TGraph* base=new TGraph(
                r.t1fineR.size(),
                r.t1fineR.data(),
                r.residualBasePs.data());

            base->SetTitle(
                ";t1fine_{R};#DeltaT residual [ps]");

            StyleGraph(base,kRed+1,20);

            TGraph* corrected=new TGraph(
                r.t1fineR.size(),
                r.t1fineR.data(),
                r.residualCorrectedPs.data());

            StyleGraph(corrected,kBlue+1,24);

            base->Draw("AP");
            corrected->Draw("P SAME");

            TLegend* legend=new TLegend(0.57,0.74,0.88,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(base,"base calibration","p");
            legend->AddEntry(corrected,"linear-corrected calibration","p");
            legend->Draw();

            DrawCMSLabel();

            canvas->SaveAs(
                (outputDir+"/DeltaTResidualVsT1fineR"+suffix).c_str());

            delete canvas;
        }

        // Residual distributions.
        TH1D* hBase=MakeHistogram("hDeltaTResidualBase",";#DeltaT residual [ps];entries",r.residualBasePs,120);
        TH1D* hCorrected=MakeHistogram("hDeltaTResidualCorrected",";#DeltaT residual [ps];entries",r.residualCorrectedPs,120);

        if(hBase && hCorrected)
        {
            hBase->SetLineColor(kRed+1);
            hBase->SetLineWidth(2);

            hCorrected->SetLineColor(kBlue+1);
            hCorrected->SetLineWidth(2);

            TCanvas* canvas=new TCanvas("cHDeltaTResidual","",1000,750);
            PrepareCanvas(canvas);

            const double maximum=std::max(hBase->GetMaximum(),hCorrected->GetMaximum());
            hBase->SetMaximum(1.25*maximum);
            hBase->Draw("HIST");
            hCorrected->Draw("HIST SAME");

            TLine* zeroLine=new TLine(0.0,0.0,0.0,1.25*maximum);
            zeroLine->SetLineStyle(2);
            zeroLine->SetLineWidth(2);
            zeroLine->SetLineColor(kGray+2);
            zeroLine->Draw("SAME");

            TLegend* legend=new TLegend(0.57,0.74,0.88,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(hBase,"base calibration","l");
            legend->AddEntry(hCorrected,"linear-corrected calibration","l");

            legend->Draw();
            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/HDeltaTResidual"+suffix).c_str());

            delete canvas;
        }
    }

//------------------------------------------------------------------------------

    void PrintChannelSummary(
        const std::string& side,
        const int channelID,
        const TDCCalib& calibration,
        const LinearCorrection& correction)
    {
        const double qRawMin= std::min(correction.xMin,correction.xMax);
        const double qRawMax=std::max(correction.xMin,correction.xMax);
        const double qRawSpan=qRawMax-qRawMin;
        const double predictedBoundaryJumpPs=(1.0-qRawSpan)*kClockPeriodPs;

        std::cout
            <<"\n--- Side "<<side<<" ---\n"
            <<"channelID                 : "<<channelID<<"\n"
            <<"TDC t0                    : "<<calibration.t0<<"\n"
            <<"raw qT1 interval          : ["
            <<qRawMin<<", "<<qRawMax<<"]\n"
            <<"raw qT1 span              : "<<qRawSpan<<"\n"
            <<"predicted boundary offset : "
            <<predictedBoundaryJumpPs<<" ps\n"
            <<"linear scale              : "
            <<correction.scale<<"\n"
            <<"linear offset             : "
            <<correction.offset<<"\n"
            <<"corr(raw min)             : "
            <<ApplyLinearCorrection(qRawMin,correction)<<"\n"
            <<"corr(raw max)             : "
            <<ApplyLinearCorrection(qRawMax,correction)
            <<std::endl;
    }
}

//==============================================================================
// Main macro
//==============================================================================

void scanTDCPhysicalTimeToyLR()
{
    using namespace TDCPhysicalTimeToyLR;

    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    // =====================================================================
    // USER PARAMETERS
    // =====================================================================

    const int barID=8;

    // The TAC IDs may be set independently for L and R.
    const int tacIDL=1;
    const int tacIDR=1;

    const int threshold=10;
    const int chipID=7;
    const int branch=1;

    // Both scans advance in steps of 100 ps.
    const double timeStepPs=100.0;

    // R is delayed by 80 ps with respect to L:
    // tL(i)=i*100 ps
    // tR(i)=80 ps+i*100 ps
    const double relativeOffsetPs=80.0;

    const int nCycles=5;

    // Corrected qT1 phase corresponding to t=0 for the L scan.
    const double qStartRawAtZero=1.20;

    // true  -> round t1fine to the nearest integer ADC code
    // false -> pure floating-point closure test
    const bool quantizeT1fine=false;

    const std::string calibrationFile="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string linearCorrectionDirectory="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string linearCorrectionFile=Form("%s/DUT_linearCorrection_th%02d.txt",linearCorrectionDirectory.c_str(),threshold);
    const std::string outputDir="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/mc_toy/plots_scanTDCPhysicalTimeToyLR";
    gSystem->mkdir(outputDir.c_str(),true);

    if(timeStepPs<=0.0)
    {
        std::cerr<<"[ERROR] timeStepPs must be positive."<<std::endl;
        return;
    }

    if(relativeOffsetPs<0.0)
    {
        std::cerr<<"[ERROR] relativeOffsetPs must be non-negative."<<std::endl;
        return;
    }

    if(nCycles<=0)
    {
        std::cerr<<"[ERROR] nCycles must be positive."<<std::endl;
        return;
    }

    int channelIDL=-1;
    int channelIDR=-1;

    if(!GetChannelID(barID,"L",channelIDL) || !GetChannelID(barID,"R",channelIDR))
    {
        std::cerr<<"[ERROR] Invalid bar ID: "<<barID<<std::endl;
        return;
    }

    TDCCalib calibL;
    TDCCalib calibR;

    if(!LoadTDCCalibration(calibrationFile,chipID,channelIDL,tacIDL,branch,calibL))
    {
        return;
    }

    if(!LoadTDCCalibration(calibrationFile,chipID,channelIDR,tacIDR,branch,calibR))
    {
        return;
    }

    LinearCorrection correctionL;
    LinearCorrection correctionR;

    if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacIDL,correctionL))
    {
        return;
    }

    if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacIDR,correctionR))
    {
        return;
    }


    const double qRawMinL = std::min(correctionL.xMin,correctionL.xMax);
    const double qRawMaxL = std::max(correctionL.xMin,correctionL.xMax);
    const double qRawMinR = std::min(correctionR.xMin,correctionR.xMax);
    const double qRawMaxR = std::max(correctionR.xMin,correctionR.xMax);
    const double exactIntervals=static_cast<double>(nCycles)*kClockPeriodPs/timeStepPs;
    const int nIntervals=static_cast<int>(std::lround(exactIntervals));

    if(std::abs(exactIntervals-nIntervals)>1.e-9)
    {
        std::cerr
            <<"[WARNING] timeStepPs does not divide the total scan "
            <<"duration exactly.\n"
            <<"Exact intervals  : "<<exactIntervals<<"\n"
            <<"Rounded intervals: "<<nIntervals
            <<std::endl;
    }

    ToyResults left;
    ToyResults right;
    DeltaTResults deltaT;

    try
    {
        left=RunToy(calibL,correctionL,qStartRawAtZero,qRawMinL,qRawMaxL,0.0,timeStepPs,nIntervals,quantizeT1fine);
        right=RunToy(calibR,correctionR,qStartRawAtZero,qRawMinR,qRawMaxR,relativeOffsetPs,timeStepPs,nIntervals,quantizeT1fine);
        deltaT=BuildDeltaTResults(left,right);
    }
    catch(const std::exception& error)
    {
        std::cerr<<"[ERROR] Toy failed: "<<error.what()<<std::endl;
        return;
    }

    std::cout
        <<"\n=== Two-channel physical-time TDC toy ===\n"
        <<"bar                       : "<<barID<<"\n"
        <<"TAC L / TAC R             : "
        <<tacIDL<<" / "<<tacIDR<<"\n"
        <<"threshold                 : "<<threshold<<"\n"
        <<"time step                 : "<<timeStepPs<<" ps\n"
        <<"R offset relative to L    : "<<relativeOffsetPs<<" ps\n"
        <<"true tL-tR                : "<<-relativeOffsetPs<<" ps\n"
        <<"number of cycles          : "<<nCycles<<"\n"
        <<"number of intervals       : "<<nIntervals<<"\n"
        <<"number of scan pairs      : "<<nIntervals+1<<"\n"
        <<"quantize t1fine           : "
        <<(quantizeT1fine ? "yes" : "no")
        <<std::endl;

    PrintChannelSummary("L",channelIDL,calibL,correctionL);
    PrintChannelSummary("R",channelIDR,calibR,correctionR);
    MakeChannelPlots(left,outputDir,barID,"L",tacIDL,threshold,timeStepPs);
    MakeChannelPlots(right,outputDir,barID,"R",tacIDR,threshold,timeStepPs);
    MakeDeltaTPlots(deltaT,outputDir,barID,tacIDL,tacIDR,threshold,relativeOffsetPs);
    std::cout
        <<"\n[OK] Plots saved in:\n"
        <<outputDir
        <<std::endl;
}
