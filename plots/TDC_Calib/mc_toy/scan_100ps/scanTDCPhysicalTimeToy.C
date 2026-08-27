#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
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

namespace TDCPhysicalTimeToy
{
    constexpr double kClockPeriodPs = 6250.0;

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
        std::vector<double> coarse;
        std::vector<double> trueDeltaTimePs;

        std::vector<double> qTrueCorrected;
        std::vector<double> qTrueRaw;

        std::vector<double> t1fineContinuous;
        std::vector<double> t1fineADC;

        std::vector<double> qRecoRawBase;
        std::vector<double> qRecoCorrected;

        std::vector<double> qRecoUnwrappedBase;
        std::vector<double> qRecoUnwrappedCorrected;

        std::vector<double> deltaQBase;
        std::vector<double> deltaQCorrected;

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

        std::vector<double> nonTransitionStepBasePs;
        std::vector<double> nonTransitionStepCorrectedPs;
    };

//------------------------------------------------------------------------------------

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
        if(it==channelMap.end()) return false;

        channelID=it->second;
        return true;
    }

//------------------------------------------------------------------------------------

    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr<<"[ERROR] Cannot open calibration file: " <<fileName<<std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front()=='#')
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

            if(ss.fail()) continue;

            if(c.chipID==chipID && c.channelID==channelID && c.tacID==tacID && c.branch==branch)
            {
                selected=c;
                return true;
            }
        }

        std::cerr<<"[ERROR] Calibration not found for chipID=" <<chipID <<", channelID="<<channelID <<", tacID="<<tacID <<", branch="<<branch <<std::endl;
        return false;
    }

//------------------------------------------------------------------------------------

    bool LoadLinearCorrection(const std::string& fileName, const int requestedBarID, const std::string& requestedSide, const int requestedTacID, LinearCorrection& correction)
    {
        std::ifstream input(fileName);
        if(!input.is_open())
        {
            std::cerr<<"[ERROR] Cannot open linear-correction file: " <<fileName<<std::endl;
            return false;
        }

        std::string line;
        while(std::getline(input,line))
        {
            if(line.empty() || line.front()=='#')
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

            if(c.barID==requestedBarID && c.side==requestedSide && c.tacID==requestedTacID)
            {
                c.valid=true;
                correction=c;
                return true;
            }
        }
        std::cerr<<"[ERROR] No linear correction found for bar=" <<requestedBarID <<", side="<<requestedSide <<", TAC="<<requestedTacID <<std::endl;
        return false;
    }

//------------------------------------------------------------------------------------    
// Determina il t1fine dal valore del qT1 (dalla TDC calib)

    double T1fineFromQRaw(const double qRaw, const TDCCalib& c)
    {
        return c.a0+c.a1*qRaw+c.a2*qRaw*qRaw;
    }

//------------------------------------------------------------------------------------
// Determina il valore di qT1 da t1fine dalla TDC calib

    double QRawFromT1fine(const double t1fine, const TDCCalib& c)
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
        // Same inverse solution used in the previous TDC scan.
        return (-c.a1+std::sqrt(discriminant))/(2.0*c.a2);
    }

//------------------------------------------------------------------------------------
//applica la correzione lineare al valore di qT1 (non corretto)

    double ApplyLinearCorrection(const double qRaw,const LinearCorrection& c)
    {
        return c.scale*qRaw+c.offset;
    }

//------------------------------------------------------------------------------------
//rimuove la correzione lineare al valore di qT1 (già corretto)

    double RemoveLinearCorrection(const double qCorrected,const LinearCorrection& c)
    {
        if(std::abs(c.scale)<1.e-14)
            throw std::runtime_error("Invalid linear correction: scale is zero.");

        return (qCorrected-c.offset)/c.scale;
    }

//------------------------------------------------------------------------------------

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

//------------------------------------------------------------------------------------

    void StyleGraph(TGraph* graph,const int color,const int markerStyle,const double markerSize=0.65)
    {
        graph->SetLineColor(color);
        graph->SetMarkerColor(color);
        graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerSize(markerSize);
        graph->SetLineWidth(2);
    }

//------------------------------------------------------------------------------------
    
    TH1D* MakeHistogram(const std::string& name,const std::string& title,const std::vector<double>& values,const int nBins=160)
    {
        if(values.empty()) return nullptr;

        const auto minmax = std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first;
        double xMax=*minmax.second;

        double padding=0.10*(xMax-xMin);
        if(padding<=0.0) padding=std::max(1.e-6,0.05*std::abs(xMin));

        TH1D* h=new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);

        for(const double value: values) h->Fill(value);

        return h;
    }

//------------------------------------------------------------------------------------

    ToyResults RunToy(const TDCCalib& calib,const LinearCorrection& correction,const double qStartCorrected,const double timeStepPs,const int nIntervals,const bool quantizeT1fine)
    {
        ToyResults r;

        const double qCorrectedMin = 0.5;
        const double qCorrectedMax = 1.5;
        const double qCorrectedSpan = qCorrectedMax - qCorrectedMin;

        if(qStartCorrected<qCorrectedMin || qStartCorrected>qCorrectedMax)
        {
            throw std::runtime_error("qStartCorrected is outside [0.5,1.5].");
        }

        const double qStep = timeStepPs/kClockPeriodPs; // step in qT1
        const int nPoints = nIntervals + 1; 
        double qTrueCorrected = qStartCorrected;
        int coarse = 0;

        double firstTimeBasePs=0.0;
        double firstTimeCorrectedPs=0.0;
        double firstQUnwrappedBase=0.0;
        double firstQUnwrappedCorrected=0.0;

        for(int i=0;i<nPoints;++i)
        {
            const double trueDeltaTimePs = static_cast<double>(i)*timeStepPs;

            // One physical event sample:
            // true corrected qT1 -> true raw qT1 -> common t1fine.
            const double qTrueRaw = RemoveLinearCorrection(qTrueCorrected,correction);
            const double t1fineContinuous = T1fineFromQRaw(qTrueRaw,calib);
	    //const double t1fineADC = quantizeT1fine ? static_cast<double>(std::floor(t1fineContinuous)): t1fineContinuous;
            const double t1fineADC = quantizeT1fine ? static_cast<double>(std::lround(t1fineContinuous)): t1fineContinuous;
 
            // Base TDC reconstruction.
            const double qRecoRawBase = QRawFromT1fine(t1fineADC,calib);

            // Corrected reconstruction of the same event.
            const double qRecoCorrected = ApplyLinearCorrection(qRecoRawBase,correction);
            
	    //PUNTO CHIAVE!!!! ATTENZIONE
	    const double qRecoUnwrappedBase = qRecoRawBase-static_cast<double>(coarse);
            const double qRecoUnwrappedCorrected = qRecoCorrected-static_cast<double>(coarse);
            
	    const double timeBasePs = (static_cast<double>(coarse)-qRecoRawBase-calib.t0)*kClockPeriodPs;
            const double timeCorrectedPs = (static_cast<double>(coarse)-qRecoCorrected-calib.t0)*kClockPeriodPs;

            if(i==0)
            {
                firstTimeBasePs = timeBasePs;
                firstTimeCorrectedPs = timeCorrectedPs;
                firstQUnwrappedBase = qRecoUnwrappedBase;
                firstQUnwrappedCorrected = qRecoUnwrappedCorrected;
            }

	    //Differenze temporali tra i tempi rispetto al primo tempo:
            const double recoDeltaTimeBasePs = timeBasePs - firstTimeBasePs;
            const double recoDeltaTimeCorrectedPs = timeCorrectedPs - firstTimeCorrectedPs;

            r.scanIndex.push_back(static_cast<double>(i));
            r.coarse.push_back(static_cast<double>(coarse));
            r.trueDeltaTimePs.push_back(trueDeltaTimePs);

            r.qTrueCorrected.push_back(qTrueCorrected);
            r.qTrueRaw.push_back(qTrueRaw);

            r.t1fineContinuous.push_back(t1fineContinuous);
            r.t1fineADC.push_back(t1fineADC);

            r.qRecoRawBase.push_back(qRecoRawBase);
            r.qRecoCorrected.push_back(qRecoCorrected);

            r.qRecoUnwrappedBase.push_back(qRecoUnwrappedBase);
            r.qRecoUnwrappedCorrected.push_back(qRecoUnwrappedCorrected);

            r.deltaQBase.push_back(qRecoUnwrappedBase-firstQUnwrappedBase);
            r.deltaQCorrected.push_back(qRecoUnwrappedCorrected-firstQUnwrappedCorrected);

            r.recoDeltaTimeBasePs.push_back(recoDeltaTimeBasePs);
            r.recoDeltaTimeCorrectedPs.push_back(recoDeltaTimeCorrectedPs);

            r.timeResidualBasePs.push_back(recoDeltaTimeBasePs-trueDeltaTimePs);
            r.timeResidualCorrectedPs.push_back(recoDeltaTimeCorrectedPs-trueDeltaTimePs);

            // Generate the next physical point, exactly timeStepPs later.
            qTrueCorrected-=qStep; //per andare avanti di 100 ps, devo diminuire il qT1 da sottrarre al Tcoarse

            while(qTrueCorrected<qCorrectedMin)
            {
                qTrueCorrected+=qCorrectedSpan;
                ++coarse;
            }
        }//fine loop for sui punti

        for(std::size_t i=0;i+1<r.scanIndex.size();++i)
        {
            const double stepBase = r.recoDeltaTimeBasePs[i+1] - r.recoDeltaTimeBasePs[i];
            const double stepCorrected = r.recoDeltaTimeCorrectedPs[i+1] - r.recoDeltaTimeCorrectedPs[i];
            const bool isTransition = static_cast<int>(r.coarse[i+1]) != static_cast<int>(r.coarse[i]);

            r.stepIndex.push_back(r.scanIndex[i]);                           // indice dello step
            r.stepTimeBasePs.push_back(stepBase);                            // valori dello stepBase: time[i+1] - time[i]
            r.stepTimeCorrectedPs.push_back(stepCorrected);                  // valori dello stepBaseCorrected: timeCor[i+1] - timeCor[i]
            r.stepResidualBasePs.push_back(stepBase-timeStepPs);             // residui time[i] - 100 ps
            r.stepResidualCorrectedPs.push_back(stepCorrected-timeStepPs);   // residui timeCorr[i] - 100 ps

            if(isTransition)
            {
                r.transitionStepIndex.push_back(r.scanIndex[i]);
                r.transitionStepBasePs.push_back(stepBase);
                r.transitionStepCorrectedPs.push_back(stepCorrected);
            }
            else
            {
                r.nonTransitionStepBasePs.push_back(stepBase);
                r.nonTransitionStepCorrectedPs.push_back(stepCorrected);
            }
        }

        return r;
    }

//------------------------------------------------------------------------------------

    void SaveSingleGraph(const std::string& canvasName,TGraph* graph,const std::string& outputFile,const bool drawLine=true)
    {
        TCanvas* canvas=new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);
        graph->Draw(drawLine ? "APL" : "AP");
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
    }

//------------------------------------------------------------------------------------

    void SaveOverlay(const std::string& canvasName,TGraph* graphBase,TGraph* graphCorrected,const std::string& legendBase,const std::string& legendCorrected,const std::string& outputFile,const double referenceY,const bool drawReferenceLine,TGraph* transitionBase=nullptr,TGraph* transitionCorrected=nullptr)
    {
        TCanvas* canvas = new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);

        graphBase->Draw("APL");
        graphCorrected->Draw("PL SAME");

        if(drawReferenceLine)
        {
            const double xMin = graphBase->GetXaxis()->GetXmin();
            const double xMax = graphBase->GetXaxis()->GetXmax();

            TLine* line = new TLine(xMin,referenceY,xMax,referenceY);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");
        }

        if(transitionBase) transitionBase->Draw("P SAME");

        if(transitionCorrected) transitionCorrected->Draw("P SAME");

        TLegend* legend = new TLegend(0.62,0.73,0.88,0.88);

        legend->SetBorderSize(0);
        legend->SetFillStyle(0);

        legend->AddEntry(graphBase,legendBase.c_str(),"lp");
        legend->AddEntry(graphCorrected,legendCorrected.c_str(),"lp");
        if(transitionBase) legend->AddEntry(transitionBase,"coarse transition","p");

        legend->Draw();
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
    }

//------------------------------------------------------------------------------------


    void MakePlots(const ToyResults& r,const std::string& outputDir,const int barID,const std::string& side,const int tacID,const int threshold,const double timeStepPs)
    {
        const std::string suffix = Form("_bar%02d_%s_TAC%02d_th%02d.pdf",barID,side.c_str(),tacID,threshold);

        TGraph* gCoarse=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.coarse.data());
        gCoarse->SetTitle(";scan index i;T_{coarse}");
        StyleGraph(gCoarse,kBlack,20);
        SaveSingleGraph("cCoarse",gCoarse,outputDir+"/CoarseCounter"+suffix);

        TGraph* gQTrueCorrected = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qTrueCorrected.data());
        gQTrueCorrected->SetTitle(";scan index i;true corrected qT1");
        StyleGraph(gQTrueCorrected,kBlue+1,20);
        SaveSingleGraph("cQTrueCorrected",gQTrueCorrected,outputDir+"/QTrueCorrected"+suffix);

        TGraph* gQTrueRaw=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qTrueRaw.data());
        gQTrueRaw->SetTitle(";scan index i;true raw qT1");
        StyleGraph(gQTrueRaw,kRed+1,20);
        SaveSingleGraph("cQTrueRaw",gQTrueRaw, outputDir+"/QTrueRaw"+suffix);

        TGraph* gT1fineContinuous=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineContinuous.data());
        gT1fineContinuous->SetTitle(";scan index i;t1fine continuous");
        StyleGraph(gT1fineContinuous,kBlue+1,20);
        SaveSingleGraph("cT1fineContinuous",gT1fineContinuous,outputDir+"/T1fineContinuous"+suffix);

        TGraph* gT1fineADC=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineADC.data());
        gT1fineADC->SetTitle(";scan index i;t1fine ADC");
        StyleGraph(gT1fineADC,kBlack,20);
        SaveSingleGraph("cT1fineADC",gT1fineADC,outputDir+"/T1fineADC"+suffix,false);

        TGraph* gDeltaQBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaQBase.data());
        gDeltaQBase->SetTitle(";scan index i;#DeltaqT1 from first point");
        StyleGraph(gDeltaQBase,kRed+1,20);

        TGraph* gDeltaQCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaQCorrected.data());
        gDeltaQCorrected->SetTitle(";scan index i;#DeltaqT1 from first point");
        StyleGraph(gDeltaQCorrected,kBlue+1,24);

        SaveOverlay("cDeltaQOverlay",gDeltaQBase,gDeltaQCorrected,"base calibration","linear-corrected calibration",outputDir+"/DeltaQOverlay"+suffix,0.0,false);

        TGraph* gRecoDeltaTimeBase = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeBasePs.data());
        gRecoDeltaTimeBase->SetTitle(";scan index i;reconstructed #Deltat from first point [ps]");
        StyleGraph(gRecoDeltaTimeBase,kRed+1,20);

        TGraph* gRecoDeltaTimeCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeCorrectedPs.data());
        gRecoDeltaTimeCorrected->SetTitle(";scan index i;reconstructed #Deltat from first point [ps]");
        StyleGraph(gRecoDeltaTimeCorrected,kBlue+1,24);

        SaveOverlay( "cRecoDeltaTimeOverlay",gRecoDeltaTimeBase,gRecoDeltaTimeCorrected,"base calibration","linear-corrected calibration",outputDir+"/RecoDeltaTimeOverlay"+suffix,0.0,false);

        TGraph* gTimeResidualBase = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.timeResidualBasePs.data());
        gTimeResidualBase->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gTimeResidualBase,kRed+1,20);

        TGraph* gTimeResidualCorrected=new TGraph( r.scanIndex.size(),r.scanIndex.data(),r.timeResidualCorrectedPs.data());
        gTimeResidualCorrected->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gTimeResidualCorrected,kBlue+1,24);

        SaveOverlay("cTimeResidualOverlay",gTimeResidualBase, gTimeResidualCorrected,"base calibration", "linear-corrected calibration",outputDir+"/TimeResidualOverlay"+suffix,0.0, true);

        TGraph* gStepBase=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepTimeBasePs.data());
        gStepBase->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepBase,kRed+1,20);

        TGraph* gStepCorrected=new TGraph(r.stepIndex.size(), r.stepIndex.data(), r.stepTimeCorrectedPs.data());
        gStepCorrected->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepCorrected,kBlue+1,24);

        TGraph* gTransitionBase=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepBasePs.data() );
        StyleGraph(gTransitionBase,kBlack,29,1.4);

        TGraph* gTransitionCorrected=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepCorrectedPs.data() );
        StyleGraph(gTransitionCorrected,kBlack,29,1.4);

        SaveOverlay("cConsecutiveStepOverlay",gStepBase,gStepCorrected,"base calibration","linear-corrected calibration",outputDir+"/ConsecutiveTimeStepOverlay"+suffix,timeStepPs, true, gTransitionBase,gTransitionCorrected );

        TGraph* gStepResidualBase=new TGraph( r.stepIndex.size(),r.stepIndex.data(),r.stepResidualBasePs.data());
        gStepResidualBase->SetTitle( Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualBase,kRed+1,20);

        TGraph* gStepResidualCorrected=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepResidualCorrectedPs.data());
        gStepResidualCorrected->SetTitle(Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualCorrected,kBlue+1,24);

        SaveOverlay("cStepResidualOverlay",gStepResidualBase,gStepResidualCorrected,"base calibration","linear-corrected calibration",outputDir+"/ConsecutiveTimeStepResidualOverlay"+suffix,0.0, true);

        TH1D* hStepBaseAll=MakeHistogram("hStepBaseAll",";reconstructed consecutive time step [ps];entries",r.stepTimeBasePs);
        TH1D* hStepCorrectedAll=MakeHistogram("hStepCorrectedAll",";reconstructed consecutive time step [ps];entries",r.stepTimeCorrectedPs);
        if(hStepBaseAll && hStepCorrectedAll)
        {
            hStepBaseAll->SetLineColor(kRed+1);
            hStepBaseAll->SetLineWidth(2);

            hStepCorrectedAll->SetLineColor(kBlue+1);
            hStepCorrectedAll->SetLineWidth(2);

            TCanvas* canvas=new TCanvas("cStepHistogramAll","All consecutive time steps",1000,750);

            const double maximum=std::max(hStepBaseAll->GetMaximum(),hStepCorrectedAll->GetMaximum());
            hStepBaseAll->SetMaximum(1.25*maximum);
            hStepBaseAll->Draw("HIST");
            hStepCorrectedAll->Draw("HIST SAME");

            TLine* line=new TLine(timeStepPs,0.0,timeStepPs,1.25*maximum);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");

            TLegend* legend=new TLegend(0.61,0.74,0.88,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(hStepBaseAll,"base calibration","l");
            legend->AddEntry(hStepCorrectedAll,"linear-corrected calibration","l");
            legend->Draw();

            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/HConsecutiveTimeStepAll"+suffix).c_str());
        }

        TH1D* hTransitionBase=MakeHistogram("hTransitionBase",";time step across coarse transition [ps];entries",r.transitionStepBasePs,80);
        TH1D* hTransitionCorrected=MakeHistogram("hTransitionCorrected",";time step across coarse transition [ps];entries",r.transitionStepCorrectedPs,80);

        if(hTransitionBase && hTransitionCorrected)
        {
            hTransitionBase->SetLineColor(kRed+1);
            hTransitionBase->SetLineWidth(2);

            hTransitionCorrected->SetLineColor(kBlue+1);
            hTransitionCorrected->SetLineWidth(2);

            TCanvas* canvas=new TCanvas("cTransitionHistogram","Coarse-transition time steps",1000,750);
            const double maximum=std::max(hTransitionBase->GetMaximum(),hTransitionCorrected->GetMaximum());

            hTransitionBase->SetMaximum(1.35*maximum);
            hTransitionBase->Draw("HIST");
            hTransitionCorrected->Draw("HIST SAME");

            TLine* line=new TLine(timeStepPs, 0.0,timeStepPs,1.35*maximum);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");

            TLegend* legend=new TLegend(0.58,0.73,0.88,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->AddEntry(hTransitionBase,"base calibration","l");
            legend->AddEntry(hTransitionCorrected,"linear-corrected calibration","l");
            legend->Draw();

            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/HCoarseTransitionTimeStep"+suffix).c_str());
        }
    }
}



//------------------------------------------------------------------------------------
////------------------------------------------------------------------------------------
////------------------------------------------------------------------------------------

void scanTDCPhysicalTimeToy()
{
    using namespace TDCPhysicalTimeToy;

    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);

    // =====================================================================
    // USER PARAMETERS
    // =====================================================================
    const int barID=8;
    const std::string side="L";
    const int tacID=1;
    const int threshold=10;

    const int chipID=7;
    const int branch=1;

    const double timeStepPs=100.0;
    const int nCycles=4;

    // Arbitrary starting phase inside the corrected qT1 interval [0.5,1.5].
    const double qStartCorrected=1.20;

    // true  -> round t1fine to the nearest integer ADC code
    // false -> pure floating-point closure test
    const bool quantizeT1fine = false;

    const std::string calibrationFile="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string linearCorrectionDirectory="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string linearCorrectionFile=Form("%s/DUT_t1fine_linearCorrection_th%02d.txt",linearCorrectionDirectory.c_str(),threshold);
    const std::string outputDir="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/mc_toy/plots_scanTDCPhysicalTimeToy";

    gSystem->mkdir(outputDir.c_str(),true);

    if(timeStepPs<=0.0)
    {
        std::cerr<<"[ERROR] timeStepPs must be positive."<<std::endl;
        return;
    }

    if(nCycles<=0)
    {
        std::cerr<<"[ERROR] nCycles must be positive."<<std::endl;
        return;
    }

    int channelID=-1;
    if(!GetChannelID(barID,side,channelID))
    {
        std::cerr<<"[ERROR] Invalid bar/side combination: "<<barID<<" "<<side<<std::endl;
        return;
    }

    TDCCalib calib;
    if(!LoadTDCCalibration(calibrationFile,chipID,channelID,tacID,branch,calib))
    {
        return;
    }

    LinearCorrection correction;
    if(!LoadLinearCorrection(linearCorrectionFile,barID,side, tacID, correction))
    {
        return;
    }

    const double qRawMin = std::min(correction.xMin,correction.xMax);
    const double qRawMax = std::max(correction.xMin,correction.xMax);
    const double qRawSpan = qRawMax-qRawMin;
    const double predictedBoundaryJumpPs = (1.0-qRawSpan)*kClockPeriodPs;
    const double exactIntervals = static_cast<double>(nCycles)*kClockPeriodPs/timeStepPs;
    const int nIntervals = static_cast<int>(std::lround(exactIntervals));//controllare sta cosa che arrontonda al più vicino e non in difetto.

    if(std::abs(exactIntervals-nIntervals)>1.e-9)
    {
        std::cerr
            <<"[WARNING] The requested time step does not divide "
            <<"the total scan duration exactly.\n"
            <<"Exact number of intervals = "<<exactIntervals<<"\n"
            <<"Rounded number of intervals = "<<nIntervals
            <<std::endl;
    }


    //Applicazione della procedura:
    ToyResults results;

    try
    {
        results=RunToy(calib,correction,qStartCorrected,timeStepPs,nIntervals,quantizeT1fine);
    }
    catch(const std::exception& error)
    {
        std::cerr<<"[ERROR] Toy failed: " <<error.what()<<std::endl;
        return;
    }

    std::cout
        <<"\n=== Physical-time TDC toy ===\n"
        <<"bar / side / TAC          : "
        <<barID<<" / "<<side<<" / "<<tacID<<"\n"
        <<"chip / channel            : "
        <<chipID<<" / "<<channelID<<"\n"
        <<"threshold                 : "
        <<threshold<<"\n"
        <<"time step                 : "
        <<timeStepPs<<" ps\n"
        <<"qT1 step                  : "
        <<timeStepPs/kClockPeriodPs<<"\n"
        <<"number of cycles          : "
        <<nCycles<<"\n"
        <<"number of intervals       : "
        <<nIntervals<<"\n"
        <<"number of generated points: "
        <<nIntervals+1<<"\n"
        <<"quantize t1fine           : "
        <<(quantizeT1fine ? "yes" : "no")<<"\n"
        <<"\n--- Common generated sample ---\n"
        <<"qStart corrected          : "
        <<qStartCorrected<<"\n"
        <<"corrected qT1 interval    : [0.5, 1.5]\n"
        <<"raw qT1 interval          : ["
        <<qRawMin<<", "<<qRawMax<<"]\n"
        <<"raw qT1 span              : "
        <<qRawSpan<<"\n"
        <<"\n--- Expected boundary effect ---\n"
        <<"1 - raw span              : "
        <<1.0-qRawSpan<<"\n"
        <<"predicted coarse-boundary offset: "
        <<predictedBoundaryJumpPs<<" ps\n"
        <<"\n--- Linear correction ---\n"
        <<"scale                     : "
        <<correction.scale<<"\n"
        <<"offset                    : "
        <<correction.offset<<"\n"
        <<"corr(raw min)             : "
        <<ApplyLinearCorrection(qRawMin,correction)<<"\n"
        <<"corr(raw max)             : "
        <<ApplyLinearCorrection(qRawMax,correction)<<"\n"
        <<std::endl;

    MakePlots(results,outputDir,barID,side,tacID,threshold,timeStepPs);

    std::cout<<"[OK] Plots saved in: "<<outputDir<<std::endl;
}
