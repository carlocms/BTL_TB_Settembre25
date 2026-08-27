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
        std::vector<double> Tcoarse;
        std::vector<double> trueDeltaTimePs;

        std::vector<double> qT1TrueCorrected;
        std::vector<double> qT1TrueBase;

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

	std::vector<double> timeBasePs;
	std::vector<double> timeCorrectedPs;

	std::vector<double> deltaConsecutiveBasePs;
	std::vector<double> deltaConsecutiveCorrectedPs;

	std::vector<double> deltaConsecutiveResidualBasePs;
	std::vector<double> deltaConsecutiveResidualCorrectedPs;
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
        latex.DrawLatex(0.25,0.95,"Private work");

        latex.SetTextFont(42);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.61,0.95,"BTL Test Beam");
    }

//----------------------------------------------------------------------------------

    void DrawLatexBarSideTacID(const double xpos, const double ypos, const int barID, const std::string side, const int tacID )
    {
        TLatex latex_1;
        latex_1.SetNDC();
        latex_1.SetTextFont(42);
        latex_1.SetTextSize(0.035);
        latex_1.DrawLatex(xpos,ypos,Form("DUT Bar %02d %s - TAC ID %d",barID,side.c_str(),tacID));
    }	
//----------------------------------------------------------------------------------

    void referenceLine_qT1_range(const double xMax)
    {
	   TLine* line_down = new TLine(0.,0.5,xMax,0.5);
 
	   line_down->SetLineStyle(2);
	   line_down->SetLineWidth(2);
	   line_down->SetLineColor(kGray+2);
	   line_down->Draw("SAME");

           TLine* line_up = new TLine(0.,1.5,xMax,1.5);

           line_up->SetLineStyle(2);
           line_up->SetLineWidth(2);
           line_up->SetLineColor(kGray+2);
           line_up->Draw("SAME");

    }






//------------------------------------------------------------------------------------

    void StyleGraph(TGraph* graph,const int color,const int markerStyle,const double markerSize=0.65, const double TitleOffset =1.)
    {
        
	graph->SetLineColor(color);
        graph->SetMarkerColor(color);
        graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerSize(markerSize);
        graph->SetLineWidth(2);
	graph->GetYaxis()->SetTitleOffset(TitleOffset);
    }

//------------------------------------------------------------------------------------
    
    TH1D* MakeHistogram(const std::string& name,const std::string& title,const std::vector<double>& values,const int nBins=12)
    {
        if(values.empty()) return nullptr;

        const auto minmax = std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first;
        double xMax=*minmax.second;

        double padding=0.10*(xMax-xMin);
        if(padding<=0.0) padding=std::max(1.e-6,0.05*std::abs(xMin));

        //TH1D* h=new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);
        TH1D* h=new TH1D(name.c_str(),title.c_str(),nBins,0.,150.);
        for(const double value: values) h->Fill(value);

        return h;
    }

//------------------------------------------------------------------------------------

    ToyResults RunToy(const TDCCalib& calib,const LinearCorrection& correction,const double qTRawStart, const double qTRawMin, const double qTRawMax, const double qTRaw_span, const double timeStepPs,const int nIntervals,const bool quantizeT1fine)
    {
        ToyResults r;

        //const double qCorrectedMin = 0.5;
        //const double qCorrectedMax = 1.5; 
        //const double qCorrectedSpan = qCorrectedMax - qCorrectedMin;

        if(qTRawStart < qTRawMin || qTRawStart > qTRawMax)
        {
            throw std::runtime_error("qTRawStart is outside the measured range.");
        }

        const double qStep = timeStepPs/kClockPeriodPs; // step in qT1
        const int nPoints = nIntervals + 1; 
        double qTRawTrue = qTRawStart;
        int Tcoarse = 0;

        double firstTimeBasePs=0.0;
        double firstTimeCorrectedPs=0.0;
        double firstqTUnwrappedBase=0.0;
        double firstqTUnwrappedCorrected=0.0;

        for(int i=0;i<nPoints;++i)
        {
            const double trueDeltaTimePs = static_cast<double>(i)*timeStepPs;

            // One physical event sample:
            // true corrected qT1 -> true raw qT1 -> common t1fine.
            const double qTCorrectedTrue = ApplyLinearCorrection(qTRawTrue,correction);
	    const double t1fineContinuous = T1fineFromQRaw(qTRawTrue,calib);
            const double t1fineADC = quantizeT1fine ? static_cast<double>(std::lround(t1fineContinuous)): t1fineContinuous;
 
            // Base TDC reconstruction.
            const double qTRecoRawBase = QRawFromT1fine(t1fineADC,calib);

            // Corrected reconstruction of the same event.
            const double qTRecoCorrected = ApplyLinearCorrection(qTRecoRawBase,correction);
            
	    //Mi serve per ottere il varlore assoluto di qT1 rispetto a quello iniziale di start
	    const double qTRecoUnwrappedBase = qTRecoRawBase - static_cast<double>(Tcoarse);
            const double qTRecoUnwrappedCorrected = qTRecoCorrected-static_cast<double>(Tcoarse);
            
	    const double timeBasePs = (static_cast<double>(Tcoarse)-qTRecoRawBase - calib.t0)*kClockPeriodPs;
            const double timeCorrectedPs = (static_cast<double>(Tcoarse)-qTRecoCorrected - calib.t0)*kClockPeriodPs;

            if(i==0)
            {
                firstTimeBasePs = timeBasePs;
                firstTimeCorrectedPs = timeCorrectedPs;
                firstqTUnwrappedBase = qTRecoUnwrappedBase;
                firstqTUnwrappedCorrected = qTRecoUnwrappedCorrected;
            }

	    //Differenze temporali tra i tempi rispetto al primo tempo:
            const double recoDeltaTimeBasePs = timeBasePs - firstTimeBasePs;
            const double recoDeltaTimeCorrectedPs = timeCorrectedPs - firstTimeCorrectedPs;

            r.scanIndex.push_back(static_cast<double>(i));
            r.Tcoarse.push_back(static_cast<double>(Tcoarse));
            r.trueDeltaTimePs.push_back(trueDeltaTimePs);

            r.qT1TrueCorrected.push_back(qTCorrectedTrue);
            r.qT1TrueBase.push_back(qTRawTrue);

            r.t1fineContinuous.push_back(t1fineContinuous);
            r.t1fineADC.push_back(t1fineADC);

            r.qRecoRawBase.push_back(qTRecoRawBase);
            r.qRecoCorrected.push_back(qTRecoCorrected);

            r.qRecoUnwrappedBase.push_back(qTRecoUnwrappedBase);
            r.qRecoUnwrappedCorrected.push_back(qTRecoUnwrappedCorrected);

            r.deltaQBase.push_back(qTRecoUnwrappedBase-firstqTUnwrappedBase);
            r.deltaQCorrected.push_back(qTRecoUnwrappedCorrected-firstqTUnwrappedCorrected);

            r.recoDeltaTimeBasePs.push_back(recoDeltaTimeBasePs);
            r.recoDeltaTimeCorrectedPs.push_back(recoDeltaTimeCorrectedPs);

            r.timeResidualBasePs.push_back(recoDeltaTimeBasePs-trueDeltaTimePs);
            r.timeResidualCorrectedPs.push_back(recoDeltaTimeCorrectedPs-trueDeltaTimePs);

	    r.timeBasePs.push_back(timeBasePs);
	    r.timeCorrectedPs.push_back(timeCorrectedPs);

            // Generate the next physical point, exactly timeStepPs later.
            qTRawTrue-=qStep; //per andare avanti di 100 ps, devo diminuire il qT1 da sottrarre al Tcoarse

            while(qTRawTrue < qTRawMin)
            {
                qTRawTrue += qTRaw_span;
                ++Tcoarse;
            }
        }//fine loop for sui punti

        for(std::size_t i=0;i+1<r.scanIndex.size();++i)
        {
            const double stepBase = r.recoDeltaTimeBasePs[i+1] - r.recoDeltaTimeBasePs[i];
            const double stepCorrected = r.recoDeltaTimeCorrectedPs[i+1] - r.recoDeltaTimeCorrectedPs[i];
            const bool isTransition = static_cast<int>(r.Tcoarse[i+1]) != static_cast<int>(r.Tcoarse[i]);
            const double deltaConsecutiveBase = r.timeBasePs[i+1] - r.timeBasePs[i];
	    const double deltaConsecutiveCorrected = r.timeCorrectedPs[i+1] - r.timeCorrectedPs[i];

            r.stepIndex.push_back(r.scanIndex[i]);                           // indice dello step
            r.stepTimeBasePs.push_back(stepBase);                            // valori dello stepBase: time[i+1] - time[i]
            r.stepTimeCorrectedPs.push_back(stepCorrected);                  // valori dello stepBaseCorrected: timeCor[i+1] - timeCor[i]
            r.stepResidualBasePs.push_back(stepBase-timeStepPs);             // residui time[i] - 100 ps
            r.stepResidualCorrectedPs.push_back(stepCorrected-timeStepPs);   // residui timeCorr[i] - 100 ps
            r.deltaConsecutiveBasePs.push_back(deltaConsecutiveBase);
	    r.deltaConsecutiveCorrectedPs.push_back(deltaConsecutiveCorrected);
	    r.deltaConsecutiveResidualBasePs.push_back(deltaConsecutiveBase-timeStepPs);
	    r.deltaConsecutiveResidualCorrectedPs.push_back(deltaConsecutiveCorrected-timeStepPs);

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

    void SaveSingleGraph(const std::string& canvasName,TGraph* graph,const std::string& outputFile,const bool drawLine=true, const bool drawRefLine = false,const int barID = -1, const std::string& side = "", const int tacID = -1, const double latexX = 0.75,const double latexY = 0.85)
    {
        TCanvas* canvas=new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);
        graph->Draw(drawLine ? "APL" : "AP");
	if(drawRefLine) {
	double xMax = TMath::MaxElement(graph->GetN(), graph->GetX());
        referenceLine_qT1_range(xMax);
	}

	if(barID >= 0) DrawLatexBarSideTacID(latexX, latexY, barID, side, tacID);
	canvas->SetTickx(1);
        canvas->SetTicky(1);	
	DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
    }

//------------------------------------------------------------------------------------

    void SaveOverlay(const std::string& canvasName,TGraph* graphBase,TGraph* graphCorrected,const std::string& legendBase,const std::string& legendCorrected,const std::string& outputFile,const double referenceY,const bool drawReferenceLine,TGraph* transitionBase=nullptr,TGraph* transitionCorrected=nullptr,const double x1=0.4, const double y1 = 0.65, const double x2=0.6, const double y2=0.85)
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

        TLegend* legend = new TLegend(x1,y1,x2,y2);

        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.035);

        legend->AddEntry(graphBase,legendBase.c_str(),"lp");
        legend->AddEntry(graphCorrected,legendCorrected.c_str(),"lp");
        if(transitionBase) legend->AddEntry(transitionBase,"coarse transition","p");

        legend->Draw();
        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
    }

//------------------------------------------------------------------------------------


    void MakePlots(const ToyResults& r,const std::string& outputDir,const int barID,const std::string& side,const int tacID,const int threshold,const double timeStepPs, const int nIntervals)
    {
        const std::string suffix = Form("_bar%02d_%s_TAC%02d_th%02d.pdf",barID,side.c_str(),tacID,threshold);

	// TGraph dei valori di TCoarse vs index scan
        TGraph* gCoarse=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.Tcoarse.data());
        gCoarse->SetTitle(";scan index i;T_{coarse}");
        StyleGraph(gCoarse,kBlack,20);
	gSystem->mkdir((outputDir + "/gCoarse").c_str(), true);
        SaveSingleGraph("cCoarse",gCoarse,outputDir+"/gCoarse/CoarseCounter"+suffix,true,false,barID,side.c_str(),tacID,0.20,0.85);
        // ------------------------------------------------------------------------------------------------------------

	// TGraph valori di qT1 corretti (con la trasformazione lineare applicata) vs scan index 
        TGraph* gqT1TrueCorrected = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qT1TrueCorrected.data());
        gqT1TrueCorrected->SetTitle(";scan index i;qT1 Corrected");
        DrawLatexBarSideTacID(0.75,0.85,barID,side,tacID);
	StyleGraph(gqT1TrueCorrected,kBlue+1,20);
        gqT1TrueCorrected->GetYaxis()->SetRangeUser(0.4,1.65);
	gSystem->mkdir((outputDir + "/qT1Values_vs_scanIndex").c_str(), true);
        SaveSingleGraph("cqT1TrueCorrected",gqT1TrueCorrected,outputDir+"/qT1Values_vs_scanIndex/qT1TrueCorrected"+suffix, true, true,barID,side.c_str(),tacID,0.20,0.88);

	// -- TGraph valori di qT1 "RAW" (non corretti) vs scan index
        TGraph* gqT1TrueBase = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qT1TrueBase.data());
        gqT1TrueBase->SetTitle(";scan index i;qT1 Base");
	gqT1TrueBase->GetYaxis()->SetRangeUser(0.4,1.65);
        StyleGraph(gqT1TrueBase,kRed+1,20);
        SaveSingleGraph("cqT1TrueBase",gqT1TrueBase, outputDir+"/qT1Values_vs_scanIndex/qT1TrueBase"+suffix, true, true,barID,side.c_str(),tacID,0.20,0.88);

        // ------------------------------------------------------------------------------------------------------------

	// -- TGraph valori di t1fineContinuous vs scan index
        TGraph* gT1fineContinuous=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineContinuous.data());
        gT1fineContinuous->SetTitle(";scan index i;t1fine continuous");
        StyleGraph(gT1fineContinuous,kGreen+2,20);
	gT1fineContinuous->GetYaxis()->SetRangeUser(250,900);
	gSystem->mkdir((outputDir + "/gT1fine").c_str(), true);
        SaveSingleGraph("cT1fineContinuous",gT1fineContinuous,outputDir+"/gT1fine/T1fineContinuous"+suffix, true, false,barID,side.c_str(),tacID,0.20,0.88);

	// -- TGraph valori di t1fineADC vs scan index
        TGraph* gT1fineADC=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineADC.data());
        gT1fineADC->SetTitle(";scan index i;t1fine ADC");
        StyleGraph(gT1fineADC,kGreen+2,20);
        gSystem->mkdir((outputDir + "/gT1fine").c_str(), true);
        SaveSingleGraph("cT1fineADC",gT1fineADC,outputDir+"/gT1fine/T1fineADC"+suffix,false);

        // ------------------------------------------------------------------------------------------------------------

        // -- TGraph valori di qT1 RAW vs t1fineContinuous
        TGraph* gqT1TrueBase_vs_T1fineContinuous = new TGraph(r.scanIndex.size(),r.qT1TrueBase.data(),r.t1fineContinuous.data());
        gqT1TrueBase_vs_T1fineContinuous->SetTitle(";qT1 Base;t1fine continuous");
        StyleGraph(gqT1TrueBase_vs_T1fineContinuous,kBlue+1,20);
	gSystem->mkdir((outputDir + "/qT1_vs_T1fineContinuous").c_str(), true);
        SaveSingleGraph("cqT1TrueBase_vs_T1fineContinuous",gqT1TrueBase_vs_T1fineContinuous,outputDir+"/qT1_vs_T1fineContinuous/qT1TrueBase_vs_T1fineContinuous"+suffix, true, false,barID,side.c_str(),tacID,0.20,0.88);

        // -- TGraph valori di qT1 CORRECTED vs t1fineContinuous
        TGraph* gqT1TrueCorrected_vs_T1fineContinuous=new TGraph(r.scanIndex.size(),r.qT1TrueCorrected.data(),r.t1fineContinuous.data());
        gqT1TrueCorrected_vs_T1fineContinuous->SetTitle(";qT1 Corrected;t1fine continuous");
        StyleGraph(gqT1TrueCorrected_vs_T1fineContinuous,kBlue+1,20);
	gSystem->mkdir((outputDir + "/qT1_vs_T1fineContinuous").c_str(), true);
        SaveSingleGraph("cqT1TrueCorrected_vs_T1fineContinuous",gqT1TrueCorrected_vs_T1fineContinuous,outputDir+"/qT1_vs_T1fineContinuous/qT1TrueCorrected_vs_T1fineContinuous"+suffix,true, false,barID,side.c_str(),tacID,0.20,0.88);



	// ------------------------------------------------------------------------------------------------------------
	// ------------------------------------------------------------------------------------------------------------
	// -- TGraph differenza tra il valore [qTRecoUnwrappedBase-firstqTUnwrappedBase]  vs scan index
        TGraph* gDeltaQBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaQBase.data());
        gDeltaQBase->SetTitle(";scan index i;#DeltaqT1 from first point");
        StyleGraph(gDeltaQBase,kRed+1,20);
	gSystem->mkdir((outputDir + "/gDeltaQBase").c_str(), true);
	SaveSingleGraph("cgDeltaQBase",gDeltaQBase,outputDir+"/gDeltaQBase/deltaQBase_vs_scanIndex"+suffix);

	// -- TGraph differenza tra il valore [qTRecoUnwrappedCorrected - firstqTUnwrappedCorrected]  vs scan index
        TGraph* gDeltaQCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaQCorrected.data());
        gDeltaQCorrected->SetTitle(";scan index i;#DeltaqT1 from first point");
        StyleGraph(gDeltaQCorrected,kBlue+1,20);
        SaveSingleGraph("cgDeltaQCorrected",gDeltaQCorrected,outputDir+"/deltaQCorrected_vs_scanIndex"+suffix);
        //SaveOverlay("cDeltaQOverlay",gDeltaQBase,gDeltaQCorrected,"base calibration","linear-corrected calibration",outputDir+"/gDeltaQBase/DeltaQOverlay"+suffix,0.0,false);
        // ------------------------------------------------------------------------------------------------------------
        // ------------------------------------------------------------------------------------------------------------



       // =====================================
       // --- Plots time i - time first 
       //=====================================

	// -- TGraph [timeBasePs - firstTimeBasePs] vs scan index (using qT1 raw) 
        TGraph* gRecoDeltaTime_First_Base = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeBasePs.data());
        gRecoDeltaTime_First_Base->SetTitle(";scan index i;#Deltat = t_{i} - t_{0} [ps]");
        StyleGraph(gRecoDeltaTime_First_Base,kRed+1,20,0.65,1.2);
	gSystem->mkdir((outputDir + "/Delta_time_ps_from_first").c_str(), true);
	SaveSingleGraph("cgRecoDeltaTime_First_Base",gRecoDeltaTime_First_Base,outputDir+"/Delta_time_ps_from_first/delta_time_from_first_with_RAW_qT1_vs_scanIndex"+suffix,true, false,barID,side.c_str(),tacID,0.20,0.88);

	// -- TGraph [timeCorrectedPs - firstTimeCorrectedPs] vs scan index (using qT1 corrected)
        TGraph* gRecoDeltaTime_First_Corrected = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.recoDeltaTimeCorrectedPs.data());
        gRecoDeltaTime_First_Corrected->SetTitle(";scan index i;#Deltat = t_{i} - t_{0} [ps]");
        StyleGraph(gRecoDeltaTime_First_Corrected,kBlue+1,20,0.65,1.2);
        SaveSingleGraph("cgRecoDeltaTime_First_Corrected",gRecoDeltaTime_First_Corrected,outputDir+"/Delta_time_ps_from_first/delta_time_from_first_with_CORRECTED_qT1_vs_scanIndex"+suffix,true, false,barID,side.c_str(),tacID,0.20,0.88);
	//SaveOverlay( "cRecoDeltaTimeOverlay",gRecoDeltaTimeBase,gRecoDeltaTimeCorrected,"base calibration","linear-corrected calibration",outputDir+"/RecoDeltaTimeOverlay"+suffix,0.0,false);

	// ------------------------------------------------------------------------------------------------------------

	// -- TGraph recoDeltaTimeBasePs-trueDeltaTimePs (differenza tra tempi cumulativi partendo dal primo) vs scan index
        TGraph* gTimeResidual_Cumulative_Base = new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.timeResidualBasePs.data());
        gTimeResidual_Cumulative_Base->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gTimeResidual_Cumulative_Base,kRed+1,20);
	gSystem->mkdir((outputDir + "/Residual_Delta_time_ps_from_first_TrueCumulativeTime").c_str(), true);
        SaveSingleGraph("cgTimeResidual_Cumulative_Base",gTimeResidual_Cumulative_Base,outputDir+"/Residual_Delta_time_ps_from_first_TrueCumulativeTime/gTimeResidual_Cumulative_Base"+suffix,true, false,barID,side.c_str(),tacID,0.45,0.88);

	// -- TGraph recoDeltaTimeBasePs-trueDeltaTimePs (differenza tra tempi cumulativi partendo dal primo) vs scan index
        TGraph* gTimeResidual_Cumulative_Corrected=new TGraph( r.scanIndex.size(),r.scanIndex.data(),r.timeResidualCorrectedPs.data());
        gTimeResidual_Cumulative_Corrected->SetTitle(";scan index i;#Deltat_{reco}-#Deltat_{true} [ps]");
        StyleGraph(gTimeResidual_Cumulative_Corrected,kBlue+1,20);
	SaveSingleGraph("cgTimeResidual_Cumulative_Corrected",gTimeResidual_Cumulative_Corrected,outputDir+"/Residual_Delta_time_ps_from_first_TrueCumulativeTime/gTimeResidual_Cumulative_Corrected"+suffix,true, false,barID,side.c_str(),tacID,0.45,0.88);
        
	SaveOverlay("cTimeResidual_Cumulative_Overlay",gTimeResidual_Cumulative_Base, gTimeResidual_Cumulative_Corrected,"base TDC calibration", "linear-corrected TDC calibration",outputDir+"/Residual_Delta_time_ps_from_first_TrueCumulativeTime/TimeResidual_Cumulative_Overlay"+suffix,0.0, true);

	// ------------------------------------------------------------------------------------------------------------

       // =====================================
       // --- Plots time (i+1) - time (i)
       //=====================================

	// -- TGraph differenza tempi consecutivi (da tempi comulativi)
        TGraph* gStepBase=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepTimeBasePs.data());
        gStepBase->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepBase,kRed+1,20);
	gSystem->mkdir((outputDir + "/Delta_time_ps_Consecutive_from_Cumulative").c_str(), true);
        SaveSingleGraph("cgStepBase",gStepBase,outputDir+"/Delta_time_ps_Consecutive_from_Cumulative/gStepBase"+suffix);

	// -- TGraph differenza tempi consecutivi (da tempi comulativi)
        TGraph* gStepCorrected=new TGraph(r.stepIndex.size(), r.stepIndex.data(), r.stepTimeCorrectedPs.data());
        gStepCorrected->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gStepCorrected,kBlue+1,20);
	SaveSingleGraph("cgStepCorrected",gStepCorrected,outputDir+"/Delta_time_ps_Consecutive_from_Cumulative/gStepCorrected"+suffix);

        SaveOverlay("cTimeResidual_Cumulative_Overlay",gStepBase, gStepCorrected,"base calibration", "linear-corrected calibration",outputDir+"/Delta_time_ps_Consecutive_from_Cumulative/TimeResidual_Cumulative_Overlay"+suffix,0.0, true);	
	// ------------------------------------------------------------------------------------------------------------

        // -- TGraph differenza tempi consecutivi (no cumulatvi ma singoli)
        TGraph* gdeltaConsecutiveBasePs=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.deltaConsecutiveBasePs.data());
        gdeltaConsecutiveBasePs->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gdeltaConsecutiveBasePs,kRed+1,20);
	//gdeltaConsecutiveBasePs->GetYaxis()->SetRangeUser(15.,120);
	gSystem->mkdir((outputDir + "/Delta_time_ps_Consecutive_from_SingoleStep").c_str(), true);
        SaveSingleGraph("cdeltaConsecutiveBasePs",gdeltaConsecutiveBasePs,outputDir+"/Delta_time_ps_Consecutive_from_SingoleStep/gdeltaConsecutiveBasePs"+suffix,true, false,barID,side.c_str(),tacID,0.45,0.88);

        // -- TGraph differenza tempi consecutivi (no cumulatvi ma singoli)
        TGraph* gdeltaConsecutiveCorrectedPs=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.deltaConsecutiveCorrectedPs.data());
        gdeltaConsecutiveCorrectedPs->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
        StyleGraph(gdeltaConsecutiveCorrectedPs,kBlue+1,20);
	//gdeltaConsecutiveCorrectedPs->GetYaxis()->SetRangeUser(90.,120);
        SaveSingleGraph("cdeltaConsecutiveCorrectedPs",gdeltaConsecutiveCorrectedPs,outputDir+"/Delta_time_ps_Consecutive_from_SingoleStep/gdeltaConsecutiveCorrectedPs"+suffix,true, false,barID,side.c_str(),tacID,0.45,0.88);
        

        TCanvas* c_overlay_1 = new TCanvas("c_overlay_1","c_overlay_1",1000,750);
        double xMin_1, yMin_1, xMax_1, yMax_1;
        gdeltaConsecutiveBasePs->ComputeRange(xMin_1, yMin_1, xMax_1, yMax_1);
	
	gdeltaConsecutiveBasePs->Draw("APL");
        gdeltaConsecutiveBasePs->GetYaxis()->SetRangeUser(yMin_1 - 10.,yMax_1 + 20.);
	gdeltaConsecutiveCorrectedPs->Draw("PL SAME");
        double max_plus_line_1 = 0.05*(xMax_1 - xMin_1);
    	TLine* line_1 = new TLine(xMin_1, 100., xMax_1 + max_plus_line_1, 100.);
	line_1->SetLineStyle(2);
	line_1->SetLineWidth(2);
	line_1->SetLineColor(kGray+2);
	line_1->Draw("SAME");

        TLegend* legend_1 = new TLegend(0.38,0.8,0.55,0.90);
        legend_1->SetBorderSize(0);
        legend_1->SetFillStyle(0);
        legend_1->SetTextFont(42);
        legend_1->SetTextSize(0.035);
        legend_1->AddEntry(gdeltaConsecutiveBasePs,"base TDC calibration","lp");
        legend_1->AddEntry(gdeltaConsecutiveCorrectedPs,"linear-corrected TDC calibration","lp");
        legend_1->Draw();
        DrawCMSLabel(); 
        c_overlay_1->SetTickx(1);
        c_overlay_1->SetTicky(1);	
	TString outName_1 =Form("%s/Delta_time_ps_Consecutive_from_SingoleStep/TimeResidual_Cumulative_Overlay%s.pdf",outputDir.c_str(),suffix.c_str());
        c_overlay_1->SaveAs(outName_1);

	 // ------------------------------------------------------------------------------------------------------------


       // =====================================
       // --- Plots TRANSITION
       //=====================================

        TGraph* gTransitionBase=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepBasePs.data() );
        StyleGraph(gTransitionBase,kBlack,29,1.4);

        TGraph* gTransitionCorrected=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionStepCorrectedPs.data() );
        StyleGraph(gTransitionCorrected,kBlack,29,1.4);
        gSystem->mkdir((outputDir + "/gTransition").c_str(), true);
        SaveOverlay("cConsecutiveStepOverlay",gStepBase,gStepCorrected,"base calibration","linear-corrected calibration",outputDir+"/gTransition/ConsecutiveTimeStepOverlay"+suffix,timeStepPs, true, gTransitionBase,gTransitionCorrected );

        // ------------------------------------------------------------------------------------------------------------

       // =============================================================================================
       // --- Plots residual delle differenza temporali tra eventi differenti e il valore atteso 100 ps
       //==============================================================================================

        TGraph* gStepResidualBase=new TGraph( r.stepIndex.size(),r.stepIndex.data(),r.stepResidualBasePs.data());
        gStepResidualBase->SetTitle( Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualBase,kRed+1,20);

        TGraph* gStepResidualCorrected=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.stepResidualCorrectedPs.data());
        gStepResidualCorrected->SetTitle(Form(";scan index i;[t[i+1]-t[i]]-%.0f ps [ps]",timeStepPs));
        StyleGraph(gStepResidualCorrected,kBlue+1,24);
        gSystem->mkdir((outputDir + "/Residual_Delta_time_ps_Consecutive_from_Cumulative").c_str(), true);
        SaveOverlay("cStepResidualOverlay",gStepResidualBase,gStepResidualCorrected,"base calibration","linear-corrected calibration",outputDir+"/Residual_Delta_time_ps_Consecutive_from_Cumulative/Residual_Delta_time_ps_Consecutive_from_Cumulative"+suffix,0.0, true);

        // ------------------------------------------------------------------------------------------------------------

	TGraph* gdeltaConsecutiveResidualBasePs=new TGraph( r.stepIndex.size(),r.stepIndex.data(),r.deltaConsecutiveResidualBasePs.data());
        gdeltaConsecutiveResidualBasePs->SetTitle( Form(";scan index i;(t[i+1] - t[i]) - %.0f ps [ps]",timeStepPs));
        StyleGraph(gdeltaConsecutiveResidualBasePs,kRed+1,20);

	TGraph* gdeltaConsecutiveResidualCorrectedPs=new TGraph( r.stepIndex.size(),r.stepIndex.data(),r.deltaConsecutiveResidualCorrectedPs.data());
        gdeltaConsecutiveResidualCorrectedPs->SetTitle( Form(";scan index i;(t[i+1] - t[i]) - %.0f ps [ps]",timeStepPs));
        StyleGraph(gdeltaConsecutiveResidualCorrectedPs,kBlue+1,24);
        gSystem->mkdir((outputDir + "/Residual_Delta_time_ps_Consecutive_from_SingoleStep").c_str(), true);

        TCanvas* c_overlay_2 = new TCanvas("c_overlay_2","c_overlay_2",1000,750);
        double xMin_2, yMin_2, xMax_2, yMax_2;
        gdeltaConsecutiveResidualBasePs->ComputeRange(xMin_2, yMin_2, xMax_2, yMax_2);

        gdeltaConsecutiveResidualBasePs->Draw("APL");
        gdeltaConsecutiveResidualBasePs->GetYaxis()->SetRangeUser(yMin_2 - 10.,yMax_2 + 20.);
        gdeltaConsecutiveResidualCorrectedPs->Draw("PL SAME");
        double max_plus_line_2 = 0.05*(xMax_2 - xMin_2);
        TLine* line_2 = new TLine(xMin_2, 0., xMax_2 + max_plus_line_2, 0.);
        line_2->SetLineStyle(2);
        line_2->SetLineWidth(2);
        line_2->SetLineColor(kGray+2);
        line_2->Draw("SAME");

        TLegend* legend_2 = new TLegend(0.38,0.8,0.55,0.90);
        legend_2->SetBorderSize(0);
        legend_2->SetFillStyle(0);
        legend_2->SetTextFont(42);
        legend_2->SetTextSize(0.035);
        legend_2->AddEntry(gdeltaConsecutiveResidualBasePs,"base TDC calibration","lp");
        legend_2->AddEntry(gdeltaConsecutiveResidualCorrectedPs,"linear-corrected TDC calibration","lp");
        legend_2->Draw();
        DrawCMSLabel();
        c_overlay_2->SetTickx(1);
        c_overlay_2->SetTicky(1);
        TString outName_2 =Form("%s/Residual_Delta_time_ps_Consecutive_from_SingoleStep/Residual_TimeResidual_Cumulative_Overlay%s.pdf",outputDir.c_str(),suffix.c_str());
        c_overlay_2->SaveAs(outName_2);

        // ------------------------------------------------------------------------------------------------------------




       // ==============================================================================================
       // --- Plots istorgramma de valori dei tempi ricostruiti e dei relativi residui rispetto a 100 ps
       //===============================================================================================

        TH1D* hStepBaseAll = MakeHistogram("hStepBaseAll",";t[i+1] - t[i] [ps];entries",r.deltaConsecutiveBasePs);
        TH1D* hStepCorrectedAll = MakeHistogram("hStepCorrectedAll",";t[i+1] - t[i] [ps];entries",r.deltaConsecutiveCorrectedPs);
        if(hStepBaseAll && hStepCorrectedAll)
        {
            hStepBaseAll->SetLineColor(kRed+1);
            hStepBaseAll->SetLineWidth(2);

            hStepCorrectedAll->SetLineColor(kBlue+1);
            hStepCorrectedAll->SetLineWidth(2);

            TCanvas* canvas=new TCanvas("cStepHistogramAll","All consecutive time steps",1000,750);

	    canvas->SetLogy(1);
            const double maximum=std::max(hStepBaseAll->GetMaximum(),hStepCorrectedAll->GetMaximum());
            hStepBaseAll->SetMaximum(1.25*maximum);
            //hStepBaseAll->SetMinimum(0.);
	    hStepBaseAll->GetXaxis()->SetRangeUser(0.,125.);
	    hStepBaseAll->Draw("HIST");
            //hStepBaseAll->GetYaxis()->SetRangeUser(0.,400.);
	    hStepCorrectedAll->Draw("HIST SAME");

            TLine* line=new TLine(timeStepPs,0.0,timeStepPs,1.25*maximum);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");

            TLegend* legend=new TLegend(0.2,0.7,0.45,0.8);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
            legend->SetTextFont(42);
            legend->SetTextSize(0.025);
            legend->AddEntry(hStepBaseAll,"base TDC calibration","l");
            legend->AddEntry(hStepCorrectedAll,"linear-corrected TDC calibration","l");
            legend->Draw();
            canvas->SetTickx(1);
            canvas->SetTicky(1);	    
            DrawLatexBarSideTacID(0.2, 0.85,barID,side.c_str(),tacID);
		    
	    gSystem->mkdir((outputDir + "/Histo_consecutive_time_difference").c_str(), true);
            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/Histo_consecutive_time_difference/HConsecutiveTimeStepAll"+suffix).c_str());
        }
/*


        TH1D* hTransitionBase=MakeHistogram("hTransitionBase",";time step across coarse transition [ps];entries",r.transitionStepBasePs);
        TH1D* hTransitionCorrected=MakeHistogram("hTransitionCorrected",";time step across coarse transition [ps];entries",r.transitionStepCorrectedPs);

        if(hTransitionBase && hTransitionCorrected)
        {
            hTransitionBase->SetLineColor(kRed+1);
            hTransitionBase->SetLineWidth(2);

            hTransitionCorrected->SetLineColor(kBlue+1);
            hTransitionCorrected->SetLineWidth(2);

            TCanvas* canvas=new TCanvas("cTransitionHistogram","Coarse-transition time steps",1000,750);
            const double maximum=std::max(hTransitionBase->GetMaximum(),hTransitionCorrected->GetMaximum());

	    canvas->SetLogy(1);
            hTransitionBase->SetMaximum(1.35*maximum);
            hTransitionBase->Draw("HIST");
            hTransitionCorrected->Draw("HIST SAME");

            TLine* line=new TLine(timeStepPs, 0.0,timeStepPs,1.35*maximum);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            line->SetLineColor(kGray+2);
            line->Draw("SAME");

            TLegend* legend=new TLegend(0.2,0.72,0.40,0.88);
            legend->SetBorderSize(0);
            legend->SetFillStyle(0);
	    legend->SetTextFont(42);
            legend->SetTextSize(0.025);
            legend->AddEntry(hTransitionBase,"base TDC calibration","l");
            legend->AddEntry(hTransitionCorrected,"linear-corrected TDC calibration","l");
            legend->Draw();
            gSystem->mkdir((outputDir + "/Histo_Residual_consecutive_time_difference").c_str(), true);
            DrawCMSLabel();
            canvas->SaveAs((outputDir+"/Histo_Residual_consecutive_time_difference"+suffix).c_str());
        }
  */
    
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
    const int nCycles=5;

    // Arbitrary starting phase inside the corrected qT1 interval [0.5,1.5].
    const double qTRawStart=1.20;

    // true  -> round t1fine to the nearest integer ADC code
    // false -> pure floating-point closure test
    const bool quantizeT1fine = false;

    const std::string calibrationFile="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
    const std::string linearCorrectionDirectory="/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string linearCorrectionFile=Form("%s/DUT_linearCorrection_th%02d.txt",linearCorrectionDirectory.c_str(),threshold);
    const std::string outputDir="/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/scanTDCPhysicalTimeToy_v2";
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
        results=RunToy(calib,correction,qTRawStart,qRawMin,qRawMax,qRawSpan,timeStepPs,nIntervals,quantizeT1fine);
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
        <<qTRawStart<<"\n"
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

    MakePlots(results,outputDir,barID,side,tacID,threshold,timeStepPs,nIntervals);

    std::cout<<"[OK] Plots saved in: "<<outputDir<<std::endl;
}
