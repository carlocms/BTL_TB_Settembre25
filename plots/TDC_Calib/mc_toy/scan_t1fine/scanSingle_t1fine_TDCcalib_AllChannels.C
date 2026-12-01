#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>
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
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

namespace TDCScanByT1fine
{
    constexpr double kClockPeriodPs = 6250.0;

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

    struct ToyResults
    {
        std::vector<double> scanIndex, cycleIndex, Tcoarse, t1fineADC;
        std::vector<double> qT1Base, qT1Corrected;
        std::vector<double> qT1UnwrappedBase, qT1UnwrappedCorrected;
        std::vector<double> deltaQBaseFromFirst, deltaQCorrectedFromFirst;
        std::vector<double> timeBasePs, timeCorrectedPs;
        std::vector<double> deltaTimeBaseFromFirstPs, deltaTimeCorrectedFromFirstPs;
        std::vector<double> stepIndex;
        std::vector<double> consecutiveTimeBasePs, consecutiveTimeCorrectedPs;
        std::vector<double> consecutiveQBase, consecutiveQCorrected;
        std::vector<double> transitionStepIndex;
        std::vector<double> transitionTimeBasePs, transitionTimeCorrectedPs;
        std::vector<double> nonTransitionTimeBasePs, nonTransitionTimeCorrectedPs;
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


// -------------------------------------------------------------------------------------
//Carica il file csv con i parametri della TDC calibration per ogni canale e riempe la struttura TDCCalib per il canale selezionato in input:


    bool LoadTDCCalibration(const std::string& fileName,const int chipID,const int channelID,const int tacID,const int branch,TDCCalib& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open calibration file: "<<fileName<<std::endl; return false; }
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
        std::cerr<<"[ERROR] Calibration not found for chipID="<<chipID<<", channelID="<<channelID<<", tacID="<<tacID<<", branch="<<branch<<std::endl;
        return false;
    }



// -----------------------------------------------------------------------------------------------
//Carica i paramtri per la correzione lineare del qT1 di movo che diventi voncolato tra 0.5 e 1.5

    bool LoadLinearCorrection(const std::string& fileName,const int requestedBarID,const std::string& requestedSide,const int requestedTacID,LinearCorrection& correction)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open linear-correction file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;
            std::istringstream ss(line);
            LinearCorrection c;
            ss>>c.barID>>c.side>>c.tacID>>c.xMin>>c.xMax>>c.scale>>c.offset;
            if(ss.fail()) continue;
            if(c.barID==requestedBarID && c.side==requestedSide && c.tacID==requestedTacID) { c.valid=true; correction=c; return true; }
        }
        std::cerr<<"[ERROR] No linear correction found for bar="<<requestedBarID<<", side="<<requestedSide<<", TAC="<<requestedTacID<<std::endl;
        return false;
    }


// -------------------------------------------------------------------------------------
//Carica il valore min e max del range t1fine:

    bool LoadT1fineRange(const std::string& fileName,const int requestedBarID,const std::string& requestedSide,const int requestedTacID,T1fineRange& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open t1fine-range file: "<<fileName<<std::endl; return false; }
        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;
            std::istringstream ss(line);
            T1fineRange range;
            ss>>range.barID>>range.side>>range.tacID>>range.t1fineMin>>range.t1fineMax>>range.qT1AtMin>>range.qT1AtMax;
            if(ss.fail()) continue;
            if(range.barID==requestedBarID && range.side==requestedSide && range.tacID==requestedTacID) { range.valid=true; selected=range; return true; }
        }
        std::cerr<<"[ERROR] No t1fine range found for bar="<<requestedBarID<<", side="<<requestedSide<<", TAC="<<requestedTacID<<std::endl;
        return false;
    }


// -------------------------------------------------------------------------------------
//Funzione TDC che da t1fine mi restituisce il qT1 (BASE)

    double QBaseFromT1fine(const double t1fine,const TDCCalib& calibration)
    {
        if(std::abs(calibration.a2)<1.e-14)
        {
            if(std::abs(calibration.a1)<1.e-14) throw std::runtime_error("Invalid TDC calibration: a1 and a2 are both zero.");
            return (t1fine-calibration.a0)/calibration.a1;
        }
        const double discriminant = calibration.a1*calibration.a1-4.0*calibration.a2*(calibration.a0-t1fine);
        if(discriminant<0.0) throw std::runtime_error(Form("Negative discriminant for t1fine=%.0f: %.8g",t1fine,discriminant));
        return (-calibration.a1+std::sqrt(discriminant))/(2.0*calibration.a2);
    }

// -------------------------------------------------------------------------------------
//Trasformazione lineare del qT1 base in qT1 corrected

    double ApplyLinearCorrection(const double qBase,const LinearCorrection& correction)
    {
        return correction.scale*qBase+correction.offset;
    }


// -------------------------------------------------------------------------------------
// Logica dello scan:

    ToyResults RunT1fineScan(const TDCCalib& calibration,const LinearCorrection& correction,const T1fineRange& range,const int t1fineStart,const int nCycles,const int scanDirection)
    {
        if(nCycles<=0) throw std::runtime_error("nCycles must be positive.");
        if(scanDirection!=+1 && scanDirection!=-1) throw std::runtime_error("scanDirection must be either +1 or -1.");
        if(range.t1fineMax<range.t1fineMin) throw std::runtime_error("Invalid t1fine range.");
        if(t1fineStart<range.t1fineMin || t1fineStart>range.t1fineMax)
            throw std::runtime_error(Form("t1fineStart=%d is outside [%d,%d].",t1fineStart,range.t1fineMin,range.t1fineMax));

        ToyResults result;
        const int nCodes = range.t1fineMax - range.t1fineMin + 1; // --> numero dei valori di f1fine
        const int nIntervals = nCycles * nCodes;                  // --> numero totale degli intervalli per tutto lo scan (numero di passi eseguiti)
        const int nPoints = nIntervals + 1;                       // --> numero di punti

        int t1fine = t1fineStart;
        int Tcoarse=0;
        int cycleIndex = 0;
        double firstTimeBasePs = 0.0;
	double firstTimeCorrectedPs=0.0;
        double firstQUnwrappedBase=0.0; 
	double firstQUnwrappedCorrected=0.0;

        for(int i=0;i<nPoints;++i)
        {
            const double qBase = QBaseFromT1fine(static_cast<double>(t1fine),calibration); //qT1 da TDCcalib dando in input il t1fine
            const double qCorrected = ApplyLinearCorrection(qBase,correction);             //qT1 corr tramite la trasfomazione lineare
            
	    const double qUnwrappedBase = qBase - static_cast<double>(Tcoarse);                
            const double qUnwrappedCorrected = qCorrected - static_cast<double>(Tcoarse);
            
	    const double timeBasePs = (static_cast<double>(Tcoarse) - qBase - calibration.t0) * kClockPeriodPs; //time reco da qT1 base
            const double timeCorrectedPs = (static_cast<double>(Tcoarse) - qCorrected - calibration.t0) * kClockPeriodPs; //time reco da qT1 corrected

            if(i==0)
            {
                firstTimeBasePs = timeBasePs;                   // salva il valore del primo tempo (usando qT1base)
                firstTimeCorrectedPs = timeCorrectedPs;         // salca il valore del primo tempo (usando qT1 corrected)
                firstQUnwrappedBase = qUnwrappedBase;
                firstQUnwrappedCorrected = qUnwrappedCorrected;
            }

            result.scanIndex.push_back(static_cast<double>(i));                // salva l'indice dello scan
            result.cycleIndex.push_back(static_cast<double>(cycleIndex));      // salva l'induce del ciclo
	    result.Tcoarse.push_back(static_cast<double>(Tcoarse));            // salca il valore del TCoarse
	    result.t1fineADC.push_back(static_cast<double>(t1fine));           // salva il valore del t1fine ADC
	    result.qT1Base.push_back(qBase);                                   // salva il valore del qT1 base                        
            result.qT1Corrected.push_back(qCorrected);                         // salva il valore del qt1 corrected
	    result.qT1UnwrappedBase.push_back(qUnwrappedBase);
            result.qT1UnwrappedCorrected.push_back(qUnwrappedCorrected);
	    result.deltaQBaseFromFirst.push_back(qUnwrappedBase - firstQUnwrappedBase);
            result.deltaQCorrectedFromFirst.push_back(qUnwrappedCorrected-firstQUnwrappedCorrected);
	    result.timeBasePs.push_back(timeBasePs);                                               // salva il valore del time base
            result.timeCorrectedPs.push_back(timeCorrectedPs);                                     // salva il valore del time corrected
            result.deltaTimeBaseFromFirstPs.push_back(timeBasePs-firstTimeBasePs);    // salva il valore del delta Time base dal primo
            result.deltaTimeCorrectedFromFirstPs.push_back(timeCorrectedPs-firstTimeCorrectedPs); // salva il valore del delta Time corrected dal primo

            t1fine+=scanDirection;
            // caso in cui scanDirection è -1, ovvero lo scan va verso valorei descrescenti di t1fine
	    if(scanDirection<0 && t1fine<range.t1fineMin)
            {
                t1fine = range.t1fineMax;
                ++Tcoarse;
                ++cycleIndex;
            }
	    // caso in cui scanDirection è +1, ovvero lo scan va verso valori crescenti di t1fine
            else if(scanDirection>0 && t1fine>range.t1fineMax)
            {
                t1fine=range.t1fineMin;
                --Tcoarse;
                ++cycleIndex;
            }
        }


	// Fatto lo scan, ora si fa un loop sulle quantità ottenute
        for(std::size_t i=0;i+1<result.scanIndex.size();++i)
        {
            const bool isTransition = static_cast<int>(result.Tcoarse[i+1]) != static_cast<int>(result.Tcoarse[i]); // flag se c'è stato passaggio di Tcoarse 
            const double dtBase = result.timeBasePs[i+1] - result.timeBasePs[i];   // Delta Time Base tra tempi consecutivi
            const double dtCorrected = result.timeCorrectedPs[i+1] - result.timeCorrectedPs[i]; //Delta Time Corr tra tempi consecutivi
	    const double dqBase = result.qT1UnwrappedBase[i+1] - result.qT1UnwrappedBase[i];
            const double dqCorrected=result.qT1UnwrappedCorrected[i+1]-result.qT1UnwrappedCorrected[i];

            result.stepIndex.push_back(result.scanIndex[i]);
            result.consecutiveTimeBasePs.push_back(dtBase);
            result.consecutiveTimeCorrectedPs.push_back(dtCorrected);
            result.consecutiveQBase.push_back(dqBase);
            result.consecutiveQCorrected.push_back(dqCorrected);

            if(isTransition)
            {
                result.transitionStepIndex.push_back(result.scanIndex[i]);   // salva l'idx in cui c'è stato la transizione di TCoarse
                result.transitionTimeBasePs.push_back(dtBase);       // salva delta Time Base a cavallo della transizione
                result.transitionTimeCorrectedPs.push_back(dtCorrected); //salva delta Time Corrected a cavallo della transizione
            }
            else
            {
                result.nonTransitionTimeBasePs.push_back(dtBase);   // idem per i soli casi in cui non è avvenuta la transizione
                result.nonTransitionTimeCorrectedPs.push_back(dtCorrected);
            }

	    if(isTransition)
	    {
                std::cout
                << "Transition:"
                << " t1fine[i]=" << result.t1fineADC[i]
                << " t1fine[i+1]=" << result.t1fineADC[i+1]
                << " coarse[i]=" << result.Tcoarse[i]
                << " coarse[i+1]=" << result.Tcoarse[i+1]
                << " qCorr[i]=" << result.qT1Corrected[i]
                << " qCorr[i+1]=" << result.qT1Corrected[i+1]
                << " dtCorr="
                << result.timeCorrectedPs[i+1]-result.timeCorrectedPs[i]
                << " ps"
                << std::endl;
	    }
        }
        return result;
    }


// -------------------------------------------------------------------------------------


    void DrawCMSLabel()
    {
        TLatex latex; 
	latex.SetNDC();
        latex.SetTextFont(61); 
	latex.SetTextSize(0.05); 
	latex.DrawLatex(0.14,0.91,"CMS");
        
	latex.SetTextFont(52); 
	latex.SetTextSize(0.038); 
	latex.DrawLatex(0.23,0.91,"Private work");
        
	latex.SetTextFont(42); 
	latex.SetTextSize(0.038); 
	latex.DrawLatex(0.75,0.91,"BTL Test Beam");
    }

 
// -------------------------------------------------------------------------------------


    void DrawChannelLabel(const int barID,const std::string& side,const int tacID,const double x=0.20,const double y=0.85)
    {
        TLatex latex; 
	latex.SetNDC(); 
	latex.SetTextFont(42); 
	latex.SetTextSize(0.035);
        latex.DrawLatex(x,y,Form("DUT Bar %02d %s - TAC ID %d",barID,side.c_str(),tacID));
    }


// -------------------------------------------------------------------------------------

    void StyleGraph(TGraph* graph,const int color,const int markerStyle,const double markerSize=0.65,const double yTitleOffset=1.15)
    {
        graph->SetLineColor(color); 
	graph->SetMarkerColor(color); 
	graph->SetMarkerStyle(markerStyle);
        graph->SetMarkerSize(markerSize); 
	graph->SetLineWidth(2); 
	graph->GetYaxis()->SetTitleOffset(yTitleOffset);
    }

// -------------------------------------------------------------------------------------

    void PrepareCanvas(TCanvas* canvas)
    {
        canvas->SetTickx(1);
       	canvas->SetTicky(1);
       	canvas->SetLeftMargin(0.14);
        canvas->SetRightMargin(0.06);
       	canvas->SetBottomMargin(0.13);
       	canvas->SetTopMargin(0.10);
    }

// -----------------------------------------------------------------------------------

    void SaveSingleHistogram(
    const std::string& canvasName,
    TH1D* hist,
    const std::string& outputFile,
    const int barID,
    const std::string& side,
    const int tacID,
    const int lineColor,
    const bool logY = true)
{
    if(!hist) return;
    TCanvas* canvas = new TCanvas(canvasName.c_str(),"",1000,750);
    PrepareCanvas(canvas);
    if(logY) canvas->SetLogy();
    hist->SetLineColor(lineColor);
    hist->SetLineWidth(2);
    if(logY)hist->SetMinimum(0.5);
 
    // Un po' di spazio verticale sopra il massimo.
    hist->SetMaximum(logY? 2.0*hist->GetMaximum(): 1.20*hist->GetMaximum());
    hist->Draw("HIST");
    DrawChannelLabel(barID,side,tacID);
    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str());

    delete canvas;
}


// ------------------------------------------------------------------------------------

void SaveGraphWithMinMaxLines(
    const std::string& canvasName,
    TGraph* graph,
    const std::string& outputFile,
    const int barID,
    const std::string& side,
    const int tacID,
    const std::string& minLabel,
    const std::string& maxLabel,
    const int lineColor = kGray+2,
    const bool drawLine = true,
    const double latexX = 0.20,
    const double latexY = 0.87)
{
    if(!graph || graph->GetN() <= 0)
        return;

    const double xMin = TMath::MinElement(graph->GetN(),graph->GetX());
    const double xMax = TMath::MaxElement(graph->GetN(),graph->GetX());
    const double yMin = TMath::MinElement(graph->GetN(),graph->GetY());
    const double yMax = TMath::MaxElement(graph->GetN(),graph->GetY());
    double ySpan = yMax-yMin;

    if(ySpan <= 0.) ySpan = std::max(1.0,0.1*std::abs(yMin));
 
    TCanvas* canvas = new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);
    PrepareCanvas(canvas);
    graph->Draw(drawLine ? "APL" : "AP");

    // Spazio aggiuntivo sopra per la legenda.
    graph->GetYaxis()->SetRangeUser( yMin-0.08*ySpan,yMax+0.30*ySpan);
    TLine* minLine = new TLine(xMin,yMin,xMax,yMin);
 
    minLine->SetLineStyle(2);
    minLine->SetLineWidth(2);
    minLine->SetLineColor(lineColor);
    minLine->Draw("SAME");

    TLine* maxLine = new TLine(xMin,yMax,xMax,yMax);
    maxLine->SetLineStyle(2);
    maxLine->SetLineWidth(2);
    maxLine->SetLineColor(lineColor);
    maxLine->Draw("SAME");

    TLegend* legend = new TLegend(0.55,0.73,0.88,0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.032);

    legend->AddEntry( minLine,Form("%s = %.6f",minLabel.c_str(),yMin),"l");
    legend->AddEntry(maxLine,Form("%s = %.6f",maxLabel.c_str(),yMax),"l");
    legend->Draw();

    DrawChannelLabel(barID,side,tacID,latexX,latexY);
    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str());
    delete canvas;
}

// -------------------------------------------------------------------------------------

void SaveT1fineGraphWithRange(
    const std::string& canvasName,
    TGraph* graph,
    const std::string& outputFile,
    const int barID,
    const std::string& side,
    const int tacID,
    const int t1fineMin,
    const int t1fineMax)
{
    if(!graph || graph->GetN() <= 0)
        return;

    const double xMin = TMath::MinElement(graph->GetN(),graph->GetX());
    const double xMax = TMath::MaxElement(graph->GetN(),graph->GetX());
    const double ySpan = static_cast<double>(t1fineMax-t1fineMin);
    TCanvas* canvas = new TCanvas(canvasName.c_str(), canvasName.c_str(),1000,750);
    PrepareCanvas(canvas);

    graph->Draw("APL");

    graph->GetYaxis()->SetRangeUser(t1fineMin-0.08*ySpan,t1fineMax+0.30*ySpan);
    TLine* minLine =new TLine(xMin,t1fineMin,xMax,t1fineMin);
    minLine->SetLineStyle(2);
    minLine->SetLineWidth(2);
    minLine->SetLineColor(kGray+2);
    minLine->Draw("SAME");

    TLine* maxLine = new TLine(xMin,t1fineMax,xMax,t1fineMax);
    maxLine->SetLineStyle(2);
    maxLine->SetLineWidth(2);
    maxLine->SetLineColor(kGray+2);
    maxLine->Draw("SAME");

    TLegend* legend =new TLegend(0.55,0.73,0.88,0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.032);

    legend->AddEntry(minLine,Form("t1fine_{min} = %d ADC",t1fineMin),"l");
    legend->AddEntry(maxLine,Form("t1fine_{max} = %d ADC",t1fineMax),"l");
    legend->Draw();

    DrawChannelLabel(barID,side,tacID,0.20,0.87);
    DrawCMSLabel();

    canvas->SaveAs(outputFile.c_str());
    delete canvas;
}


// -------------------------------------------------------------------------------------

void SaveSingleGraph(
		const std::string& canvasName,
		TGraph* graph,
		const std::string& outputFile,
		const int barID,
		const std::string& side,
		const int tacID,
		const bool drawLine=true,
		const bool drawQReferenceLines=false
		)
    
{
        TCanvas* canvas=new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750);
        PrepareCanvas(canvas);
        graph->Draw(drawLine ? "APL" : "AP");
        if(drawQReferenceLines)
        {
            canvas->Update();
            const double xMin=TMath::MinElement(graph->GetN(),graph->GetX());
            const double xMax=TMath::MaxElement(graph->GetN(),graph->GetX());
            TLine* lower=new TLine(xMin,0.5,xMax,0.5);
            TLine* upper=new TLine(xMin,1.5,xMax,1.5);
            for(TLine* line : {lower,upper}) { 
		    line->SetLineStyle(2);
		    line->SetLineWidth(2);
		    line->SetLineColor(kGray+2);
		    line->Draw("SAME");
	    }
        }
        DrawChannelLabel(barID,side,tacID); 
	DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }


// -------------------------------------------------------------------------------------
   
void SaveOverlay(
		const std::string& canvasName,
		TGraph* base,
		TGraph* corrected,
		const std::string& outputFile,
		const int barID,
		const std::string& side,
		const int tacID,
		TGraph* transitionBase=nullptr,
		TGraph* transitionCorrected=nullptr, 
		const double yTopMargin=0.0
		)
    
{
	TCanvas* canvas=new TCanvas(canvasName.c_str(),canvasName.c_str(),1000,750); 
	PrepareCanvas(canvas);
	if(yTopMargin > 0.)
	{ 
            const int n = base->GetN();
            const double* y = base->GetY();
            double yMin = TMath::MinElement(n,y);
            double yMax = TMath::MaxElement(n,y);
            const int nCorr = corrected->GetN();
            const double* yCorr = corrected->GetY();
            yMin = std::min(yMin,TMath::MinElement(nCorr,yCorr));
            yMax = std::max(yMax,TMath::MaxElement(nCorr,yCorr));
            const double delta = yMax - yMin;
            const double bottomMargin = 0.1;   // 5% below
            const double topMargin    = yTopMargin;
            base->GetYaxis()->SetRangeUser(yMin - bottomMargin*delta,yMax + topMargin*delta);
	}

        base->Draw("APL"); 
	corrected->Draw("PL SAME");
        
	if(transitionBase) transitionBase->Draw("P SAME");
        if(transitionCorrected) transitionCorrected->Draw("P SAME");
        
	TLegend* legend=new TLegend(0.52,0.77,0.78,0.88);
        legend->SetBorderSize(0); 
	legend->SetFillStyle(0); 
	legend->SetTextFont(42); 
	legend->SetTextSize(0.035);
        legend->AddEntry(base,"base TDC calibration","lp");
        legend->AddEntry(corrected,"linear-corrected TDC calibration","lp");
	if(transitionBase) legend->AddEntry(transitionBase,"T_{coarse} transition","p");
        legend->Draw();

        DrawChannelLabel(barID,side,tacID);
       	DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }


// -----------------------------------------------------------------------------------------------

TH1D* MakeHistogram(
		    const std::string& name,
		    const std::string& title,
		    const std::vector<double>& values,
		    const int nBins=160
		    )
    
{
             
	if(values.empty()) return nullptr;
        const auto minmax=std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first, xMax=*minmax.second;
        double padding=0.10*(xMax-xMin);
        if(padding<=0.0) padding=std::max(1.e-6,0.05*std::abs(xMin));
        TH1D* histogram=new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);
        histogram->SetDirectory(nullptr);
	for(const double value : values) histogram->Fill(value);
        return histogram;
    }


// -------------------------------------------------------------------------------------

void MakeHistogramPair(
		const std::vector<double>& values1,
		const std::vector<double>& values2,
		const std::string& name1,
		const std::string& name2,
		const std::string& title,
		TH1D*& hist1,
		TH1D*& hist2,
		const int nBins = 160
		)

{
    hist1 = nullptr;
    hist2 = nullptr;
    if(values1.empty() || values2.empty()) return;
    const auto minmax1 =std::minmax_element( values1.begin(),values1.end());
    const auto minmax2 =std::minmax_element(values2.begin(),values2.end());
    const double valueMin =std::min(*minmax1.first,*minmax2.first);
    const double valueMax =std::max(*minmax1.second,*minmax2.second);
    double padding = 0.10*(valueMax-valueMin);

    if(padding <= 0.0) padding = std::max(1.e-6,0.05*std::abs(valueMin));

    const double xMin = valueMin-padding;
    const double xMax = valueMax+padding;

    hist1 = new TH1D(name1.c_str(),title.c_str(),nBins,xMin,xMax);
    hist2 = new TH1D(name2.c_str(),title.c_str(),nBins,xMin,xMax);
    hist1->SetDirectory(nullptr);
    hist2->SetDirectory(nullptr);

    for(const double value : values1)
        hist1->Fill(value);

    for(const double value : values2)
        hist2->Fill(value);
}

//------------------------------------------------------------------------------------------------------
    
void MakePlots(
		const ToyResults& r,
		const std::string& outputDir,
		const int barID,
		const std::string& side,
		const int tacID,
		const int threshold,
		const int t1fineStart,
		const int nCycles, 
		const int t1fineMin,
		const int t1fineMax
		)
   
{

	const std::string suffix=Form("_bar%02d_%s_TAC%02d_th%02d_t1start%d_nCycles%d.pdf",barID,side.c_str(),tacID,threshold,t1fineStart,nCycles);
        const std::string dirScan=outputDir+"/scan_variables";
        const std::string dirQ=outputDir+"/qT1";
        const std::string dirTime=outputDir+"/time";
        const std::string dirStep=outputDir+"/consecutive_steps";
        const std::string dirHist=outputDir+"/histograms";
        gSystem->mkdir(dirScan.c_str(),true); 
	gSystem->mkdir(dirQ.c_str(),true); 
	gSystem->mkdir(dirTime.c_str(),true);
        gSystem->mkdir(dirStep.c_str(),true); 
	gSystem->mkdir(dirHist.c_str(),true);

	// --- TCoarse
        TGraph* gTcoarse=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.Tcoarse.data());
        gTcoarse->SetTitle(";scan index i;TCoarse"); 
	StyleGraph(gTcoarse,kBlack,20);
        SaveSingleGraph("cTcoarse",gTcoarse,dirScan+"/Tcoarse"+suffix,barID,side,tacID);

        TGraph* gTcoarseVsT1fine = new TGraph( r.t1fineADC.size(),r.t1fineADC.data(), r.Tcoarse.data());
        gTcoarseVsT1fine->SetTitle(";t1fine [ADC];T_{coarse}");
        StyleGraph(gTcoarseVsT1fine,kBlack,20);
        SaveSingleGraph("cTcoarseVsT1fine",gTcoarseVsT1fine,dirScan+"/Tcoarse_vs_t1fine"+suffix,barID,side,tacID,false);
  

        // --- t1fine
        TGraph* gT1fine=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.t1fineADC.data());
        gT1fine->SetTitle(";scan index i;t1fine [ADC]"); StyleGraph(gT1fine,kGreen+2,20);
        //SaveSingleGraph("cT1fine",gT1fine,dirScan+"/t1fine"+suffix,barID,side,tacID);
        SaveT1fineGraphWithRange("cT1fine",gT1fine,dirScan+"/t1fine_vs_scanIndex"+suffix,barID,side,tacID,t1fineMin,t1fineMax);
   
        
	// --- qT1 Base
        TGraph* gQBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qT1Base.data());
        gQBase->SetTitle(";scan index i;qT1 base"); 
	StyleGraph(gQBase,kRed+1,20);
        //SaveSingleGraph("cQBase",gQBase,dirQ+"/qT1_base"+suffix,barID,side,tacID,true,true);
        SaveGraphWithMinMaxLines("cQBase",gQBase,dirQ+"/qT1_base_vs_scanIndex"+suffix,barID,side,tacID,"qT1_{min}^{base}","qT1_{max}^{base}");
 
        TGraph* gQBaseVsT1fine = new TGraph(r.t1fineADC.size(),r.t1fineADC.data(),r.qT1Base.data());
        gQBaseVsT1fine->SetTitle(";t1fine [ADC];qT1 base");
        StyleGraph(gQBaseVsT1fine,kRed+1,20);
        SaveGraphWithMinMaxLines("cQBaseVsT1fine",gQBaseVsT1fine,dirQ+"/qT1_base_vs_t1fine"+suffix,barID,side,tacID,"qT1_{min}^{base}","qT1_{max}^{base}",kGray+2,false);	


	// --- qT1 Corrected
        TGraph* gQCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.qT1Corrected.data());
        gQCorrected->SetTitle(";scan index i;qT1 corrected"); 
	StyleGraph(gQCorrected,kBlue+1,20);
        //SaveSingleGraph("cQCorrected",gQCorrected,dirQ+"/qT1_corrected"+suffix,barID,side,tacID,true,true);
        SaveGraphWithMinMaxLines("cQCorrected",gQCorrected,dirQ+"/qT1_corrected_vs_scanIndex"+suffix,barID,side,tacID,"qT1_{min}^{corr}","qT1_{max}^{corr}");
 
        TGraph* gQCorrectedVsT1fine = new TGraph(r.t1fineADC.size(),r.t1fineADC.data(),r.qT1Corrected.data());
        gQCorrectedVsT1fine->SetTitle(";t1fine [ADC];qT1 corrected");
        StyleGraph(gQCorrectedVsT1fine,kBlue+1,20);
        SaveGraphWithMinMaxLines("cQCorrectedVsT1fine",gQCorrectedVsT1fine,dirQ+"/qT1_corrected_vs_t1fine"+suffix, barID,side,tacID,"qT1_{min}^{corr}","qT1_{max}^{corr}",kGray+2,false);

        // --- Delta Time from the First
        TGraph* gDeltaTimeBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTimeBaseFromFirstPs.data());
        gDeltaTimeBase->SetTitle(";scan index i;t_{i}-t_{0} [ps]"); 
	StyleGraph(gDeltaTimeBase,kRed+1,20,0.5);
        TGraph* gDeltaTimeCorrected=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTimeCorrectedFromFirstPs.data());
        gDeltaTimeCorrected->SetTitle(";scan index i;t_{i}-t_{0} [ps]"); 
	StyleGraph(gDeltaTimeCorrected,kBlue+1,24,0.5);
        SaveSingleGraph("cDeltaTimeBase",gDeltaTimeBase,dirTime+"/deltaTime_base_from_first_vs_scanIndex"+suffix,barID,side,tacID);
        SaveSingleGraph("cDeltaTimeCorrected",gDeltaTimeCorrected,dirTime+"/deltaTime_corrected_from_first_vs_scanIndex"+suffix,barID,side, tacID);
	SaveOverlay("cDeltaTimeFromFirst",gDeltaTimeBase,gDeltaTimeCorrected,dirTime+"/deltaTime_from_first_overlay"+suffix,barID,side,tacID);



        TGraph* gDeltaTimeBaseVsT1fine =new TGraph(r.t1fineADC.size(),r.t1fineADC.data(),r.deltaTimeBaseFromFirstPs.data());
        gDeltaTimeBaseVsT1fine->SetTitle(";t1fine [ADC];t_{i}-t_{0} base [ps]");
        StyleGraph(gDeltaTimeBaseVsT1fine,kRed+1,20);
        SaveSingleGraph("cDeltaTimeBaseVsT1fine",gDeltaTimeBaseVsT1fine,dirTime+"/deltaTime_base_from_first_vs_t1fine"+suffix,barID,side,tacID,false);

	TGraph* gDeltaTimeCorrectedVsT1fine =new TGraph(r.t1fineADC.size(),r.t1fineADC.data(),r.deltaTimeCorrectedFromFirstPs.data());
        gDeltaTimeCorrectedVsT1fine->SetTitle(";t1fine [ADC];t_{i}-t_{0} corrected [ps]");
        StyleGraph(gDeltaTimeCorrectedVsT1fine,kBlue+1,20);
        SaveSingleGraph("cDeltaTimeCorrectedVsT1fine",gDeltaTimeCorrectedVsT1fine,dirTime+"/deltaTime_corrected_from_first_vs_t1fine"+suffix,barID,side,tacID,false);   
   
	SaveOverlay("cDeltaTimeVsT1fine",gDeltaTimeBaseVsT1fine,gDeltaTimeCorrectedVsT1fine,dirTime+"/deltaTime_from_first_vs_t1fine_overlay"+suffix,barID,side,tacID);	
    
   
   
        // --- Delta Time Base Consecutive
	TGraph* gStepBase=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.consecutiveTimeBasePs.data());
        gStepBase->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
	StyleGraph(gStepBase,kRed+1,20);
        
	TGraph* gStepCorrected=new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.consecutiveTimeCorrectedPs.data());
        gStepCorrected->SetTitle(";scan index i;t[i+1]-t[i] [ps]");
       	StyleGraph(gStepCorrected,kBlue+1,24);
        
	TGraph* gTransitionBase=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionTimeBasePs.data());
        StyleGraph(gTransitionBase,kBlack,29,1.5);
        
	TGraph* gTransitionCorrected=new TGraph(r.transitionStepIndex.size(),r.transitionStepIndex.data(),r.transitionTimeCorrectedPs.data());
        StyleGraph(gTransitionCorrected,kBlack,29,1.5);
        SaveOverlay("cConsecutiveTime",gStepBase,gStepCorrected,dirStep+"/consecutive_time_overlay"+suffix,barID,side,tacID,gTransitionBase,gTransitionCorrected, 0.3);



	// --- Delta qT1 vs scan index
	TGraph* gConsecutiveQBase =new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.consecutiveQBase.data());
        gConsecutiveQBase->SetTitle(";scan index i;#Delta(qT1-T_{coarse})");
        StyleGraph(gConsecutiveQBase,kRed+1,20);
	SaveSingleGraph("cConsecutiveQBase",gConsecutiveQBase,dirTime+"/Delta_qT1Base_vs_scanIndex"+suffix,barID,side,tacID,false);

        
        TGraph* gConsecutiveQCorrected =new TGraph(r.stepIndex.size(),r.stepIndex.data(),r.consecutiveQCorrected.data());
        gConsecutiveQCorrected->SetTitle(";scan index i;#Delta(qT1-T_{coarse})");
        StyleGraph(gConsecutiveQCorrected,kBlue+1,20);
        SaveSingleGraph("cConsecutiveQCorrected",gConsecutiveQCorrected,dirTime+"/Delta_qT1Corrected_vs_scanIndex"+suffix,barID,side,tacID,false);	



	// --- Histograms  delta T cosecutive 

	TH1D* hStepBase = nullptr;
        TH1D* hStepCorrected = nullptr;
        MakeHistogramPair(r.consecutiveTimeBasePs,r.consecutiveTimeCorrectedPs,Form("hConsecutiveTimeBase_bar%02d_%s_TAC%02d",barID,side.c_str(),tacID),Form("hConsecutiveTimeCorrected_bar%02d_%s_TAC%02d", barID,side.c_str(),tacID),";t[i+1]-t[i] [ps];entries",hStepBase,hStepCorrected,160);
   

	if(hStepBase && hStepCorrected)
        {
        SaveSingleHistogram(Form("cHConsecutiveTimeBase_bar%02d_%s_TAC%02d", barID,side.c_str(),tacID),hStepBase,dirHist + "/consecutive_time_base"+ suffix,barID,side,tacID,kRed+1,true);

        SaveSingleHistogram(Form("cHConsecutiveTimeCorrected_bar%02d_%s_TAC%02d",barID,side.c_str(),tacID ),hStepCorrected,dirHist + "/consecutive_time_corrected"+ suffix,barID,side,tacID,kBlue+1,true);

        hStepBase->SetLineColor(kRed+1);
        hStepBase->SetLineWidth(2);
        hStepCorrected->SetLineColor(kBlue+1);
        hStepCorrected->SetLineWidth(2);
        TCanvas* canvas = new TCanvas( Form("cHConsecutiveTimeOverlay_bar%02d_%s_TAC%02d",barID,side.c_str(),tacID),"",1000,750);
        PrepareCanvas(canvas);
        canvas->SetLogy();
        const double maximum =std::max(hStepBase->GetMaximum(),hStepCorrected->GetMaximum());
        hStepBase->SetMaximum(2.0*maximum);
        hStepBase->SetMinimum(0.5);
        hStepBase->Draw("HIST");
        hStepCorrected->Draw("HIST SAME");

        TLegend* legend =  new TLegend(0.20,0.65,0.52,0.80);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.035);
        legend->AddEntry(hStepBase,"base TDC calibration","l");
        legend->AddEntry(hStepCorrected,"linear-corrected TDC calibration","l");
        legend->Draw();

        DrawChannelLabel(barID,side,tacID);
        DrawCMSLabel();
        canvas->SaveAs((dirHist + "/consecutive_time_overlay" + suffix).c_str());
 
        delete canvas;
        delete hStepBase;
        delete hStepCorrected;
	}

    }



// -------------------------------------------------------------------------------------
// Summary point for the correlation between the measured qT1-range defect and
// the reconstructed time step at the Tcoarse transition.
struct ChannelTransitionSummary
{
    int barID=-1;
    std::string side;
    int tacID=-1;

    // Base qT1 range
    double qRangeBase=0.0;
    double qRangeDefect=0.0;   // 1 - (qT1_max^base - qT1_min^base)

    // Corrected qT1 range
    double qRangeCorrected=0.0;
    double qRangeDefectCorrected=0.0;

    // TCoarse-transition time step: BASE
    double transitionMeanBasePs=0.0;
    double transitionRmsBasePs=0.0;
    double transitionMeanErrorBasePs=0.0;

    // TCoarse-transition time step: CORRECTED
    double transitionMeanCorrectedPs=0.0;
    double transitionRmsCorrectedPs=0.0;
    double transitionMeanErrorCorrectedPs=0.0;

    int nTransitions=0;
};

// -------------------------------------------------------------------------------------
ChannelTransitionSummary BuildTransitionSummary(
    const int barID,
    const std::string& side,
    const int tacID,
    const TDCCalib& calibration,
    const LinearCorrection& correction,
    const T1fineRange& range,
    const ToyResults& results)
{
    ChannelTransitionSummary summary;

    summary.barID = barID;
    summary.side  = side;
    summary.tacID = tacID;

    const double qBaseAtMin = QBaseFromT1fine(static_cast<double>(range.t1fineMin),calibration);
    const double qBaseAtMax = QBaseFromT1fine(static_cast<double>(range.t1fineMax),calibration);
    summary.qRangeBase = qBaseAtMax - qBaseAtMin;
    summary.qRangeDefect = 1.0 - summary.qRangeBase;

    const double qCorrectedAtMin = ApplyLinearCorrection(qBaseAtMin,correction);
    const double qCorrectedAtMax = ApplyLinearCorrection(qBaseAtMax,correction);
    summary.qRangeCorrected = qCorrectedAtMax - qCorrectedAtMin;
    summary.qRangeDefectCorrected = 1.0 - summary.qRangeCorrected;



    summary.nTransitions = static_cast<int>(results.transitionTimeBasePs.size());
    if(summary.nTransitions <= 0) return summary;

    // =====================================================================
    // BASE transition statistics
    // =====================================================================

    double sumBase  = 0.0;
    double sum2Base = 0.0;

    for(const double value :
        results.transitionTimeBasePs)
    {
        sumBase  += value;
        sum2Base += value*value;
    }

    summary.transitionMeanBasePs = sumBase / static_cast<double>(summary.nTransitions);
    const double varianceBase = std::max(0.0, sum2Base / static_cast<double>(summary.nTransitions) - summary.transitionMeanBasePs * summary.transitionMeanBasePs);
    summary.transitionRmsBasePs = std::sqrt(varianceBase);
    summary.transitionMeanErrorBasePs = summary.transitionRmsBasePs / std::sqrt(static_cast<double>(summary.nTransitions));


    // =====================================================================
    // CORRECTED transition statistics
    // =====================================================================

    double sumCorrected  = 0.0;
    double sum2Corrected = 0.0;

    for(const double value : results.transitionTimeCorrectedPs)
    {
        sumCorrected  += value;
        sum2Corrected += value*value;
    }

    summary.transitionMeanCorrectedPs = sumCorrected /static_cast<double>(summary.nTransitions);
    const double varianceCorrected = std::max(0.0, sum2Corrected / static_cast<double>(summary.nTransitions)- summary.transitionMeanCorrectedPs * summary.transitionMeanCorrectedPs);
    summary.transitionRmsCorrectedPs = std::sqrt(varianceCorrected);
    summary.transitionMeanErrorCorrectedPs = summary.transitionRmsCorrectedPs / std::sqrt(static_cast<double>(summary.nTransitions));
    return summary;
}


// -------------------------------------------------------------------------------------
 
void SaveTransitionCorrelationGraph(
        const std::vector<ChannelTransitionSummary>& summaries,
        const std::string& side,
        const int tacID,
        const int threshold,
        const std::string& outputFile)
    {
        std::vector<double> x;
        std::vector<double> y;
        std::vector<double> ex;
        std::vector<double> ey;
        std::vector<int> bars;

        for(const auto& point : summaries)
        {
            if(point.side!=side || point.nTransitions<=0) continue;
            x.push_back(point.qRangeDefect);
            y.push_back(point.transitionMeanBasePs);
            ex.push_back(0.0);
            ey.push_back(point.transitionMeanErrorBasePs);
            bars.push_back(point.barID);
        }

        if(x.empty())
        {
            std::cerr <<"[WARNING] No summary points for side " <<side<<std::endl;
            return;
        }

        TGraphErrors* graph=new TGraphErrors(static_cast<int>(x.size()),x.data(),y.data(),ex.data(),ey.data());
        graph->SetName(Form("gTransitionTime_vs_qRangeDefect_%s_TAC%02d_th%02d",side.c_str(),tacID,threshold));
        graph->SetTitle(";1-(qT1_{max}^{base}-qT1_{min}^{base});#LTt[i+1]-t[i]#GT_{TCoarse transition} [ps]");
	StyleGraph(graph,kBlack,20,1.15,1.35);
        graph->GetXaxis()->SetTitleOffset(1.1);
        graph->GetYaxis()->SetTitleOffset(1.1);
	//graph->GetXaxis()->SetTitleSize(1.1);

        TCanvas* canvas=new TCanvas(Form("cTransitionCorrelation_%s",side.c_str()),"",1000,750);
        PrepareCanvas(canvas);
        graph->Draw("AP");
        canvas->Update();

        const double xMinData=*std::min_element(x.begin(),x.end());
        const double xMaxData=*std::max_element(x.begin(),x.end());
        const double yMinData=*std::min_element(y.begin(),y.end());
        const double yMaxData=*std::max_element(y.begin(),y.end());

        double xSpan=xMaxData-xMinData;
        double ySpan=yMaxData-yMinData;

        if(xSpan<=0.0) xSpan=std::max(1.e-4,0.1*std::abs(xMinData));
        if(ySpan<=0.0) ySpan=std::max(1.0,0.1*std::abs(yMinData));
 
        const double xPlotMin=xMinData-0.15*xSpan;
        const double xPlotMax=xMaxData+0.20*xSpan;

        graph->GetXaxis()->SetLimits(xPlotMin,xPlotMax);
        graph->GetYaxis()->SetRangeUser(yMinData-0.20*ySpan,yMaxData+0.30*ySpan);
 
        // Expected relation from the time definition:
        // Delta t_transition = [1-(qmax-qmin)]*6250 ps.
        TF1* expected=new TF1(Form("fExpectedTransition_%s",side.c_str()),Form("%.15g*x",kClockPeriodPs),xPlotMin,xPlotMax);
        expected->SetLineColor(kRed+1);
        expected->SetLineStyle(2);
        expected->SetLineWidth(2);
        expected->Draw("SAME");

        for(std::size_t i=0;i<x.size();++i)
        {
            TLatex* label=new TLatex(x[i],y[i]+0.025*ySpan,Form("%d",bars[i]));
            label->SetTextAlign(21);
            label->SetTextFont(42);
            label->SetTextSize(0.026);
            label->Draw("SAME");
        }

        TLegend* legend=new TLegend(0.18,0.72,0.54,0.87);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextFont(42);
        legend->SetTextSize(0.033);
        legend->AddEntry(graph,"DUT channels","pe");
        legend->AddEntry(expected,"y = 6250 x","l");
        legend->Draw();

        TLatex info;
        info.SetNDC();
        info.SetTextFont(42);
        info.SetTextSize(0.035);
        info.DrawLatex(0.65,0.84,Form("Side %s - TAC ID %d",side.c_str(),tacID));

        DrawCMSLabel();
        canvas->SaveAs(outputFile.c_str());
        delete canvas;
    }


// -------------------------------------------------------------------------------------

void SaveTransitionCorrelationBaseCorrected(
    const std::vector<ChannelTransitionSummary>& summaries,
    const std::string& side,
    const int tacID,
    const int threshold,
    const std::string& outputFile)
{
    std::vector<double> x;
    std::vector<double> yBase;
    std::vector<double> yCorrected;
    std::vector<double> ex;
    std::vector<double> eyBase;
    std::vector<double> eyCorrected;
    std::vector<int> bars;

    for(const auto& point : summaries)
    {
        if(point.side != side || point.nTransitions <= 0) continue;

        // Use the defect of the BASE calibration as x variable.
        x.push_back(point.qRangeDefect);
        yBase.push_back(point.transitionMeanBasePs);
        yCorrected.push_back(point.transitionMeanCorrectedPs);
 
        ex.push_back(0.0);
        eyBase.push_back(point.transitionMeanErrorBasePs);
        eyCorrected.push_back(point.transitionMeanErrorCorrectedPs);
        bars.push_back(point.barID);
    }


    if(x.empty()) return;

    TGraphErrors*gBase = new TGraphErrors(static_cast<int>(x.size()),x.data(),yBase.data(),ex.data(),eyBase.data());
    TGraphErrors* gCorrected = new TGraphErrors(static_cast<int>(x.size()),x.data(),yCorrected.data(),ex.data(), eyCorrected.data());

    gBase->SetTitle(";1-(qT1_{max}^{base}-qT1_{min}^{base});""#LTt[i+1]-t[i]#GT_{TCoarse transition} [ps]");
    StyleGraph(gBase,kRed+1,20,1.1,1.25);
    StyleGraph(gCorrected,kBlue+1,24,1.1,1.25);

    const double xMinData = *std::min_element(x.begin(),x.end());
    const double xMaxData = *std::max_element(x.begin(),x.end());
    double yMinData = std::min(*std::min_element(yBase.begin(),yBase.end()),*std::min_element(yCorrected.begin(),yCorrected.end()));
    double yMaxData = std::max(*std::max_element(yBase.begin(),yBase.end()),*std::max_element(yCorrected.begin(),yCorrected.end()));
    double xSpan = xMaxData-xMinData;
    double ySpan = yMaxData-yMinData;
 
    if(xSpan <= 0.) xSpan = 1.e-3;
    if(ySpan <= 0.) ySpan = 1.0;
 
    const double xPlotMin = xMinData - 0.15*xSpan;
    const double xPlotMax = xMaxData + 0.20*xSpan;
 
    // ------------------------------------------------------------
    // Canvas
    // ------------------------------------------------------------

    TCanvas* canvas = new TCanvas(Form("cTransitionBaseCorrected_%s",side.c_str()),"",1000,750);
    PrepareCanvas(canvas);
    gBase->Draw("AP");
    gBase->GetXaxis()->SetLimits(xPlotMin,xPlotMax);
    gBase->GetYaxis()->SetRangeUser(yMinData - 0.20*ySpan,yMaxData + 0.35*ySpan);
    gCorrected->Draw("P SAME");

    // ------------------------------------------------------------
    // Expected BASE relation
    // ------------------------------------------------------------

    TF1* expectedBase = new TF1(Form("fExpectedTransitionBase_%s",side.c_str()),Form("%.15g*x",kClockPeriodPs),xPlotMin,xPlotMax);
    expectedBase->SetLineColor(kRed+1);
    expectedBase->SetLineStyle(2);
    expectedBase->SetLineWidth(2);
    expectedBase->Draw("SAME");
    
    TLine* zeroLine = new TLine(xPlotMin,0.0,xPlotMax,0.0);
    zeroLine->SetLineColor(kBlue+1);
    zeroLine->SetLineStyle(2);
    zeroLine->SetLineWidth(2);
    zeroLine->Draw("SAME");

    TLegend* legend = new TLegend(0.18,0.68,0.52,0.87);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.032);

    legend->AddEntry(gBase,"base TDC calibration","pe");
    legend->AddEntry(gCorrected,"linear-corrected TDC calibration","pe");
    legend->AddEntry(expectedBase,"base expectation: y = 6250 x","l");
    legend->AddEntry(zeroLine,"corrected expectation: y = 0","l");
    legend->Draw();

    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.035);
    info.DrawLatex(0.67,0.84,Form("Side %s - TAC ID %d",side.c_str(),tacID));

    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str());
 
    delete canvas;
    delete gBase;
    delete gCorrected;
    delete expectedBase;
    delete zeroLine;
}

// -------------------------------------------------------------------------------------
void SaveTransitionVsBarID(
    const std::vector<ChannelTransitionSummary>& summaries,
    const std::string& side,
    const int tacID,
    const int threshold,
    const std::string& outputFile)
{
    std::vector<double> barID;
    std::vector<double> yBase;
    std::vector<double> yCorrected;

    std::vector<double> ex;
    std::vector<double> eyBase;
    std::vector<double> eyCorrected;


    for(const auto& point : summaries)
    {
        if(point.side != side || point.nTransitions <= 0)
            continue;

        barID.push_back(static_cast<double>(point.barID));
        yBase.push_back(point.transitionMeanBasePs);
        yCorrected.push_back(point.transitionMeanCorrectedPs);
        ex.push_back(0.0);
        eyBase.push_back(point.transitionMeanErrorBasePs);
        eyCorrected.push_back(point.transitionMeanErrorCorrectedPs);
    }


    if(barID.empty())
        return;

    TGraphErrors* gBase = new TGraphErrors(static_cast<int>(barID.size()),barID.data(),yBase.data(),ex.data(),eyBase.data());
    TGraphErrors* gCorrected = new TGraphErrors(static_cast<int>(barID.size()),barID.data(),yCorrected.data(),ex.data(),eyCorrected.data());

    gBase->SetTitle( ";DUT bar ID;""#LTt[i+1]-t[i]#GT_{TCoarse transition} [ps]");
    StyleGraph(gBase,kRed+1,20,1.1,1.20);
    StyleGraph(gCorrected,kBlue+1,24,1.1,1.20);

    double yMin = std::min(*std::min_element( yBase.begin(),yBase.end()), *std::min_element(yCorrected.begin(),yCorrected.end()));
    double yMax = std::max(*std::max_element(yBase.begin(),yBase.end()),*std::max_element(yCorrected.begin(),yCorrected.end()));
    double ySpan = yMax-yMin;
    if(ySpan <= 0.) ySpan = 1.0;

    TCanvas* canvas = new TCanvas(Form("cTransitionVsBar_%s",side.c_str()),"",1000,750);
    PrepareCanvas(canvas);
    gBase->Draw("APL");
    gBase->GetXaxis()->SetLimits(-0.5,15.5);
    gBase->GetYaxis()->SetRangeUser(yMin - 0.20*ySpan,yMax + 0.35*ySpan);
    gCorrected->Draw("PL SAME");

    // Zero reference
    TLine* zeroLine = new TLine(-0.5,0.0,15.5,0.0);
    zeroLine->SetLineColor(kGray+2);
    zeroLine->SetLineStyle(2);
    zeroLine->SetLineWidth(2);
    zeroLine->Draw("SAME");

    TLegend* legend = new TLegend(0.20,0.70,0.54,0.87);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.033);

    legend->AddEntry(gBase,"base TDC calibration","pe");
    legend->AddEntry(gCorrected,"linear-corrected TDC calibration","pe");
    legend->Draw();


    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.035);
    info.DrawLatex(0.67,0.84, Form("Side %s - TAC ID %d",side.c_str(),tacID));
    DrawCMSLabel();
   
    canvas->SaveAs(outputFile.c_str());
  
    delete canvas;
    delete gBase;
    delete gCorrected;
    delete zeroLine;
}

}

// -------------------------------------------------------------------------------------








// -------------------------------------------------------------------------------------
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

    // A channel-dependent midpoint is used as starting t1fine value. This
    // guarantees that the starting value lies inside every measured range.
    const bool useRangeMidpointAsStart=true;
    const int commonT1fineStart=700;

    // Produce the complete set of per-channel plots from the single-channel
    // macro. Set false when only the two summary TGraphErrors are needed.
    const bool makePerChannelPlots=true;

    const std::string calibrationFile =
	    "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
  
    const std::string linearCorrectionFile = 
	    Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);
  
    const std::string t1fineRangeFile =
	    Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",threshold);
    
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
                MakePlots(results,thisChannelDir,barID,side,tacID,threshold,t1fineStart,nCycles,range.t1fineMin,range.t1fineMax);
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
