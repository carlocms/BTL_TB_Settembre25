#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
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
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

namespace TDCLRScan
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

    struct T1fineRange
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        int t1fineMin=0; 
	int t1fineMax=0;
        double qT1AtMin=0.0;
       	double qT1AtMax=0.0;
        bool valid=false;
    };

    struct LRResults
    {
        std::vector<double> scanIndex;
        std::vector<double> t1fineL, t1fineR;
        std::vector<double> coarseL, coarseR, deltaCoarse;
        std::vector<double> qBaseL, qBaseR, qCorrL, qCorrR;
        std::vector<double> timeBaseL, timeBaseR, timeCorrL, timeCorrR;
        std::vector<double> deltaTLRBase, deltaTLRCorr;

        std::vector<double> scanSameCoarse;
        std::vector<double> deltaTLRBaseSameCoarse, deltaTLRCorrSameCoarse;
        std::vector<double> scanDifferentCoarse;
        std::vector<double> deltaTLRBaseDifferentCoarse, deltaTLRCorrDifferentCoarse;

        std::vector<double> t1fineL_diff, t1fineR_diff;
        std::vector<double> deltaTLRBase_diff, deltaTLRCorr_diff;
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


// ----------------------------------------------------------------------------------------------------------------------------------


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
            if(c.chipID==chipID && c.channelID==channelID && c.tacID==tacID && c.branch==branch)
            {
                selected=c;
                return true;
            }
        }

        std::cerr<<"[ERROR] Missing TDC calibration: chip="<<chipID<<" channel="<<channelID<<" TAC="<<tacID<<" branch="<<branch<<std::endl;
        return false;
    }


// --------------------------------------------------------------------------------------------    

    bool LoadLinearCorrection(const std::string& fileName,const int barID,const std::string& side,const int tacID,LinearCorrection& selected)
    {
        std::ifstream input(fileName);
        if(!input.is_open()) { std::cerr<<"[ERROR] Cannot open linear correction file: "<<fileName<<std::endl; return false; }

        std::string line;
        while(std::getline(input,line))
        {
            const std::size_t first=line.find_first_not_of(" \t");
            if(first==std::string::npos || line[first]=='#') continue;

            std::stringstream ss(line);
            LinearCorrection c;
            ss>>c.barID>>c.side>>c.tacID>>c.xMin>>c.xMax>>c.scale>>c.offset;
            if(ss.fail()) continue;

            if(c.barID==barID && c.side==side && c.tacID==tacID)
            {
                c.valid=true;
                selected=c;
                return true;
            }
        }

        std::cerr<<"[ERROR] Missing linear correction: bar="<<barID<<" side="<<side<<" TAC="<<tacID<<std::endl;
        return false;
    }


// --------------------------------------------------------------------------------------------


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

            if(r.barID==barID && r.side==side && r.tacID==tacID)
            {
                r.valid=true;
                selected=r;
                return true;
            }
        }

        std::cerr<<"[ERROR] Missing t1fine range: bar="<<barID<<" side="<<side<<" TAC="<<tacID<<std::endl;
        return false;
    }


// --------------------------------------------------------------------------------------------


    double QBaseFromT1fine(const double t1fine,const TDCCalib& c)
    {
        if(std::abs(c.a2)<1.e-14)
        {
            if(std::abs(c.a1)<1.e-14) throw std::runtime_error("Invalid TDC calibration: a1 and a2 are zero.");
            return (t1fine-c.a0)/c.a1;
        }

        const double discr=c.a1*c.a1-4.0*c.a2*(c.a0-t1fine);
        if(discr<0.0) throw std::runtime_error(Form("Negative discriminant for t1fine=%.3f",t1fine));
        return (-c.a1+std::sqrt(discr))/(2.0*c.a2);
    }

// --------------------------------------------------------------------------------------------

    double ApplyLinearCorrection(const double qBase,const LinearCorrection& c)
    {
        return c.scale*qBase+c.offset;
    }
// --------------------------------------------------------------------------------------------


    int MidPoint(const T1fineRange& r)
    {
        return static_cast<int>(std::lround(0.5*(r.t1fineMin+r.t1fineMax)));
    }

// --------------------------------------------------------------------------------------------

    int ShiftedStart(const T1fineRange& r,const double shiftFraction)
    {
        const double middle=0.5*(r.t1fineMin+r.t1fineMax);
        const double width=static_cast<double>(r.t1fineMax-r.t1fineMin);
        int value=static_cast<int>(std::lround(middle+shiftFraction*width));
        value=std::max(r.t1fineMin,std::min(r.t1fineMax,value));
        return value;
    }

// --------------------------------------------------------------------------------------------

    void AdvanceChannel(int& t1fine,int& coarse,const T1fineRange& range,const int scanDirection)
    {
        t1fine+=scanDirection;

        if(scanDirection<0 && t1fine<range.t1fineMin)
        {
            t1fine=range.t1fineMax -1;
            ++coarse;
        }
        else if(scanDirection>0 && t1fine>range.t1fineMax)
        {
            t1fine=range.t1fineMin +1;
            --coarse;
        }
    }


// --------------------------------------------------------------------------------------------

    LRResults RunLRScan(const TDCCalib& calibL,const TDCCalib& calibR,
                        const LinearCorrection& corrL,const LinearCorrection& corrR,
                        const T1fineRange& rangeL,const T1fineRange& rangeR,
                        const int t1fineStartL,const int t1fineStartR,
                        const int nCycles,const int scanDirection)
    {
        if(nCycles<=0) throw std::runtime_error("nCycles must be positive.");
        if(scanDirection!=+1 && scanDirection!=-1) throw std::runtime_error("scanDirection must be +1 or -1.");

        const int nCodesL = rangeL.t1fineMax - rangeL.t1fineMin; //--> complete number of point in a clock cycle in t1fine (considering the first and the last one)
        const int nIntervals = nCycles * nCodesL;                    //--> non sono completamente d'accordo con la logica usata qua
        const int nPoints = nIntervals + 1;                          //--> idem 

        int t1fineL = t1fineStartL;  //--> valore t1fine iniziale side L 
        int t1fineR = t1fineStartR;  //--> valore t1fine iniziale side R (same DUT bar)
        int coarseL = 0;             //--> initial value of the TCoarse side L
        int coarseR = 0;             //--> initial value of the TCoarse side R (both starting from 0)

        LRResults out;

        for(int i=0;i<nPoints;++i)
        {
            const double qBaseL=QBaseFromT1fine(t1fineL,calibL);
            const double qBaseR=QBaseFromT1fine(t1fineR,calibR);
            const double qCorrL=ApplyLinearCorrection(qBaseL,corrL);
            const double qCorrR=ApplyLinearCorrection(qBaseR,corrR);

            const double timeBaseL=(static_cast<double>(coarseL)-qBaseL-calibL.t0)*kClockPeriodPs;
            const double timeBaseR=(static_cast<double>(coarseR)-qBaseR-calibR.t0)*kClockPeriodPs;
            const double timeCorrL=(static_cast<double>(coarseL)-qCorrL-calibL.t0)*kClockPeriodPs;
            const double timeCorrR=(static_cast<double>(coarseR)-qCorrR-calibR.t0)*kClockPeriodPs;

            const double deltaBase=timeBaseL-timeBaseR;
            const double deltaCorr=timeCorrL-timeCorrR;
            const int dCoarse=coarseL-coarseR;
            const bool sameCoarse=(dCoarse==0);

            out.scanIndex.push_back(i);
            out.t1fineL.push_back(t1fineL);
            out.t1fineR.push_back(t1fineR);
            out.coarseL.push_back(coarseL);
            out.coarseR.push_back(coarseR);
            out.deltaCoarse.push_back(dCoarse);
            out.qBaseL.push_back(qBaseL);
            out.qBaseR.push_back(qBaseR);
            out.qCorrL.push_back(qCorrL);
            out.qCorrR.push_back(qCorrR);
            out.timeBaseL.push_back(timeBaseL);
            out.timeBaseR.push_back(timeBaseR);
            out.timeCorrL.push_back(timeCorrL);
            out.timeCorrR.push_back(timeCorrR);
            out.deltaTLRBase.push_back(deltaBase);
            out.deltaTLRCorr.push_back(deltaCorr);

            if(sameCoarse)
            {
                out.scanSameCoarse.push_back(i);
                out.deltaTLRBaseSameCoarse.push_back(deltaBase);
                out.deltaTLRCorrSameCoarse.push_back(deltaCorr);
            }
            else
            {
                out.scanDifferentCoarse.push_back(i);
                out.deltaTLRBaseDifferentCoarse.push_back(deltaBase);
                out.deltaTLRCorrDifferentCoarse.push_back(deltaCorr);
                out.t1fineL_diff.push_back(t1fineL);
                out.t1fineR_diff.push_back(t1fineR);
                out.deltaTLRBase_diff.push_back(deltaBase);
                out.deltaTLRCorr_diff.push_back(deltaCorr);
            }

            AdvanceChannel(t1fineL,coarseL,rangeL,scanDirection);
            AdvanceChannel(t1fineR,coarseR,rangeR,scanDirection);
        }

        return out;
    }

// --------------------------------------------------------------------------------------------

    void DrawCMSLabel()
    {
        TLatex latex; latex.SetNDC();
        latex.SetTextFont(61); latex.SetTextSize(0.05); latex.DrawLatex(0.14,0.91,"CMS");
        latex.SetTextFont(52); latex.SetTextSize(0.038); latex.DrawLatex(0.23,0.91,"Private work");
        latex.SetTextFont(42); latex.SetTextSize(0.038); latex.DrawLatex(0.75,0.91,"BTL Test Beam");
    }


// --------------------------------------------------------------------------------------------    

    void DrawBarLabel(const int barID,const int tacIDL,const int tacIDR,const double shiftFraction,const double x=0.18,const double y=0.85)
    {
        TLatex latex; 
	latex.SetNDC(); 
	latex.SetTextFont(42); 
	latex.SetTextSize(0.032);
        latex.DrawLatex(x,y,Form("DUT Bar %02d, TAC L/R = %d/%d, R shift = %.1f%% range",barID,tacIDL,tacIDR,100.0*shiftFraction));
    }

// --------------------------------------------------------------------------------------------

    void PrepareCanvas(TCanvas* canvas)
    {
        canvas->SetTickx(1); 
	canvas->SetTicky(1);
        canvas->SetLeftMargin(0.14); 
	canvas->SetRightMargin(0.07);
        canvas->SetBottomMargin(0.13); 
	canvas->SetTopMargin(0.10);
    }

// --------------------------------------------------------------------------------------------

    void StyleGraph(TGraph* graph,const int color,const int markerStyle,const double markerSize=0.65)
    {
        graph->SetLineColor(color); 
	graph->SetMarkerColor(color);
        graph->SetMarkerStyle(markerStyle); 
	graph->SetMarkerSize(markerSize);
        graph->SetLineWidth(2); 
	graph->GetYaxis()->SetTitleOffset(1.2);
    }


// --------------------------------------------------------------------------------------------

    void SaveDeltaTLRVsT1fineGraph(
    const std::vector<double>& t1fine,
    const std::vector<double>& deltaT,
    const std::vector<double>& t1fineDifferentCoarse,
    const std::vector<double>& deltaTDifferentCoarse,
    const std::string& xTitle,
    const std::string& outputFile,
    const std::string& canvasName,
    const int barID,
    const int tacIDL,
    const int tacIDR,
    const double shiftFraction,
    const int color)
{
    if(t1fine.empty() || deltaT.empty())
        return;

    TCanvas* canvas =new TCanvas(canvasName.c_str(),"",1000,750);

    PrepareCanvas(canvas);

    // ------------------------------------------------------------
    // All scan points
    // ------------------------------------------------------------

    TGraph* graph = new TGraph(t1fine.size(),t1fine.data(),deltaT.data());
    graph->SetTitle(Form(";%s;t_{L}-t_{R} [ps]",xTitle.c_str() ));
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(0.65);
    graph->SetMarkerColor(color);

    // IMPORTANT:
    // use only markers, do NOT connect the points.
    graph->Draw("AP");
    graph->GetYaxis()->SetTitleOffset(1.2);

    // ------------------------------------------------------------
    // Highlight events with Tcoarse,L != Tcoarse,R
    // ------------------------------------------------------------

    TGraph* graphDifferentCoarse = nullptr;

    if(!t1fineDifferentCoarse.empty())
    {
        graphDifferentCoarse = new TGraph(t1fineDifferentCoarse.size(),t1fineDifferentCoarse.data(),deltaTDifferentCoarse.data());
        graphDifferentCoarse->SetMarkerStyle(29);
        graphDifferentCoarse->SetMarkerSize(1.4);
        graphDifferentCoarse->SetMarkerColor(kBlack);
        graphDifferentCoarse->Draw("P SAME");
    }

    // ------------------------------------------------------------
    // Legend
    // ------------------------------------------------------------

    TLegend* legend = new TLegend(0.53,0.72,0.88,0.87);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.032);
    legend->AddEntry(graph,"all scan points","p");

    if(graphDifferentCoarse)
    { 
        legend->AddEntry(graphDifferentCoarse,"T_{coarse,L} #neq T_{coarse,R}","p");
    } 

    legend->Draw();
    DrawBarLabel( barID,tacIDL,tacIDR, shiftFraction);
    DrawCMSLabel();
    canvas->SaveAs(outputFile.c_str() );
 
    delete canvas;
    delete graph;

    if(graphDifferentCoarse)
        delete graphDifferentCoarse;
}

// --------------------------------------------------------------------------------------------


    TH1D* MakeHistogram(const std::string& name,const std::string& title,const std::vector<double>& values,const int nBins=160)
    {
        if(values.empty()) return nullptr;
        const auto minmax=std::minmax_element(values.begin(),values.end());
        double xMin=*minmax.first, xMax=*minmax.second;
        double padding=0.10*(xMax-xMin);
        if(padding<=0.0) padding=std::max(1.0,0.05*std::abs(xMin));
        TH1D* h=new TH1D(name.c_str(),title.c_str(),nBins,xMin-padding,xMax+padding);
        h->SetDirectory(nullptr);
        for(const double v: values) h->Fill(v);
        return h;
    }

// --------------------------------------------------------------------------------------------

    void SaveDeltaTGraph(const LRResults& r,const std::string& outFile,const int barID,const int tacIDL,const int tacIDR,const double shiftFraction)
    {
        TCanvas* c=new TCanvas(Form("cDeltaTLR_bar%02d",barID),"",1000,750);
        PrepareCanvas(c);

        TGraph* gBase=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTLRBase.data());
        TGraph* gCorr=new TGraph(r.scanIndex.size(),r.scanIndex.data(),r.deltaTLRCorr.data());
        gBase->SetTitle(";scan index i;t_{L}-t_{R} [ps]");
        StyleGraph(gBase,kRed+1,20,0.55); 
	StyleGraph(gCorr,kBlue+1,24,0.55);

        gBase->Draw("APL");
        gCorr->Draw("PL SAME");

        TGraph* gDiffBase=new TGraph(r.scanDifferentCoarse.size(),r.scanDifferentCoarse.data(),r.deltaTLRBaseDifferentCoarse.data());
        TGraph* gDiffCorr=new TGraph(r.scanDifferentCoarse.size(),r.scanDifferentCoarse.data(),r.deltaTLRCorrDifferentCoarse.data());
        StyleGraph(gDiffBase,kBlack,29,1.25); StyleGraph(gDiffCorr,kBlack,29,1.25);
        gDiffBase->Draw("P SAME"); 
	gDiffCorr->Draw("P SAME");

        TLegend* leg=new TLegend(0.52,0.70,0.88,0.87);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.032);
        leg->AddEntry(gBase,"base TDC calibration","lp");
        leg->AddEntry(gCorr,"linear-corrected TDC calibration","lp");
        leg->AddEntry(gDiffBase,"T_{coarse,L} #neq T_{coarse,R}","p");
        leg->Draw();

        DrawBarLabel(barID,tacIDL,tacIDR,shiftFraction);
        DrawCMSLabel();
        c->SaveAs(outFile.c_str());

        delete c; delete gBase; delete gCorr; delete gDiffBase; delete gDiffCorr;
    }


// --------------------------------------------------------------------------------------------

    void SaveDeltaTHistograms(const LRResults& r,const std::string& outDir,const std::string& suffix,const int barID,const int tacIDL,const int tacIDR,const double shiftFraction)
    {
        TH1D* hBase=MakeHistogram(Form("hDeltaTLRBase_bar%02d",barID),";t_{L}-t_{R} [ps];entries",r.deltaTLRBase);
        TH1D* hCorr=MakeHistogram(Form("hDeltaTLRCorr_bar%02d",barID),";t_{L}-t_{R} [ps];entries",r.deltaTLRCorr);
        if(!hBase || !hCorr) return;

        hBase->SetLineColor(kRed+1); 
	hBase->SetLineWidth(2);
        hCorr->SetLineColor(kBlue+1); 
	hCorr->SetLineWidth(2);

        TCanvas* cBase=new TCanvas(Form("cHBase_bar%02d",barID),"",1000,750);
        PrepareCanvas(cBase); 
	hBase->Draw("HIST");
        DrawBarLabel(barID,tacIDL,tacIDR,shiftFraction); 
	DrawCMSLabel();
        cBase->SaveAs((outDir+"/deltaTLR_base"+suffix).c_str()); 
	delete cBase;

        TCanvas* cCorr=new TCanvas(Form("cHCorr_bar%02d",barID),"",1000,750);
        PrepareCanvas(cCorr); 
	hCorr->Draw("HIST");
        DrawBarLabel(barID,tacIDL,tacIDR,shiftFraction); 
	DrawCMSLabel();
        cCorr->SaveAs((outDir+"/deltaTLR_corrected"+suffix).c_str()); 
	delete cCorr;

        delete hBase; delete hCorr;
    }

// --------------------------------------------------------------------------------------------


    void SaveScatterProfile(const std::vector<double>& x,const std::vector<double>& y,
                            const std::vector<double>& xDiff,const std::vector<double>& yDiff,
                            const std::string& xTitle,const std::string& yTitle,
                            const std::string& outFile,const std::string& objectTag,
                            const int barID,const int tacIDL,const int tacIDR,
                            const double shiftFraction,const int nBinsX=60)
    {
        if(x.empty() || y.empty()) return;

        const auto xMM=std::minmax_element(x.begin(),x.end());
        const auto yMM=std::minmax_element(y.begin(),y.end());
        double xMin=*xMM.first, xMax=*xMM.second;
        double yMin=*yMM.first, yMax=*yMM.second;
        if(xMax<=xMin) { xMin-=0.5; xMax+=0.5; }
        if(yMax<=yMin) { yMin-=1.0; yMax+=1.0; }
        const double yPad=0.08*(yMax-yMin);

        TH2D* h2=new TH2D(("h2_"+objectTag).c_str(),Form(";%s;%s",xTitle.c_str(),yTitle.c_str()),nBinsX,xMin-0.5,xMax+0.5,180,yMin-yPad,yMax+yPad);
        h2->SetDirectory(nullptr);

        TProfile* prof=new TProfile(("p1_"+objectTag).c_str(),Form(";%s;%s",xTitle.c_str(),yTitle.c_str()),nBinsX,xMin-0.5,xMax+0.5);
        prof->SetDirectory(nullptr);

        for(std::size_t i=0;i<x.size();++i) { h2->Fill(x[i],y[i]); prof->Fill(x[i],y[i]); }

        TCanvas* c=new TCanvas(("c_"+objectTag).c_str(),"",1000,750);
        PrepareCanvas(c); 
	c->SetRightMargin(0.14);
        h2->Draw("COLZ");

        prof->SetLineColor(kBlack); 
	prof->SetMarkerColor(kBlack);
        prof->SetMarkerStyle(20); 
	prof->SetMarkerSize(0.7); 
	prof->SetLineWidth(2);
        prof->Draw("P SAME");

        TGraph* gDiff=nullptr;
        if(!xDiff.empty() && xDiff.size()==yDiff.size())
        {
            gDiff=new TGraph(xDiff.size(),xDiff.data(),yDiff.data());
            StyleGraph(gDiff,kMagenta+2,29,1.15);
            gDiff->Draw("P SAME");
        }

        TLegend* leg=new TLegend(0.52,0.73,0.84,0.87);
        leg->SetBorderSize(0); 
	leg->SetFillStyle(0); 
	leg->SetTextFont(42); 
	leg->SetTextSize(0.032);
        leg->AddEntry(prof,"TProfile","lp");
        if(gDiff) leg->AddEntry(gDiff,"T_{coarse,L} #neq T_{coarse,R}","p");
        leg->Draw();

        DrawBarLabel(barID,tacIDL,tacIDR,shiftFraction,0.17,0.85);
        DrawCMSLabel();
        c->SaveAs(outFile.c_str());

        delete c; delete h2; delete prof; if(gDiff) delete gDiff;
    }


// --------------------------------------------------------------------------------------------



    void MakePlots(const LRResults& r,const std::string& outputDir,const int barID,
                   const int tacIDL,const int tacIDR,const int threshold,
                   const int t1fineStartL,const int t1fineStartR,
                   const double shiftFraction,const int nCycles)
    {
        const std::string suffix=Form("_bar%02d_TAC_L%02d_TAC_R%02d_th%02d_t1L%d_t1R%d_shift%+.0fpc_nCycles%d.pdf",
                                      barID,tacIDL,tacIDR,threshold,t1fineStartL,t1fineStartR,100.0*shiftFraction,nCycles);

        const std::string dirGraph=outputDir+"/deltaTLR_vs_scan";
        const std::string dirHist=outputDir+"/histograms";
        const std::string dirScatter=outputDir+"/deltaTLR_vs_t1fine";
        gSystem->mkdir(dirGraph.c_str(),true);
        gSystem->mkdir(dirHist.c_str(),true);
        gSystem->mkdir(dirScatter.c_str(),true);

        SaveDeltaTGraph(r,dirGraph+"/deltaTLR_base_corrected_overlay"+suffix,barID,tacIDL,tacIDR,shiftFraction);
        SaveDeltaTHistograms(r,dirHist,suffix,barID,tacIDL,tacIDR,shiftFraction);

        SaveScatterProfile(r.t1fineL,r.deltaTLRBase,r.t1fineL_diff,r.deltaTLRBase_diff,
                           "t1fine_{L} [ADC]","t_{L}-t_{R} [ps]",
                           dirScatter+"/deltaTLR_base_vs_t1fineL"+suffix,
                           Form("base_vs_t1fineL_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction);

        SaveScatterProfile(r.t1fineL,r.deltaTLRCorr,r.t1fineL_diff,r.deltaTLRCorr_diff,
                           "t1fine_{L} [ADC]","t_{L}-t_{R} [ps]",
                           dirScatter+"/deltaTLR_corrected_vs_t1fineL"+suffix,
                           Form("corr_vs_t1fineL_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction);

        SaveScatterProfile(r.t1fineR,r.deltaTLRBase,r.t1fineR_diff,r.deltaTLRBase_diff,
                           "t1fine_{R} [ADC]","t_{L}-t_{R} [ps]",
                           dirScatter+"/deltaTLR_base_vs_t1fineR"+suffix,
                           Form("base_vs_t1fineR_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction);

        SaveScatterProfile(r.t1fineR,r.deltaTLRCorr,r.t1fineR_diff,r.deltaTLRCorr_diff,
                           "t1fine_{R} [ADC]","t_{L}-t_{R} [ps]",
                           dirScatter+"/deltaTLR_corrected_vs_t1fineR"+suffix,
                           Form("corr_vs_t1fineR_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction);
 

// ------------------------------------------------------------------------------------------------------------------------------------

 

	SaveDeltaTLRVsT1fineGraph( r.t1fineL,r.deltaTLRBase,r.t1fineL_diff, r.deltaTLRBase_diff, "t1fine_{L} [ADC]", dirScatter + "/deltaTLR_base_vs_t1fineL"+ suffix,Form("cDeltaTLRBaseVsT1fineL_bar%02d",barID),barID,tacIDL,tacIDR, shiftFraction,kRed+1);
 

	SaveDeltaTLRVsT1fineGraph(r.t1fineL,r.deltaTLRCorr,r.t1fineL_diff,r.deltaTLRCorr_diff,"t1fine_{L} [ADC]",dirScatter+ "/deltaTLR_corrected_vs_t1fineL"+ suffix, Form("cDeltaTLRCorrVsT1fineL_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction,kBlue+1);
 

	SaveDeltaTLRVsT1fineGraph(r.t1fineR,r.deltaTLRBase,r.t1fineR_diff,r.deltaTLRBase_diff,"t1fine_{R} [ADC]",dirScatter+ "/deltaTLR_base_vs_t1fineR"+ suffix,Form( "cDeltaTLRBaseVsT1fineR_bar%02d",barID),barID,tacIDL, tacIDR,shiftFraction, kRed+1);
 

	SaveDeltaTLRVsT1fineGraph(r.t1fineR,r.deltaTLRCorr,r.t1fineR_diff,r.deltaTLRCorr_diff,"t1fine_{R} [ADC]",dirScatter + "/deltaTLR_corrected_vs_t1fineR"+ suffix,Form("cDeltaTLRCorrVsT1fineR_bar%02d",barID),barID,tacIDL,tacIDR,shiftFraction,kBlue+1);

    }
}


// --------------------------------------------------------------------------------------------
// --------------------------------------------------------------------------------------------

void scanLR_t1fine_TDCcalib()
{
    using namespace TDCLRScan;

    gROOT->SetBatch(kTRUE);
    setTDRStyle();
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    const int threshold=10;
    const int tacIDL=1;
    const int tacIDR=1;
    const int chipID=7;
    const int branch=1;
    const int nCycles=5;
    const int scanDirection=-1;

    // R starts shifted with respect to the middle of its own measured t1fine range.
    // Example: +0.15 = +15% of the R range toward t1fineMax.
    const double shiftFractionR=+0.15;

    // -1 -> process all bars. Set 0...15 to test one bar only.
    const int selectedBar=-1;

    const std::string calibrationFile="/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";
 
    const std::string linearCorrectionFile=Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt",threshold);
 
    const std::string t1fineRangeFile=Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt",threshold);
 
    const std::string outputBaseDir=Form("/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/scanLR_t1fine/th%02d_TAC_L%02d_TAC_R%02d_shift%+.0fpc",threshold,tacIDL,tacIDR,100.0*shiftFractionR);
  
    gSystem->mkdir(outputBaseDir.c_str(),true);

    const int firstBar=(selectedBar>=0 ? selectedBar : 0);
    const int lastBar =(selectedBar>=0 ? selectedBar : 15);

    for(int barID=firstBar;barID<=lastBar;++barID)
    {
        int channelIDL=-1, channelIDR=-1;
        if(!GetChannelID(barID,"L",channelIDL) || !GetChannelID(barID,"R",channelIDR))
        {
            std::cerr<<"[WARNING] Cannot map channels for bar "<<barID<<std::endl;
            continue;
        }

        TDCCalib calibL,calibR;
        LinearCorrection corrL,corrR;
        T1fineRange rangeL,rangeR;

        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDL,tacIDL,branch,calibL)) continue;
        if(!LoadTDCCalibration(calibrationFile,chipID,channelIDR,tacIDR,branch,calibR)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"L",tacIDL,corrL)) continue;
        if(!LoadLinearCorrection(linearCorrectionFile,barID,"R",tacIDR,corrR)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"L",tacIDL,rangeL)) continue;
        if(!LoadT1fineRange(t1fineRangeFile,barID,"R",tacIDR,rangeR)) continue;

        const int t1fineStartL=MidPoint(rangeL);
        const int t1fineStartR=ShiftedStart(rangeR,shiftFractionR);

        const std::string outputDir=Form("%s/bar%02d",outputBaseDir.c_str(),barID);
        gSystem->mkdir(outputDir.c_str(),true);

        LRResults results;
        try
        {
            results=RunLRScan(calibL,calibR,corrL,corrR,rangeL,rangeR,t1fineStartL,t1fineStartR,nCycles,scanDirection);
        }
        catch(const std::exception& e)
        {
            std::cerr<<"[ERROR] bar "<<barID<<": "<<e.what()<<std::endl;
            continue;
        }

        std::cout<<"\n[BAR "<<barID<<"]"
                 <<" L ch="<<channelIDL<<" R ch="<<channelIDR
                 <<" t1fineStart L/R="<<t1fineStartL<<"/"<<t1fineStartR
                 <<" ranges L=["<<rangeL.t1fineMin<<","<<rangeL.t1fineMax<<"]"
                 <<" R=["<<rangeR.t1fineMin<<","<<rangeR.t1fineMax<<"]"
                 <<" same coarse="<<results.scanSameCoarse.size()
                 <<" different coarse="<<results.scanDifferentCoarse.size()
                 <<std::endl;

        MakePlots(results,outputDir,barID,tacIDL,tacIDR,threshold,t1fineStartL,t1fineStartR,shiftFractionR,nCycles);
    } 

    std::cout<<"\n[OK] Output written under:\n"<<outputBaseDir<<std::endl;
}
