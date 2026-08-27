#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TF1.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

struct DUTLinearCorrectionPoint
{
    int bar = -1;
    std::string side;
    int tacID = -1;
    double xmin = 0.;
    double xmax = 0.;
    double slope = 0.;   // scale parameter of qT1_corr = slope*qT1 + offset
    double offset = 0.;

    double measuredRange() const
    {
        return xmax - xmin;
    }

    double boundaryMismatchPs() const
    {
        return (1.0 - measuredRange()) * 6250.0;
    }
};



    void DrawCMSLabel()
    {
        TLatex latex;
        latex.SetNDC();

        latex.SetTextFont(61);
        latex.SetTextSize(0.05);
        latex.DrawLatex(0.14,0.91,"CMS");

        latex.SetTextFont(52);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.23,0.91,"Preliminary");

        latex.SetTextFont(42);
        latex.SetTextSize(0.038);
        latex.DrawLatex(0.75,0.91,"BTL Test Beam");
    }



//------------------------------------------------------------------------------
// Read one DUT linear-correction file.
//
// Expected format:
//   bar side tacID xmin xmax scale offset
//------------------------------------------------------------------------------
bool ReadDUTLinearCorrectionFile(const std::string& fileName,const std::string& selectedSide,const int selectedTacID,std::vector<DUTLinearCorrectionPoint>& points)
{
    std::ifstream input(fileName);

    if(!input.is_open())
    {
        std::cerr<< "[ERROR] Cannot open input file: "<< fileName<< std::endl;
        return false;
    }

    points.clear();

    std::string line;
    int lineNumber = 0;

    while(std::getline(input, line))
    {
        ++lineNumber;

        if(line.empty())
            continue;

        const std::size_t firstCharacter = line.find_first_not_of(" \t");

        if(firstCharacter == std::string::npos)
            continue;

        if(line[firstCharacter] == '#')
            continue;

        std::istringstream parser(line);

        DUTLinearCorrectionPoint point;

        if(!(parser
             >> point.bar
             >> point.side
             >> point.tacID
             >> point.xmin
             >> point.xmax
             >> point.slope
             >> point.offset))
        {
            std::cerr<< "[WARNING] Cannot parse line "<< lineNumber << ": "<< line<< std::endl;
            continue;
        }

        if(point.side != selectedSide)
            continue;

        if(point.tacID != selectedTacID)
            continue;

        if(point.bar < 0 || point.bar > 15)
        {
            std::cerr<< "[WARNING] Invalid bar ID at line "<< lineNumber<< ": "<< point.bar<< std::endl;
            continue;
        }

        if(!std::isfinite(point.xmin) ||
           !std::isfinite(point.xmax) ||
           !std::isfinite(point.slope) ||
           !std::isfinite(point.offset))
        {
            std::cerr<< "[WARNING] Non-finite parameter at line "<< lineNumber<< std::endl;
            continue;
        }

        if(point.xmax <= point.xmin)
        {
            std::cerr
                << "[WARNING] Invalid qT1 range for bar "
                << point.bar
                << ": xmin="
                << point.xmin
                << ", xmax="
                << point.xmax
                << std::endl;
            continue;
        }

        points.push_back(point);
    }

    std::sort(points.begin(),points.end(),[](const DUTLinearCorrectionPoint& a,const DUTLinearCorrectionPoint& b)
        {
            return a.bar < b.bar;
        });

    if(points.empty())
    {
        std::cerr
            << "[ERROR] No entries found for side="
            << selectedSide
            << ", TAC ID="
            << selectedTacID
            << " in "
            << fileName
            << std::endl;
        return false;
    }

    return true;
}


//------------------------------------------------------------------------------
// Main macro.
//
// Example:
// root -l -b -q \
// 'plotDUTSlopeVsRangeMismatch.C("/path/linear_transformation_DUT",10,0,"L","plots")'
//
// The input file is built as:
//   <directory>/DUT_t1fine_linearCorrection_thXX.txt
//------------------------------------------------------------------------------
void TGraph_slope_vs_predicted_jump(const int threshold = 10,const int tacID = 1,const std::string& side = "L",const bool fitLinearCorrelation = true)
{
    if(side != "L" && side != "R")
    {
        std::cerr<< "[ERROR] side must be \"L\" or \"R\"." << std::endl;
        return;
    }

    if(tacID < 0)
    {
        std::cerr<< "[ERROR] TAC ID must be non-negative."<< std::endl;
        return;
    }

    setTDRStyle();
    gROOT->SetBatch(kTRUE);
    gROOT->ForceStyle();
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
 
    const std::string  correctionDirectory = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT";
    const std::string outputDirectory = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/mc_toy/slope_vs_predicted_jump";
    TString inputFileName = Form("%s/DUT_linearCorrection_th%02d.txt",correctionDirectory.c_str(),threshold);
    std::vector<DUTLinearCorrectionPoint> points;

    if(!ReadDUTLinearCorrectionFile(inputFileName.Data(), side,tacID,points))
    {
        return;
    }

    gSystem->mkdir(outputDirectory.c_str(), true);

    const int nPoints = static_cast<int>(points.size());

    std::vector<double> x(nPoints);
    std::vector<double> y(nPoints);

    std::cout
        << "\nSelected DUT entries:"
        << "\n  threshold = " << threshold
        << "\n  side      = " << side
        << "\n  TAC ID    = " << tacID
        << "\n"
        << std::endl;

    std::cout
        << std::setw(6)  << "bar"
        << std::setw(16) << "slope"
        << std::setw(16) << "xmin"
        << std::setw(16) << "xmax"
        << std::setw(18) << "qT1 range"
        << std::setw(24) << "(1-range)*6250 [ps]"
        << "\n";

    for(int i = 0; i < nPoints; ++i)
    {
        x[i] = points[i].slope;
        y[i] = points[i].boundaryMismatchPs();

        std::cout
            << std::setw(6)  << points[i].bar
            << std::setw(16) << std::setprecision(9) << points[i].slope
            << std::setw(16) << points[i].xmin
            << std::setw(16) << points[i].xmax
            << std::setw(18) << points[i].measuredRange()
            << std::setw(24) << points[i].boundaryMismatchPs()
            << "\n";
    }

    TGraph* graph = new TGraph(nPoints, x.data(), y.data());

    graph->SetName(Form("g_slope_vs_qT1RangeMismatch_th%02d_tac%d_%s",threshold,tacID,side.c_str()));
    graph->SetTitle(Form("DUT linear correction, threshold %d, TAC ID %d, side %s;""linear correction slope;""(1 - (qT1_{max}-qT1_{min})) #times 6250 [ps]",threshold,tacID,side.c_str()));

    graph->SetMarkerStyle(24);
    graph->SetMarkerSize(1.25);
    graph->SetLineWidth(0);

    TCanvas* canvas = new TCanvas("c_slope_vs_qT1RangeMismatch","DUT slope vs qT1 range mismatch",1000,800);

    canvas->SetGridx();
    canvas->SetGridy();
    canvas->SetLeftMargin(0.14);
    canvas->SetRightMargin(0.05);
    canvas->SetBottomMargin(0.13);
    canvas->SetTopMargin(0.10);
    canvas->SetTickx();
    canvas->SetTicky();
 
    graph->Draw("AP");

    graph->GetXaxis()->SetTitleOffset(1.);
    graph->GetYaxis()->SetTitleOffset(1.1);

    // Add some margin to avoid clipping the labels.
    const auto [xMinIterator, xMaxIterator] = std::minmax_element(x.begin(), x.end());
    const auto [yMinIterator, yMaxIterator] = std::minmax_element(y.begin(), y.end());

    double xSpan = *xMaxIterator - *xMinIterator;
    double ySpan = *yMaxIterator - *yMinIterator;

    if(xSpan <= 0.)
        xSpan = std::max(1.e-4, std::abs(*xMinIterator)*0.02);

    if(ySpan <= 0.)
        ySpan = std::max(1., std::abs(*yMinIterator)*0.10);

    graph->GetXaxis()->SetLimits(*xMinIterator - 0.12*xSpan,*xMaxIterator + 0.12*xSpan);
    graph->SetMinimum(*yMinIterator - 0.15*ySpan);
    graph->SetMaximum(*yMaxIterator + 0.20*ySpan);

    // Horizontal reference: an exactly unitary measured qT1 range gives y = 0.
    TLine* zeroLine = new TLine(*xMinIterator - 0.12*xSpan,0.,*xMaxIterator + 0.12*xSpan,0.);

    zeroLine->SetLineStyle(2);
    zeroLine->SetLineWidth(3);
    zeroLine->SetLineColor(kGray + 3);
    zeroLine->Draw("same");

    // Label every point with the corresponding DUT bar.
    std::vector<TLatex*> barLabels;
    barLabels.reserve(points.size());

    for(int i = 0; i < nPoints; ++i)
    {
        TLatex* label = new TLatex(x[i],y[i] + 0.025*ySpan,Form("%d", points[i].bar));

        label->SetTextAlign(21);
        label->SetTextSize(0.025);
        label->Draw("same");

        barLabels.push_back(label);
    }

    TF1* linearFit = nullptr;

    if(fitLinearCorrelation && nPoints >= 3)
    {
        linearFit = new TF1("f_linearCorrelation","[0]+[1]*x",*xMinIterator - 0.05*xSpan,*xMaxIterator + 0.05*xSpan);
        graph->Fit(linearFit, "Q");

        linearFit->SetLineWidth(2);
        linearFit->Draw("same");

        TLatex fitLabel;
        fitLabel.SetNDC();
        fitLabel.SetTextSize(0.032);
        fitLabel.DrawLatex(0.17,0.79,Form("Linear fit: y = %.3f %+.3f x",linearFit->GetParameter(0),linearFit->GetParameter(1)));
        fitLabel.DrawLatex(0.17,0.74,Form("#chi^{2}/ndf = %.1f/%d",linearFit->GetChisquare(),linearFit->GetNDF()));
    }

    TLatex info;
    info.SetNDC();
    info.SetTextSize(0.034);
    info.DrawLatex(0.17,0.84,Form("th = %d, TAC = %d, side = %s",threshold,tacID,side.c_str()));

    DrawCMSLabel();
    canvas->Modified();
    canvas->Update();

    const TString outputBaseName = Form("%s/DUT_slope_vs_qT1RangeMismatch_th%02d_tac%d_%s",outputDirectory.c_str(),threshold,tacID,side.c_str());

    canvas->SaveAs(outputBaseName + ".png");
    canvas->SaveAs(outputBaseName + ".pdf");
/*
    TFile outputRootFile(outputBaseName + ".root", "RECREATE");
    graph->Write();

    if(linearFit)
        linearFit->Write();

    canvas->Write();
    outputRootFile.Close();
*/

    std::cout
        << "\n[INFO] Saved:"
        << "\n  " << outputBaseName << ".png"
        << "\n  " << outputBaseName << ".pdf"
        << "\n  " << outputBaseName << ".root"
        << std::endl;
}

