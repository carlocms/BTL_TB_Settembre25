// ============================================================================
// compareCombinedVsSlopeLT_invariant.C
//
// Valid comparison between:
//
//   Combined 4-parameter energy fit:
//     DeltaT(E) = q0 + q1/(a + b E)
//
// and the standard Slope-LT method:
//     S_LUT(E) = a_LUT + b_LUT E
//     DeltaT = q0_LT + q1_LT / S_LUT
//
// IMPORTANT:
// The combined parametrization has the exact scale degeneracy
//
//   (q1,a,b) -> lambda (q1,a,b)
//
// so q1, a and b must NOT be compared individually without checking the
// common scale factor.
//
// This macro therefore produces:
//
//  (1) Scale-ratio diagnostic:
//        q1_comb/q1_LT, a_comb/a_LUT, b_comb/b_LUT
//      If the difference were ONLY the exact scale degeneracy, the three
//      ratios would be equal channel-by-channel.
//
//  (2) Canonical scale-invariant parameter:
//        E0 = a/b
//      combined vs Slope-LT.
//
//  (3) Local derivative at a configurable pivot energy:
//        m(Ep) = df/dE = -q1*b/(a+bE)^2
//      combined vs Slope-LT.
//
//  (4) Time-walk variation across a configurable energy interval:
//        DeltaWalk(E1,E2) = f(E2)-f(E1)
//      combined vs Slope-LT.
//
//  (5) Curvature at the pivot:
//        f''(Ep) = 2*q1*b^2/(a+bE)^3
//      combined vs Slope-LT.
//
//  (6) TSV with all quantities.
//
// Default selection:
//   bars 03-12, ith2=32 DAC, Vov=3.00 V, energyBin=1.
//
// Inputs:
//   combinedRootFileName : Step2 ROOT containing f_white4Par_*
//   slopeLookupTSV       : TSV with p0,p1 of S(E)=p0+p1*E
//   awcRootFileName      : ROOT containing f_AWClookup_*
//
// ============================================================================

#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TH1F.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>


// ============================================================================
// Slope-LUT payload record
// ============================================================================

struct SlopeLUTRecord
{
    int bar = -1;
    std::string side;
    int ith2 = -1;
    double Vov = 0.;
    int energyBin = -1;

    double a = 0.;
    double aErr = 0.;
    double b = 0.;
    double bErr = 0.;
};


// ============================================================================
// One DUT channel
// ============================================================================

struct ChannelComparison
{
    int bar = -1;
    std::string side;

    // Combined fit
    double q1Comb = 0.;
    double q1CombErr = 0.;
    double aComb = 0.;
    double aCombErr = 0.;
    double bComb = 0.;
    double bCombErr = 0.;

    // Slope-LT
    double q1LT = 0.;
    double q1LTErr = 0.;
    double awcRaw = 0.;
    double awcRawErr = 0.;
    double aLT = 0.;
    double aLTErr = 0.;
    double bLT = 0.;
    double bLTErr = 0.;

    // Exact scale-degeneracy diagnostics
    double ratioQ1 = 0.;
    double ratioA = 0.;
    double ratioB = 0.;

    // Scale-invariant canonical variables
    double E0Comb = 0.;
    double E0LT = 0.;
    double AComb = 0.;
    double ALT = 0.;

    // Function-level observables
    double localSlopeComb = 0.;
    double localSlopeLT = 0.;
    double deltaWalkComb = 0.;
    double deltaWalkLT = 0.;
    double curvatureComb = 0.;
    double curvatureLT = 0.;
};


using SlopeKey = std::tuple<int,std::string,int,int,int>;


// ============================================================================
// Read slope-LUT TSV
//
// Expected columns:
// bar side ith2 Vov energyBin nPoints fitEmin fitEmax
// p0 p0Error p1 p1Error chi2 ndf chi2ndf
//
// Here:
//   a_LUT = p0
//   b_LUT = p1
// ============================================================================

bool ReadSlopeLUTTSV(
    const std::string& fileName,
    std::map<SlopeKey,SlopeLUTRecord>& records)
{
    std::ifstream input(fileName);

    if(!input.is_open())
    {
        std::cerr << "[ERROR] Cannot open slope-LUT TSV: "
                  << fileName << std::endl;
        return false;
    }

    std::string line;

    while(std::getline(input,line))
    {
        if(line.empty() || line[0] == '#')
            continue;

        if(line.find("bar") == 0)
            continue;

        std::stringstream ss(line);

        int bar = -1;
        std::string side;
        int ith2 = -1;
        double Vov = 0.;
        int energyBin = -1;
        int nPoints = 0;

        double fitEmin = 0.;
        double fitEmax = 0.;
        double p0 = 0.;
        double p0Err = 0.;
        double p1 = 0.;
        double p1Err = 0.;
        double chi2 = 0.;
        double ndf = 0.;
        double chi2ndf = 0.;

        if(!(ss >> bar >> side >> ith2 >> Vov >> energyBin
                >> nPoints >> fitEmin >> fitEmax
                >> p0 >> p0Err >> p1 >> p1Err
                >> chi2 >> ndf >> chi2ndf))
        {
            continue;
        }

        SlopeLUTRecord record;

        record.bar = bar;
        record.side = side;
        record.ith2 = ith2;
        record.Vov = Vov;
        record.energyBin = energyBin;

        record.a = p0;
        record.aErr = std::abs(p0Err);
        record.b = p1;
        record.bErr = std::abs(p1Err);

        const int Vov100 =
            static_cast<int>(std::lround(100.*Vov));

        records[
            std::make_tuple(
                bar,
                side,
                ith2,
                Vov100,
                energyBin
            )
        ] = record;
    }

    std::cout
        << "[INFO] Loaded "
        << records.size()
        << " slope-LUT records"
        << std::endl;

    return !records.empty();
}


// ============================================================================
// Mathematical quantities
// ============================================================================

double EvaluateDerivative(
    const double q1,
    const double a,
    const double b,
    const double energy)
{
    const double den = a+b*energy;

    if(std::abs(den) < 1.e-15)
        return std::numeric_limits<double>::quiet_NaN();

    return -q1*b/(den*den);
}


double EvaluateSecondDerivative(
    const double q1,
    const double a,
    const double b,
    const double energy)
{
    const double den = a+b*energy;

    if(std::abs(den) < 1.e-15)
        return std::numeric_limits<double>::quiet_NaN();

    return 2.*q1*b*b/(den*den*den);
}


double EvaluateWalkDifference(
    const double q1,
    const double a,
    const double b,
    const double energy1,
    const double energy2)
{
    const double den1 = a+b*energy1;
    const double den2 = a+b*energy2;

    if(std::abs(den1) < 1.e-15 ||
       std::abs(den2) < 1.e-15)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return q1/den2-q1/den1;
}


// ============================================================================
// Pearson correlation
// ============================================================================

double Pearson(
    const std::vector<double>& x,
    const std::vector<double>& y)
{
    if(x.size() != y.size() || x.size() < 2)
        return 0.;

    double meanX = 0.;
    double meanY = 0.;

    for(size_t i = 0; i < x.size(); ++i)
    {
        meanX += x[i];
        meanY += y[i];
    }

    meanX /= static_cast<double>(x.size());
    meanY /= static_cast<double>(y.size());

    double covariance = 0.;
    double varianceX = 0.;
    double varianceY = 0.;

    for(size_t i = 0; i < x.size(); ++i)
    {
        const double dx = x[i]-meanX;
        const double dy = y[i]-meanY;

        covariance += dx*dy;
        varianceX += dx*dx;
        varianceY += dy*dy;
    }

    if(varianceX <= 0. || varianceY <= 0.)
        return 0.;

    return covariance/std::sqrt(varianceX*varianceY);
}


// ============================================================================
// Automatic plot range
// ============================================================================

void GetRange(
    const std::vector<double>& values,
    double& minValue,
    double& maxValue,
    const double margin = 0.15)
{
    minValue = std::numeric_limits<double>::max();
    maxValue = -std::numeric_limits<double>::max();

    for(const double value : values)
    {
        if(!std::isfinite(value))
            continue;

        minValue = std::min(minValue,value);
        maxValue = std::max(maxValue,value);
    }

    if(!(maxValue > minValue))
    {
        minValue -= 1.;
        maxValue += 1.;
        return;
    }

    const double width = maxValue-minValue;

    minValue -= margin*width;
    maxValue += margin*width;
}


// ============================================================================
// Generic combined-vs-LT scatter plot
// ============================================================================

void DrawCombinedVsLT(
    const std::vector<ChannelComparison>& channels,
    const std::string& quantity,
    const std::string& xTitle,
    const std::string& yTitle,
    const std::string& canvasName,
    const std::string& outputDir)
{
    std::vector<double> xL,yL,xR,yR,xAll,yAll;

    for(const auto& c : channels)
    {
        double x = 0.;
        double y = 0.;

        if(quantity == "E0")
        {
            x = c.E0LT;
            y = c.E0Comb;
        }
        else if(quantity == "A")
        {
            x = c.ALT;
            y = c.AComb;
        }
        else if(quantity == "slope")
        {
            x = c.localSlopeLT;
            y = c.localSlopeComb;
        }
        else if(quantity == "walk")
        {
            x = c.deltaWalkLT;
            y = c.deltaWalkComb;
        }
        else if(quantity == "curvature")
        {
            x = c.curvatureLT;
            y = c.curvatureComb;
        }
        else
        {
            continue;
        }

        if(!std::isfinite(x) || !std::isfinite(y))
            continue;

        xAll.push_back(x);
        yAll.push_back(y);

        if(c.side == "L")
        {
            xL.push_back(x);
            yL.push_back(y);
        }
        else
        {
            xR.push_back(x);
            yR.push_back(y);
        }
    }

    if(xAll.empty())
        return;

    TGraphErrors* gL =
        new TGraphErrors(
            static_cast<int>(xL.size()),
            xL.data(),
            yL.data(),
            nullptr,
            nullptr
        );

    TGraphErrors* gR =
        new TGraphErrors(
            static_cast<int>(xR.size()),
            xR.data(),
            yR.data(),
            nullptr,
            nullptr
        );

    gL->SetMarkerStyle(20);
    gL->SetMarkerSize(1.2);
    gL->SetMarkerColor(kBlue+1);
    gL->SetLineColor(kBlue+1);

    gR->SetMarkerStyle(21);
    gR->SetMarkerSize(1.2);
    gR->SetMarkerColor(kRed+1);
    gR->SetLineColor(kRed+1);

    double xmin = 0.;
    double xmax = 0.;
    double ymin = 0.;
    double ymax = 0.;

    GetRange(xAll,xmin,xmax);
    GetRange(yAll,ymin,ymax);

    const double commonMin = std::min(xmin,ymin);
    const double commonMax = std::max(xmax,ymax);

    xmin = commonMin;
    ymin = commonMin;
    xmax = commonMax;
    ymax = commonMax;

    TCanvas* canvas =
        new TCanvas(
            canvasName.c_str(),
            canvasName.c_str(),
            900,
            780
        );

    canvas->SetGridx();
    canvas->SetGridy();

    TH1F* frame =
        canvas->DrawFrame(
            xmin,
            ymin,
            xmax,
            ymax
        );

    frame->SetTitle("");
    frame->GetXaxis()->SetTitle(xTitle.c_str());
    frame->GetYaxis()->SetTitle(yTitle.c_str());
    frame->GetXaxis()->SetTitleSize(0.050);
    frame->GetYaxis()->SetTitleSize(0.050);
    frame->GetXaxis()->SetLabelSize(0.042);
    frame->GetYaxis()->SetLabelSize(0.042);
    frame->GetYaxis()->SetTitleOffset(1.25);

    gL->Draw("P SAME");
    gR->Draw("P SAME");

    TLine* identity =
        new TLine(
            commonMin,
            commonMin,
            commonMax,
            commonMax
        );

    identity->SetLineStyle(2);
    identity->SetLineWidth(2);
    identity->SetLineColor(kGray+2);
    identity->Draw("SAME");

    const double rhoAll = Pearson(xAll,yAll);
    const double rhoL = Pearson(xL,yL);
    const double rhoR = Pearson(xR,yR);

    TLegend* legend =
        new TLegend(
            0.16,
            0.70,
            0.52,
            0.88
        );

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.030);

    legend->AddEntry(
        gL,
        Form("Side L  (#rho = %.3f)",rhoL),
        "p"
    );

    legend->AddEntry(
        gR,
        Form("Side R  (#rho = %.3f)",rhoR),
        "p"
    );

    legend->AddEntry(
        (TObject*)0,
        Form("All channels: #rho = %.3f",rhoAll),
        ""
    );

    legend->AddEntry(
        identity,
        "Combined = Slope-LT",
        "l"
    );

    legend->Draw();

    TLatex latex;

    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.040);
    latex.DrawLatex(
        0.16,
        0.94,
        "CMS #it{Private work}"
    );

    latex.SetTextSize(0.034);
    latex.DrawLatex(
        0.64,
        0.94,
        "BTL Test Beam"
    );

    canvas->Modified();
    canvas->Update();

    canvas->SaveAs(
        Form(
            "%s/%s.png",
            outputDir.c_str(),
            canvasName.c_str()
        )
    );

    canvas->SaveAs(
        Form(
            "%s/%s.pdf",
            outputDir.c_str(),
            canvasName.c_str()
        )
    );

    std::cout
        << "[PLOT] "
        << canvasName
        << " : rho(all)="
        << rhoAll
        << ", rho(L)="
        << rhoL
        << ", rho(R)="
        << rhoR
        << std::endl;

    delete legend;
    delete identity;
    delete frame;
    delete canvas;
    delete gL;
    delete gR;
}


// ============================================================================
// Exact-scale-degeneracy test:
//
// If Combined differs from Slope-LT only by
//
//   (q1,a,b) -> lambda(q1,a,b)
//
// then:
//
//   q1_comb/q1_LT = a_comb/a_LT = b_comb/b_LT = lambda.
//
// Draw the three ratios as a function of DUT channel.
// ============================================================================

void DrawScaleRatioDiagnostic(
    const std::vector<ChannelComparison>& channels,
    const std::string& selectedSide,
    const int firstBar,
    const int lastBar,
    const std::string& outputDir)
{
    std::vector<double> x;
    std::vector<double> ratioQ1;
    std::vector<double> ratioA;
    std::vector<double> ratioB;

    for(const auto& c : channels)
    {
        if(c.side != selectedSide)
            continue;

        x.push_back(c.bar);
        ratioQ1.push_back(c.ratioQ1);
        ratioA.push_back(c.ratioA);
        ratioB.push_back(c.ratioB);
    }

    if(x.empty())
        return;

    std::vector<double> allValues;

    allValues.insert(
        allValues.end(),
        ratioQ1.begin(),
        ratioQ1.end()
    );

    allValues.insert(
        allValues.end(),
        ratioA.begin(),
        ratioA.end()
    );

    allValues.insert(
        allValues.end(),
        ratioB.begin(),
        ratioB.end()
    );

    double ymin = 0.;
    double ymax = 0.;

    GetRange(
        allValues,
        ymin,
        ymax,
        0.20
    );

    const std::string canvasName =
        Form(
            "scaleRatioDiagnostic_side%s",
            selectedSide.c_str()
        );

    TCanvas* canvas =
        new TCanvas(
            canvasName.c_str(),
            canvasName.c_str(),
            1000,
            760
        );

    canvas->SetGridx();
    canvas->SetGridy();

    TH1F* frame =
        canvas->DrawFrame(
            firstBar-0.5,
            ymin,
            lastBar+0.5,
            ymax
        );

    frame->SetTitle("");

    frame->GetXaxis()->SetTitle(
        "bar index"
    );

    frame->GetYaxis()->SetTitle(
        "Combined / Slope-LT parameter ratio"
    );

    TGraphErrors* graphQ1 =
        new TGraphErrors(
            static_cast<int>(x.size()),
            x.data(),
            ratioQ1.data(),
            nullptr,
            nullptr
        );

    TGraphErrors* graphA =
        new TGraphErrors(
            static_cast<int>(x.size()),
            x.data(),
            ratioA.data(),
            nullptr,
            nullptr
        );

    TGraphErrors* graphB =
        new TGraphErrors(
            static_cast<int>(x.size()),
            x.data(),
            ratioB.data(),
            nullptr,
            nullptr
        );

    graphQ1->SetMarkerStyle(20);
    graphQ1->SetMarkerSize(1.2);
    graphQ1->SetMarkerColor(kBlue+1);
    graphQ1->SetLineColor(kBlue+1);

    graphA->SetMarkerStyle(21);
    graphA->SetMarkerSize(1.2);
    graphA->SetMarkerColor(kRed+1);
    graphA->SetLineColor(kRed+1);

    graphB->SetMarkerStyle(22);
    graphB->SetMarkerSize(1.3);
    graphB->SetMarkerColor(kGreen+2);
    graphB->SetLineColor(kGreen+2);

    graphQ1->Draw("P SAME");
    graphA->Draw("P SAME");
    graphB->Draw("P SAME");

    TLegend* legend =
        new TLegend(
            0.16,
            0.70,
            0.58,
            0.88
        );

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.030);

    legend->AddEntry(
        graphQ1,
        "q_{1}^{comb}/q_{1}^{LT}",
        "p"
    );

    legend->AddEntry(
        graphA,
        "a_{comb}/a_{LUT}",
        "p"
    );

    legend->AddEntry(
        graphB,
        "b_{comb}/b_{LUT}",
        "p"
    );

    legend->Draw();

    TLatex latex;

    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.040);

    latex.DrawLatex(
        0.16,
        0.94,
        "CMS #it{Private work}"
    );

    latex.SetTextSize(0.034);

    latex.DrawLatex(
        0.64,
        0.94,
        Form(
            "BTL Test Beam - Side %s",
            selectedSide.c_str()
        )
    );

    canvas->Modified();
    canvas->Update();

    canvas->SaveAs(
        Form(
            "%s/%s.png",
            outputDir.c_str(),
            canvasName.c_str()
        )
    );

    canvas->SaveAs(
        Form(
            "%s/%s.pdf",
            outputDir.c_str(),
            canvasName.c_str()
        )
    );

    delete legend;
    delete graphB;
    delete graphA;
    delete graphQ1;
    delete frame;
    delete canvas;
}


// ============================================================================
// Main
// ============================================================================

void compareCombinedVsSlopeLT_invariant(
    const char* combinedRootFileName,
    const char* slopeLookupTSV,
    const char* awcRootFileName,
    const char* outputDirectory =
      "./combined_vs_slopeLT_invariant",
    const int selectedIth2 = 32,
    const double selectedVov = 3.00,
    const int selectedEnergyBin = 1,
    const int firstBar = 3,
    const int lastBar = 12,
    const double pivotEnergy = 500.,
    const double energyLow = 350.,
    const double energyHigh = 750.)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    const std::string outputDir =
        outputDirectory;

    gSystem->mkdir(
        outputDir.c_str(),
        true
    );

    // ------------------------------------------------------------------------
    // Open ROOT files
    // ------------------------------------------------------------------------

    TFile* combinedFile =
        TFile::Open(
            combinedRootFileName,
            "READ"
        );

    if(!combinedFile ||
       combinedFile->IsZombie())
    {
        std::cerr
            << "[ERROR] Cannot open combined ROOT file: "
            << combinedRootFileName
            << std::endl;

        return;
    }

    TFile* awcFile =
        TFile::Open(
            awcRootFileName,
            "READ"
        );

    if(!awcFile ||
       awcFile->IsZombie())
    {
        std::cerr
            << "[ERROR] Cannot open AWC ROOT file: "
            << awcRootFileName
            << std::endl;

        combinedFile->Close();
        delete combinedFile;

        return;
    }

    // ------------------------------------------------------------------------
    // Load Slope-LUT TSV
    // ------------------------------------------------------------------------

    std::map<
        SlopeKey,
        SlopeLUTRecord
    > slopeRecords;

    if(!ReadSlopeLUTTSV(
         slopeLookupTSV,
         slopeRecords))
    {
        awcFile->Close();
        combinedFile->Close();

        delete awcFile;
        delete combinedFile;

        return;
    }

    const int selectedVov100 =
        static_cast<int>(
            std::lround(
                100.*selectedVov
            )
        );

    std::vector<ChannelComparison>
        channels;

    // ------------------------------------------------------------------------
    // Loop channels
    // ------------------------------------------------------------------------

    for(int bar = firstBar;
        bar <= lastBar;
        ++bar)
    {
        for(const std::string side :
            {"L","R"})
        {
            // Combined fit name
            const std::string profileName =
                (side == "L") ?
                Form(
                    "p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                    bar,
                    selectedVov,
                    selectedIth2,
                    selectedEnergyBin
                ) :
                Form(
                    "p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov%.2f_th%02d_energyBin%02d",
                    bar,
                    selectedVov,
                    selectedIth2,
                    selectedEnergyBin
                );

            const std::string combinedFitName =
                Form(
                    "f_white4Par_%s",
                    profileName.c_str()
                );

            TF1* combinedFit =
                dynamic_cast<TF1*>(
                    combinedFile->Get(
                        combinedFitName.c_str()
                    )
                );

            if(!combinedFit)
            {
                std::cerr
                    << "[MISSING] "
                    << combinedFitName
                    << std::endl;

                continue;
            }

            // Slope-LUT
            const SlopeKey key =
                std::make_tuple(
                    bar,
                    side,
                    selectedIth2,
                    selectedVov100,
                    selectedEnergyBin
                );

            auto slopeIterator =
                slopeRecords.find(
                    key
                );

            if(slopeIterator ==
               slopeRecords.end())
            {
                std::cerr
                    << "[MISSING LUT] bar "
                    << bar
                    << " "
                    << side
                    << std::endl;

                continue;
            }

            const SlopeLUTRecord&
                slope =
                    slopeIterator->second;

            // AWC raw / q1_LT
            const std::string awcFitName =
                Form(
                    "f_AWClookup_bar%02d_%s_Vov%.2f_th%02d_energyBin%02d",
                    bar,
                    side.c_str(),
                    selectedVov,
                    selectedIth2,
                    selectedEnergyBin
                );

            TF1* awcFit =
                dynamic_cast<TF1*>(
                    awcFile->Get(
                        awcFitName.c_str()
                    )
                );

            if(!awcFit)
            {
                std::cerr
                    << "[MISSING AWC] "
                    << awcFitName
                    << std::endl;

                continue;
            }

            // --------------------------------------------------------------
            // Combined fit parameters
            // --------------------------------------------------------------

            const double q1Comb =
                combinedFit->GetParameter(1);

            const double q1CombErr =
                std::abs(
                    combinedFit->GetParError(1)
                );

            const double aComb =
                combinedFit->GetParameter(2);

            const double aCombErr =
                std::abs(
                    combinedFit->GetParError(2)
                );

            const double bComb =
                combinedFit->GetParameter(3);

            const double bCombErr =
                std::abs(
                    combinedFit->GetParError(3)
                );

            // --------------------------------------------------------------
            // Slope-LT parameters
            // --------------------------------------------------------------

            const double q1LT =
                awcFit->GetParameter(1);

            const double q1LTErr =
                std::abs(
                    awcFit->GetParError(1)
                );

            const double awcRaw =
                q1LT/1000.;

            const double awcRawErr =
                q1LTErr/1000.;

            const double aLT =
                slope.a;

            const double aLTErr =
                slope.aErr;

            const double bLT =
                slope.b;

            const double bLTErr =
                slope.bErr;

            if(std::abs(q1LT) < 1.e-15 ||
               std::abs(aLT) < 1.e-15 ||
               std::abs(bLT) < 1.e-15 ||
               std::abs(bComb) < 1.e-15)
            {
                continue;
            }

            ChannelComparison c;

            c.bar = bar;
            c.side = side;

            c.q1Comb = q1Comb;
            c.q1CombErr = q1CombErr;

            c.aComb = aComb;
            c.aCombErr = aCombErr;

            c.bComb = bComb;
            c.bCombErr = bCombErr;

            c.q1LT = q1LT;
            c.q1LTErr = q1LTErr;

            c.awcRaw = awcRaw;
            c.awcRawErr = awcRawErr;

            c.aLT = aLT;
            c.aLTErr = aLTErr;

            c.bLT = bLT;
            c.bLTErr = bLTErr;

            // --------------------------------------------------------------
            // Exact scale ratios
            // --------------------------------------------------------------

            c.ratioQ1 =
                q1Comb/q1LT;

            c.ratioA =
                aComb/aLT;

            c.ratioB =
                bComb/bLT;

            // --------------------------------------------------------------
            // Scale-invariant canonical parameters
            //
            // f(E) = q0 + A/(E+E0)
            //
            // E0 = a/b
            // A  = q1/b
            // --------------------------------------------------------------

            c.E0Comb =
                aComb/bComb;

            c.E0LT =
                aLT/bLT;

            c.AComb =
                q1Comb/bComb;

            c.ALT =
                q1LT/bLT;

            // --------------------------------------------------------------
            // Function-level comparisons
            // --------------------------------------------------------------

            c.localSlopeComb =
                EvaluateDerivative(
                    q1Comb,
                    aComb,
                    bComb,
                    pivotEnergy
                );

            c.localSlopeLT =
                EvaluateDerivative(
                    q1LT,
                    aLT,
                    bLT,
                    pivotEnergy
                );

            c.deltaWalkComb =
                EvaluateWalkDifference(
                    q1Comb,
                    aComb,
                    bComb,
                    energyLow,
                    energyHigh
                );

            c.deltaWalkLT =
                EvaluateWalkDifference(
                    q1LT,
                    aLT,
                    bLT,
                    energyLow,
                    energyHigh
                );

            c.curvatureComb =
                EvaluateSecondDerivative(
                    q1Comb,
                    aComb,
                    bComb,
                    pivotEnergy
                );

            c.curvatureLT =
                EvaluateSecondDerivative(
                    q1LT,
                    aLT,
                    bLT,
                    pivotEnergy
                );

            channels.push_back(c);

            std::cout
                << "[CHANNEL] bar "
                << bar
                << " "
                << side
                << " : q1 ratio="
                << c.ratioQ1
                << ", a ratio="
                << c.ratioA
                << ", b ratio="
                << c.ratioB
                << ", E0 comb/LT="
                << c.E0Comb
                << "/"
                << c.E0LT
                << ", local slope comb/LT="
                << c.localSlopeComb
                << "/"
                << c.localSlopeLT
                << std::endl;
        }
    }

    if(channels.empty())
    {
        std::cerr
            << "[ERROR] No valid channels."
            << std::endl;

        awcFile->Close();
        combinedFile->Close();

        delete awcFile;
        delete combinedFile;

        return;
    }

    // ------------------------------------------------------------------------
    // TSV
    // ------------------------------------------------------------------------

    const std::string tsvName =
        outputDir +
        "/combined_vs_slopeLT_invariant.tsv";

    std::ofstream out(
        tsvName
    );

    out
        << "bar\tside"
        << "\tq1Comb\tq1LT\tAWCraw_uA"
        << "\taComb\taLT\tbComb\tbLT"
        << "\tratioQ1\tratioA\tratioB"
        << "\tE0Comb\tE0LT\tAComb\tALT"
        << "\tlocalSlopeComb\tlocalSlopeLT"
        << "\tdeltaWalkComb\tdeltaWalkLT"
        << "\tcurvatureComb\tcurvatureLT"
        << "\n";

    out
        << std::setprecision(12);

    for(const auto& c : channels)
    {
        out
            << c.bar << "\t"
            << c.side << "\t"
            << c.q1Comb << "\t"
            << c.q1LT << "\t"
            << c.awcRaw << "\t"
            << c.aComb << "\t"
            << c.aLT << "\t"
            << c.bComb << "\t"
            << c.bLT << "\t"
            << c.ratioQ1 << "\t"
            << c.ratioA << "\t"
            << c.ratioB << "\t"
            << c.E0Comb << "\t"
            << c.E0LT << "\t"
            << c.AComb << "\t"
            << c.ALT << "\t"
            << c.localSlopeComb << "\t"
            << c.localSlopeLT << "\t"
            << c.deltaWalkComb << "\t"
            << c.deltaWalkLT << "\t"
            << c.curvatureComb << "\t"
            << c.curvatureLT
            << "\n";
    }

    out.close();

    // ------------------------------------------------------------------------
    // Plots
    // ------------------------------------------------------------------------

    DrawScaleRatioDiagnostic(
        channels,
        "L",
        firstBar,
        lastBar,
        outputDir
    );

    DrawScaleRatioDiagnostic(
        channels,
        "R",
        firstBar,
        lastBar,
        outputDir
    );

    DrawCombinedVsLT(
        channels,
        "E0",
        "E_{0}^{Slope-LT}=a_{LUT}/b_{LUT} [ADC]",
        "E_{0}^{comb}=a_{comb}/b_{comb} [ADC]",
        "E0_combined_vs_slopeLT",
        outputDir
    );

    DrawCombinedVsLT(
        channels,
        "A",
        "A^{Slope-LT}=q_{1}^{LT}/b_{LUT} [ps #upoint ADC]",
        "A^{comb}=q_{1}^{comb}/b_{comb} [ps #upoint ADC]",
        "A_combined_vs_slopeLT",
        outputDir
    );

    DrawCombinedVsLT(
        channels,
        "slope",
        Form(
            "d#DeltaT/dE Slope-LT at E=%.0f ADC [ps/ADC]",
            pivotEnergy
        ),
        Form(
            "d#DeltaT/dE combined at E=%.0f ADC [ps/ADC]",
            pivotEnergy
        ),
        "localEnergySlope_combined_vs_slopeLT",
        outputDir
    );

    DrawCombinedVsLT(
        channels,
        "walk",
        Form(
            "#DeltaT(%.0f)-#DeltaT(%.0f) Slope-LT [ps]",
            energyHigh,
            energyLow
        ),
        Form(
            "#DeltaT(%.0f)-#DeltaT(%.0f) combined [ps]",
            energyHigh,
            energyLow
        ),
        "walkVariation_combined_vs_slopeLT",
        outputDir
    );

    DrawCombinedVsLT(
        channels,
        "curvature",
        Form(
            "d^{2}#DeltaT/dE^{2} Slope-LT at E=%.0f ADC [ps/ADC^{2}]",
            pivotEnergy
        ),
        Form(
            "d^{2}#DeltaT/dE^{2} combined at E=%.0f ADC [ps/ADC^{2}]",
            pivotEnergy
        ),
        "curvature_combined_vs_slopeLT",
        outputDir
    );

    // ------------------------------------------------------------------------
    // Cleanup
    // ------------------------------------------------------------------------

    awcFile->Close();
    combinedFile->Close();

    delete awcFile;
    delete combinedFile;

    std::cout
        << "\n============================================================\n"
        << "Invariant Combined vs Slope-LT comparison completed\n"
        << "  valid channels = "
        << channels.size()
        << "\n  pivot energy   = "
        << pivotEnergy
        << " ADC"
        << "\n  walk interval  = ["
        << energyLow
        << ", "
        << energyHigh
        << "] ADC"
        << "\n  TSV            = "
        << tsvName
        << "\n  plots          = "
        << outputDir
        << "\n============================================================"
        << std::endl;
}

