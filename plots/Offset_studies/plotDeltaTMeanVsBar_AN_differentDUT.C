// DN-26-014: channel-to-channel timing biases for different DUT modules.
// Place this file in Lab5015Analysis/plots/Offset_studies/.
// In a fresh ROOT session from the repository root:
//   gInterpreter->AddIncludePath(gSystem->WorkingDirectory());
//   .L src/SetTDRStyle.cc
//   .x plots/Offset_studies/plotDeltaTMeanVsBar_AN.C
// No fit is performed and the input ROOT file is opened READ-only.

#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TAxis.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TString.h>
#include <TColor.h>
#include <TSystem.h>

#include "../../interface/SetTDRStyle.h"
#include "../../macros/CMS_lumi.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>

namespace time_offset_an {
constexpr int nBars = 16;
struct Channel {
    double mean = 0., meanError = 0., sigma = 0., sigmaError = 0.;
    double chi2 = 0.;
    int ndf = 0;
};
using Side = std::array<Channel, nBars>;
struct Summary {
    double mean = 0., rms = 0., min = 0., max = 0.;
    int minBar = 0, maxBar = 0;
};

Summary summarize(const Side& channels)
{
    Summary s;
    s.min = s.max = channels[0].mean;
    for (int bar = 0; bar < nBars; ++bar) {
        const double m = channels[bar].mean;
        s.mean += m;
        if (m < s.min) { s.min = m; s.minBar = bar; }
        if (m > s.max) { s.max = m; s.maxBar = bar; }
    }
    s.mean /= nBars;
    for (const auto& ch : channels)
        s.rms += (ch.mean - s.mean)*(ch.mean - s.mean);
    s.rms = std::sqrt(s.rms/nBars); // population spread, as in the AN
    return s;
}

bool readChannel(TFile& file, int bar, char side, int th,
                 double vov, int energyBin, Channel& ch)
{
    const TString key = TString::Format(
        "f_h1_deltaT_t%c_tAveRefCor_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
        side, bar, vov, th, energyBin);
    TF1* fit = nullptr;
    file.GetObject(key.Data(), fit);
    if (!fit || fit->GetNpar() != 3) {
        std::cerr << "[ERROR] Missing or incompatible fit: " << key << '\n';
        return false;
    }
    ch.mean       = fit->GetParameter(1);
    ch.meanError  = fit->GetParError(1);
    ch.sigma      = fit->GetParameter(2);
    ch.sigmaError = fit->GetParError(2);
    ch.chi2       = fit->GetChisquare();
    ch.ndf        = fit->GetNDF();
    if (!std::isfinite(ch.mean) || !std::isfinite(ch.meanError) ||
        !std::isfinite(ch.sigma) || !std::isfinite(ch.sigmaError) ||
        !std::isfinite(ch.chi2) || ch.meanError <= 0. || ch.sigma <= 0. ||
        ch.sigmaError < 0. || ch.ndf <= 0 || ch.chi2 < 0.) {
        std::cerr << "[ERROR] Invalid fit parameters: " << key << '\n';
        return false;
    }
    return true;
}

void printSummary(std::ostream& out, char side, const Summary& s)
{
    out << side << ": N=" << nBars
        << ", average [ps]=" << s.mean
        << ", RMS [ps]=" << s.rms
        << ", min [ps]=" << s.min << " (bar " << s.minBar << ")"
        << ", max [ps]=" << s.max << " (bar " << s.maxBar << ")"
        << ", peak-to-peak [ps]=" << s.max-s.min << '\n';
}

// Use the repository CMS label implementation. Draw the extra text
// separately to avoid the hard-coded relPosX in older CMS_lumi.h versions.
void drawHeader(TCanvas& c, int th, int refBar, double vov, int energyBin,
                const char* dutLabel, int thresholdDiscriminator)
{
    const TString oldCms = cmsText, oldLumi = lumi_sqrtS;
    const bool oldWrite = writeExtraText;
    const float oldCmsFont = cmsTextFont, oldCmsSize = cmsTextSize;
    const float oldLumiSize = lumiTextSize, oldLumiOffset = lumiTextOffset;
    const float oldRelX = relPosX;
    cmsText = "CMS";
    lumi_sqrtS = "BTL Test Beam";
    cmsTextFont = 61;
    cmsTextSize = 0.72;
    lumiTextSize = 0.50;
    lumiTextOffset = 0.12;
    writeExtraText = false;
    CMS_lumi(&c, 0, 0);

    TLatex latex;
    latex.SetNDC();
    latex.SetTextColor(kBlack);
    latex.SetTextAlign(11);
    latex.SetTextFont(52);
    latex.SetTextSize(0.76*cmsTextSize*c.GetTopMargin());
    const double left = c.GetLeftMargin(), right = c.GetRightMargin();
    const double x = left + 0.12*(1.-left-right);
    const double y = 1.-c.GetTopMargin()+lumiTextOffset*c.GetTopMargin();
    latex.DrawLatex(x, y, "Private Work");

    cmsText = oldCms; lumi_sqrtS = oldLumi;
    writeExtraText = oldWrite;
    cmsTextFont = oldCmsFont; cmsTextSize = oldCmsSize;
    lumiTextSize = oldLumiSize; lumiTextOffset = oldLumiOffset;
    relPosX = oldRelX;

    latex.SetTextAlign(22);
    latex.SetTextFont(62);
    latex.SetTextColor(kRed+1);
    latex.SetTextSize(0.030);
    latex.DrawLatex(0.5*(left+1.-right), 0.86,
        TString::Format("%s | V_{OV} = %.2f V | i_{th%d} = %d DAC | REF bar %d",
                        dutLabel, vov, thresholdDiscriminator, th, refBar));
    if (energyBin != 1) {
        latex.SetTextSize(0.023);
        latex.DrawLatex(0.5*(left+1.-right), 0.825,
                        TString::Format("Energy bin %02d", energyBin));
    }
}
} // namespace time_offset_an

// refBar labels the supplied ROOT file; the fit names do not encode it.
// Verify inputFile really corresponds to refBar before using the plot.
// useSigma=true: vertical bars are Gaussian widths (not mean uncertainties).
// useSigma=false: vertical bars are fit-parameter uncertainties on the means.
// dutLabel, config and thresholdDiscriminator describe the input provenance.
// thresholdDiscriminator: 1 for Input.vth=vth1, 2 for Input.vth=vth2.
// Use distinct output directories for different modules/configurations.
void plotDeltaTMeanVsBar_AN(
    const char* inputFile = "plots/PKU_AA_83/refCharacterization/Offset_studies/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
    int threshold = 12, int refBar = 7,
    const char* outDir = "plots/Offset_studies/AN_time_calib",
    bool useSigma = true, double vov = 3.0, int energyBin = 1,
    const char* dutLabel = "PKU AA (FE4587)", int config = 83,
    int thresholdDiscriminator = 2)
{
    using namespace time_offset_an;
    if (!inputFile || !*inputFile || !outDir || !*outDir ||
        threshold < 0 || refBar < 0 || refBar >= nBars ||
        !std::isfinite(vov) || vov <= 0. || energyBin < 1 ||
        !dutLabel || !*dutLabel || config < 0 ||
        (thresholdDiscriminator != 1 && thresholdDiscriminator != 2)) {
        std::cerr << "[ERROR] Invalid arguments\n";
        return;
    }
    std::unique_ptr<TFile> file(TFile::Open(inputFile, "READ"));
    if (!file || file->IsZombie()) {
        std::cerr << "[ERROR] Cannot open " << inputFile << '\n';
        return;
    }
    std::cout << "[INFO] Input: " << inputFile << "\n[INFO] REF bar label: "
              << refBar << " (must match input provenance)\n"
              << "[INFO] DUT: " << dutLabel << ", config " << config
              << " | i_th" << thresholdDiscriminator << " = " << threshold
              << " DAC (must match Input.vth and Cuts.selectedVth)\n";
    Side left{}, right{};
    bool complete = true;
    for (int bar = 0; bar < nBars; ++bar) {
        if (!readChannel(*file, bar, 'L', threshold, vov, energyBin, left[bar])) complete = false;
        if (!readChannel(*file, bar, 'R', threshold, vov, energyBin, right[bar])) complete = false;
    }
    file->Close();
    if (!complete) {
        std::cerr << "[ERROR] Expected 32 valid fits. No new plot or summary written.\n";
        return;
    }
    const Summary sL = summarize(left), sR = summarize(right);
    std::cout << std::fixed << std::setprecision(3);
    printSummary(std::cout, 'L', sL);
    printSummary(std::cout, 'R', sR);

    if (gSystem->mkdir(outDir, kTRUE) != 0 && gSystem->AccessPathName(outDir)) {
        std::cerr << "[ERROR] Cannot create " << outDir << '\n';
        return;
    }
    // Preserve the original config-83 filenames; distinguish other scans.
    const TString moduleTag = (config == 83 && thresholdDiscriminator == 2)
        ? TString("") : TString::Format("_config%d_vth%d", config, thresholdDiscriminator);
    const TString stem = TString::Format("%s/deltaT_vs_bar_th_%02d_REF_%d_Vov%.2f_energyBin%02d%s%s",
        outDir, threshold, refBar, vov, energyBin, moduleTag.Data(),
        useSigma ? "" : "_meanErrors");
    std::ofstream csv((stem+".csv").Data());
    std::ofstream summary((stem+"_summary.txt").Data());
    if (!csv || !summary) {
        std::cerr << "[ERROR] Cannot open numerical output files\n";
        return;
    }
    csv << "bar,side,mean_ps,mean_error_ps,sigma_ps,sigma_error_ps,chi2,ndf\n";
    csv << std::setprecision(12);
    for (int bar = 0; bar < nBars; ++bar) {
        for (char side : {'L','R'}) {
            const Channel& ch = side == 'L' ? left[bar] : right[bar];
            csv << bar << ',' << side << ',' << ch.mean << ',' << ch.meanError
                << ',' << ch.sigma << ',' << ch.sigmaError << ',' << ch.chi2
                << ',' << ch.ndf << '\n';
        }
    }
    summary << std::fixed << std::setprecision(6)
            << "Input ROOT file: " << inputFile << '\n'
            << "DUT: " << dutLabel << ", config " << config << '\n'
            << "REF bar (user-supplied): " << refBar << '\n'
            << "Threshold discriminator: T" << thresholdDiscriminator << '\n'
            << "Threshold [DAC]: " << threshold << "\nVov [V]: " << vov
            << "\nEnergy bin: " << energyBin << '\n'
            << "Vertical bars: " << (useSigma ? "Gaussian sigma" : "fit error on mean") << '\n';
    printSummary(summary, 'L', sL);
    printSummary(summary, 'R', sR);
    csv.close(); summary.close();
    if (!csv || !summary) {
        std::cerr << "[ERROR] Writing numerical results failed\n";
        return;
    }

    setTDRStyle();
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetEndErrorSize(3);
    TGraphErrors grL(nBars), grR(nBars);
    grL.SetName("gr_timeOffset_L"); grR.SetName("gr_timeOffset_R");
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (int bar = 0; bar < nBars; ++bar) {
        const auto& l = left[bar]; const auto& r = right[bar];
        const double eL = useSigma ? l.sigma : l.meanError;
        const double eR = useSigma ? r.sigma : r.meanError;
        grL.SetPoint(bar, bar, l.mean); grL.SetPointError(bar, 0., eL);
        grR.SetPoint(bar, bar, r.mean); grR.SetPointError(bar, 0., eR);
        lo = std::min({lo, l.mean-eL, r.mean-eR});
        hi = std::max({hi, l.mean+eL, r.mean+eR});
    }
    grL.SetMarkerStyle(20); grL.SetMarkerSize(1.15);
    grL.SetMarkerColor(kRed+1); grL.SetLineColor(kRed+1); grL.SetLineWidth(2);
    grR.SetMarkerStyle(21); grR.SetMarkerSize(1.10);
    grR.SetMarkerColor(kBlue+1); grR.SetLineColor(kBlue+1); grR.SetLineWidth(2);

    // Reserve space above data for the experimental label and legend.
    const double span = std::max(hi-lo, 100.);
    const double ymin = 100.*std::floor((lo-0.08*span)/100.);
    const double ymax = 100.*std::ceil((hi+0.48*span)/100.);


TH1F frame("h_timeOffset_AN_frame",
           ";DUT bar index;Mean #Delta t [ps]",
           nBars+1, -1., 16.);

frame.SetDirectory(nullptr);
frame.SetStats(false);
frame.SetMinimum(ymin);
frame.SetMaximum(ymax);

// X-axis: integer tick marks
frame.GetXaxis()->SetNdivisions(17, kFALSE);
frame.GetXaxis()->SetLabelSize(0.040);
frame.GetXaxis()->SetTitleSize(0.050);

// Hide the labels at the two frame boundaries (-1 and 16)
frame.GetXaxis()->ChangeLabel(1, -1, 0.);
frame.GetXaxis()->ChangeLabel(-1, -1, 0.);

// Y-axis style
frame.GetYaxis()->SetTitleOffset(1.40);


    TCanvas c("c_timeOffset_AN", "Channel-to-channel time offsets", 1000, 700);
    c.SetLeftMargin(0.16); c.SetRightMargin(0.05);
    c.SetTopMargin(0.08); c.SetBottomMargin(0.13);
    c.SetTicks(1,1); c.SetGridx(false); c.SetGridy(false);
    frame.Draw("AXIS");
    grL.Draw("LP SAME"); grR.Draw("LP SAME");
    const double legendTop = energyBin == 1 ? 0.815 : 0.79;
    TLegend leg(0.19, legendTop-0.105, 0.91, legendTop);
    leg.SetBorderSize(0); leg.SetFillStyle(0);
    leg.SetTextFont(42); leg.SetTextSize(0.031);
    leg.AddEntry(&grL, TString::Format("L channels: #LT#mu#GT = %.1f ps, RMS = %.1f ps", sL.mean,sL.rms), "lep");
    leg.AddEntry(&grR, TString::Format("R channels: #LT#mu#GT = %.1f ps, RMS = %.1f ps", sR.mean,sR.rms), "lep");
    leg.Draw();
    drawHeader(c, threshold, refBar, vov, energyBin, dutLabel, thresholdDiscriminator);
    c.Modified(); c.Update();
    c.SaveAs(stem+".pdf");
    c.SaveAs(stem+".png");
    std::cout << "[INFO] Written PDF, PNG, CSV and summary: " << stem << '\n';
}


