#include <TFile.h>
#include <TH2.h>
#include <TProfile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TPaletteAxis.h>
#include <iostream>
#include <string>
#include <algorithm>
#include <cmath>

void plotWhite4Par_ProfileOverlay(
    const std::string& inputFileName,
    const std::string& outputDir = "./White4Par_ProfileOverlay",
    int ith2 = 32,
    double Vov = 3.00,
    int energyBin = 1,
    int firstBar = 3,
    int lastBar = 12
)
{
    TFile* inputFile = TFile::Open(inputFileName.c_str(),"READ");

    if(!inputFile || inputFile->IsZombie())
    {
        std::cerr << "[ERROR] Cannot open input file: " << inputFileName << std::endl;
        return;
    }

    gSystem->mkdir(outputDir.c_str(),kTRUE);

    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetPadRightMargin(0.14);

    for(int bar = firstBar; bar <= lastBar; ++bar)
    {
        for(const std::string side : {"L","R"})
        {
            const std::string label = Form("bar%02d_Vov%.2f_th%02d_energyBin%02d",bar,Vov,ith2,energyBin);

            const std::string h2Name =
                (side == "L")
                ? Form("h2_deltaT_tL_tAveRefCor_vs_eL_%s",label.c_str())
                : Form("h2_deltaT_tR_tAveRefCor_vs_eR_%s",label.c_str());

            const std::string p1Name =
                (side == "L")
                ? Form("p1_deltaT_tL_tAveRefCor_vs_eL_%s",label.c_str())
                : Form("p1_deltaT_tR_tAveRefCor_vs_eR_%s",label.c_str());

            const std::string fitName = Form("f_white4Par_%s",p1Name.c_str());

            TH2* h2 = dynamic_cast<TH2*>(inputFile->Get(h2Name.c_str()));
            TProfile* prof = dynamic_cast<TProfile*>(inputFile->Get(p1Name.c_str()));
            TF1* fit = dynamic_cast<TF1*>(inputFile->Get(fitName.c_str()));

            if(!fit && prof && prof->GetListOfFunctions())
                fit = dynamic_cast<TF1*>(prof->GetListOfFunctions()->FindObject(fitName.c_str()));

            if(!h2 || !prof)
            {
                std::cerr << "[MISSING] bar " << bar << " " << side
                          << " : TH2 = " << (h2 ? "OK" : "NO")
                          << ", TProfile = " << (prof ? "OK" : "NO")
                          << std::endl;
                continue;
            }

            if(!fit)
            {
                std::cerr << "[MISSING FIT] bar " << bar << " " << side
                          << " : " << fitName << std::endl;
                continue;
            }

            const std::string canvasName = Form("c_white4Par_overlay_bar%02d_%s_th%02d",bar,side.c_str(),ith2);
            TCanvas* c = new TCanvas(canvasName.c_str(),canvasName.c_str(),1150,750);

            c->SetGridx();
            c->SetGridy();

            const double meanY = h2->GetMean(2);
            const double rmsY = h2->GetRMS(2);

            if(std::isfinite(meanY) && std::isfinite(rmsY) && rmsY > 0.)
                h2->GetYaxis()->SetRangeUser(meanY-5.*rmsY,meanY+5.*rmsY);

            h2->SetTitle("");
            h2->GetXaxis()->SetTitle(prof->GetXaxis()->GetTitle());
            h2->GetYaxis()->SetTitle(prof->GetYaxis()->GetTitle());

            h2->GetXaxis()->SetTitleSize(0.050);
            h2->GetYaxis()->SetTitleSize(0.050);
            h2->GetXaxis()->SetLabelSize(0.042);
            h2->GetYaxis()->SetLabelSize(0.042);
            h2->GetYaxis()->SetTitleOffset(1.15);

            h2->Draw("COLZ");

            prof->SetMarkerStyle(20);
            prof->SetMarkerSize(0.85);
            prof->SetMarkerColor(kBlack);
            prof->SetLineColor(kBlack);
            prof->Draw("E1 SAME");

            fit->SetLineColor(kRed+1);
            fit->SetLineWidth(3);
            fit->Draw("SAME");

            c->Modified();
            c->Update();

            TPaletteAxis* palette = dynamic_cast<TPaletteAxis*>(h2->GetListOfFunctions()->FindObject("palette"));

            if(palette)
            {
                palette->SetX1NDC(0.90);
                palette->SetX2NDC(0.93);
            }

            const double q0 = fit->GetParameter(0);
            const double q1 = fit->GetParameter(1);
            const double a = fit->GetParameter(2);
            const double b = fit->GetParameter(3);

            const double q0Err = fit->GetParError(0);
            const double q1Err = fit->GetParError(1);
            const double aErr = fit->GetParError(2);
            const double bErr = fit->GetParError(3);

            const double chi2 = fit->GetChisquare();
            const int ndf = fit->GetNDF();
            const double chi2ndf = (ndf > 0) ? chi2/static_cast<double>(ndf) : 0.;

            TLegend* leg = new TLegend(0.16,0.57,0.52,0.88);
            leg->SetBorderSize(1);
            leg->SetFillColor(kWhite);
            leg->SetFillStyle(1001);
            leg->SetTextFont(42);
            leg->SetTextSize(0.028);

            leg->SetHeader(Form("Bar %02d %s, i_{th2} = %d DAC",bar,side.c_str(),ith2),"C");
            leg->AddEntry(prof,"TProfile","pe");
            leg->AddEntry(fit,"q_{0} + q_{1}/(a+bE)","l");
            leg->AddEntry((TObject*)0,Form("q_{0} = %.4g #pm %.2g ps",q0,q0Err),"");
            leg->AddEntry((TObject*)0,Form("q_{1} = %.4g #pm %.2g",q1,q1Err),"");
            leg->AddEntry((TObject*)0,Form("a = %.4g #pm %.2g",a,aErr),"");
            leg->AddEntry((TObject*)0,Form("b = %.4g #pm %.2g",b,bErr),"");
            leg->AddEntry((TObject*)0,Form("#chi^{2}/ndf = %.2f/%d = %.2f",chi2,ndf,chi2ndf),"");
            leg->Draw();

            c->Modified();
            c->Update();

            c->SaveAs(Form("%s/%s.png",outputDir.c_str(),canvasName.c_str()));
            c->SaveAs(Form("%s/%s.pdf",outputDir.c_str(),canvasName.c_str()));

            std::cout << "[SAVED] bar " << bar << " " << side
                      << " : q0 = " << q0 << " +/- " << q0Err
                      << ", q1 = " << q1 << " +/- " << q1Err
                      << ", a = " << a << " +/- " << aErr
                      << ", b = " << b << " +/- " << bErr
                      << ", chi2/ndf = " << chi2ndf
                      << std::endl;

            delete leg;
            delete c;
        }
    }

    inputFile->Close();
    delete inputFile;
}

