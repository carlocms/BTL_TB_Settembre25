#include <TFile.h>
#include <TKey.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TStyle.h>

#include <regex>
#include <vector>
#include <map>
#include <set>
#include <iostream>

void DrawAmplitudeWalkComparisonShifted(
    std::string fileName,
    int threshold = 10,
    int energyBin = 1
)
{
    gStyle->SetOptStat(0);

    TFile* file = TFile::Open(fileName.c_str());

    if(!file || file->IsZombie())
    {
        std::cout << "Cannot open file" << std::endl;
        return;
    }

    //---------------------------------------------------
    // store AW functions
    //---------------------------------------------------

    std::vector<TF1*> funcsLeft;
    std::vector<TF1*> funcsRight;

    std::vector<int> barsLeft;
    std::vector<int> barsRight;

    double vov = -1;

    //---------------------------------------------------
    // loop on keys
    //---------------------------------------------------

    TIter next(file->GetListOfKeys());
    TKey* key;

    while((key=(TKey*)next()))
    {
        if(std::string(key->GetClassName())!="TF1")
            continue;

        TString name = key->GetName();

        //------------------------------------------------
        // keep only amplitude walk functions
        //------------------------------------------------

        if(!name.BeginsWith("f_p1_deltaT"))
            continue;

        TString thTag = Form("th%02d",threshold);
        TString eTag  = Form("energyBin%02d",energyBin);

        if(!name.Contains(thTag)) continue;
        if(!name.Contains(eTag)) continue;

        //------------------------------------------------
        // extract Vov once
        //------------------------------------------------

        if(vov<0)
        {
            std::regex reVov("Vov([0-9]+\\.[0-9]+)");
            std::smatch m;

            std::string s=name.Data();

            if(std::regex_search(s,m,reVov))
                vov = atof(m[1].str().c_str());
        }

        //------------------------------------------------
        // extract bar
        //------------------------------------------------

        std::regex reBar("bar([0-9]+)");
        std::smatch mBar;

        std::string s=name.Data();

        int bar=-1;

        if(std::regex_search(s,mBar,reBar))
            bar=atoi(mBar[1].str().c_str());

        //------------------------------------------------
        // find corresponding gaussian
        //------------------------------------------------

        TString gausName;

        if(name.Contains("tLRef"))
        {
            gausName =
            Form(
             "f_h1_deltaT_Raw_L_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
             bar,vov,threshold,energyBin
            );
        }

        if(name.Contains("tRRef"))
        {
            gausName =
            Form(
             "f_h1_deltaT_Raw_R_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",
             bar,vov,threshold,energyBin
            );
        }

        TF1* fGaus=(TF1*)file->Get(gausName);

        if(!fGaus)
        {
            std::cout
            << "Missing gaussian: "
            << gausName
            << std::endl;

            continue;
        }

        double mean = fGaus->GetParameter(1);

        //------------------------------------------------
        // clone AW function
        //------------------------------------------------

        TF1* fAW=(TF1*)file->Get(name);

        if(!fAW) continue;

        TF1* shifted=(TF1*)fAW->Clone(
            Form("%s_shifted",fAW->GetName())
        );

        //------------------------------------------------
        // subtract offset
        //------------------------------------------------

        shifted->SetParameter(
            0,
            shifted->GetParameter(0)-mean
        );

        //------------------------------------------------
        // store
        //------------------------------------------------

        if(name.Contains("tLRef"))
        {
            funcsLeft.push_back(shifted);
            barsLeft.push_back(bar);
        }

        if(name.Contains("tRRef"))
        {
            funcsRight.push_back(shifted);
            barsRight.push_back(bar);
        }
    }

    //---------------------------------------------------
    // LEFT
    //---------------------------------------------------

    TCanvas* cL =
        new TCanvas("cL","Shifted Left",1200,900);

    cL->SetGridx();
    cL->SetGridy();
    cL->SetTickx();
    cL->SetTicky();

    TH1F* frameL =
        cL->DrawFrame(0,-500.,1024,500.);

    frameL->SetTitle("");
    frameL->GetXaxis()->SetTitle("Energy");
    frameL->GetYaxis()->SetTitle("Amplitude walk - #mu_{#DeltaT} [ps]");

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(62);
    latex.SetTextSize(0.03);

    latex.DrawLatex(
        0.62,
        0.92,
        Form("Side L | V_{ov}=%.2f V | Th=%d DAC",vov,threshold)
    );

    TLegend* legL =
        new TLegend(0.72,0.15,0.92,0.85);

    legL->SetBorderSize(1);
    legL->SetFillColor(kWhite);
    legL->SetFillStyle(1001);

    for(unsigned int i=0;i<funcsLeft.size();++i)
    {
        int color=1+i%9;

        funcsLeft[i]->SetLineColor(color);
        funcsLeft[i]->SetLineWidth(2);
        funcsLeft[i]->Draw("same");

        legL->AddEntry(
            funcsLeft[i],
            Form("Bar %d",barsLeft[i]),
            "l"
        );
    }

    legL->Draw();

    //---------------------------------------------------
    // RIGHT
    //---------------------------------------------------

    TCanvas* cR =
        new TCanvas("cR","Shifted Right",1200,900);

    cR->SetGridx();
    cR->SetGridy();
    cR->SetTickx();
    cR->SetTicky();

    TH1F* frameR =
        cR->DrawFrame(0,-500.,1024,500.);

    frameR->SetTitle("");
    frameR->GetXaxis()->SetTitle("Energy");
    frameR->GetYaxis()->SetTitle("Amplitude walk - #mu_{#DeltaT} [ps]");

    latex.DrawLatex(
        0.62,
        0.92,
        Form("Side R | V_{ov}=%.2f V | Th=%d DAC",vov,threshold)
    );

    TLegend* legR =
        new TLegend(0.72,0.15,0.92,0.85);

    legR->SetBorderSize(1);
    legR->SetFillColor(kWhite);
    legR->SetFillStyle(1001);

    for(unsigned int i=0;i<funcsRight.size();++i)
    {
        int color=1+i%9;

        funcsRight[i]->SetLineColor(color);
        funcsRight[i]->SetLineWidth(2);
        funcsRight[i]->Draw("same");

        legR->AddEntry(
            funcsRight[i],
            Form("Bar %d",barsRight[i]),
            "l"
        );
    }

    legR->Draw();

    //---------------------------------------------------

    cL->SaveAs(
      Form("AmplitudeWalkShifted_Left_th%02d.pdf",
      threshold));

    cR->SaveAs(
      Form("AmplitudeWalkShifted_Right_th%02d.pdf",
      threshold));

    file->Close();
}
