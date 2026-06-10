#include <TFile.h>
#include <TKey.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TH1F.h>
#include <TString.h>
#include <TStyle.h>
//#include "macros/CMS_lumi.h"

#include <vector>
#include <map>
#include <regex>
#include <iostream>

void DrawAmplitudeWalkComparison(
    std::string fileName,
    int threshold = 32,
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

    std::vector<TF1*> funcsLeft;
    std::vector<TF1*> funcsRight;
    std::vector<int>  barsLeft;
    std::vector<int>  barsRight;
    double vov = -1;

    TIter next(file->GetListOfKeys());
    TKey* key;

    while((key=(TKey*)next()))
    {
        if(std::string(key->GetClassName())!="TF1")
            continue;

        TString name = key->GetName();

        //--------------------------------------------------
        // Threshold selection
        //--------------------------------------------------
        TString thTag = Form("th%02d",threshold);
        if(!name.Contains(thTag))
            continue;

        //--------------------------------------------------
        // Energy bin selection
        //--------------------------------------------------
        TString eTag = Form("energyBin%02d",energyBin);
        if(!name.Contains(eTag))
            continue;

        //--------------------------------------------------
        // Read function
        //--------------------------------------------------
        if (key->GetCycle() != 2) continue;
	TF1* f = (TF1*)file->Get(name);
        if(!f) continue;

        //--------------------------------------------------
        // Extract bar number
        //--------------------------------------------------
        std::regex re("bar([0-9]+)");
        std::smatch match; 

        std::string sname = name.Data();
        int bar = -1;

        if(std::regex_search(sname,match,re))
            bar = atoi(match[1].str().c_str());

        //--------------------------------------------------
        // Extract Vov value
        //--------------------------------------------------
        std::regex reVov("Vov([0-9]+\\.[0-9]+)");
        std::smatch matchVov;
        if(std::regex_search(sname, matchVov, reVov)) vov = atof(matchVov[1].str().c_str());

        //--------------------------------------------------
        // Separate Left / Right
        //--------------------------------------------------
        if(name.Contains("tLRef"))
        {
            funcsLeft.push_back((TF1*)f->Clone());
            barsLeft.push_back(bar);
        }

        if(name.Contains("tRRef"))
        {
            funcsRight.push_back((TF1*)f->Clone());
            barsRight.push_back(bar);
        }
    }

    //----------------------------------------------------------
    // LEFT SIDE
    //----------------------------------------------------------
    {
        TCanvas* c =new TCanvas("cLeft","Amplitude Walk Left",1200,900);
        TH1F* frame = c->DrawFrame(0,-2300.,1024,-1000.);
        
	c->SetGridx();
        c->SetGridy();
        c->SetTickx(1);
        c->SetTicky(1);

 	//frame->SetTitle(Form("Amplitude Walk Correction - Left side (th=%d)",threshold));
        frame->GetXaxis()->SetTitle("Energy^{REF}_{Ch L}");
        frame->GetYaxis()->SetTitle("Amplitude Walk correction function [ps]");
 
        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(62);
        latex.SetTextSize(0.028);
        latex.SetTextAlign(13);
        latex.DrawLatex(0.35,0.88,
        Form("Side L | V_{ov} = %.2f V | Th = %d DAC", vov, threshold));

        TLegend* leg_L = new TLegend(0.75,0.15,0.85,0.80);
        leg_L->SetBorderSize(1);
        leg_L->SetLineWidth(1);        // bordo sottile
        leg_L->SetFillColor(kWhite);   // sfondo bianco
        leg_L->SetFillStyle(1001);
        leg_L->SetTextSize(0.028);
        leg_L->SetTextFont(42);

        for(unsigned int i=0;i<funcsLeft.size();++i)
        {
            int color = 1 + (i%9);
            funcsLeft[i]->SetLineColor(color);
            funcsLeft[i]->SetLineWidth(2);
            funcsLeft[i]->Draw("same");
            leg_L->AddEntry(funcsLeft[i],Form("Bar %d",barsLeft[i]),"l");
        }
        leg_L->Draw();

//	    CMS_lumi(c,0,11);
//            c->Modified();
//            c->Update();

        c->SaveAs(Form("AmplitudeWalkComparison_Left_th%02d.pdf",threshold));
    }

    //----------------------------------------------------------
    // RIGHT SIDE
    //----------------------------------------------------------
    {
        TCanvas* c_R = new TCanvas("cRight","Amplitude Walk Right",1200,900);
        TH1F* frame = c_R->DrawFrame(0,-2500.,1024,-500.);
 
 	c_R->SetGridx();
        c_R->SetGridy();
        c_R->SetTickx(1);
        c_R->SetTicky(1);
        
	frame->SetTitle(Form("Amplitude Walk Correction - Right side (th=%d)",threshold));
        frame->GetXaxis()->SetTitle("Energy");
        frame->GetYaxis()->SetTitle("Time correction [ns]");

        TLatex latex;
        latex.SetNDC();
        latex.SetTextFont(62);
        latex.SetTextSize(0.028);
        latex.SetTextAlign(13);
        latex.DrawLatex(0.35,0.88,
        Form("Side R | V_{ov} = %.2f V | Th = %d DAC", vov, threshold));

        TLegend* leg_R = new TLegend(0.75,0.15,0.85,0.80);
        leg_R->SetBorderSize(1);
        leg_R->SetLineWidth(1);        // bordo sottile
        leg_R->SetFillColor(kWhite);   // sfondo bianco
        leg_R->SetFillStyle(1001);
        leg_R->SetTextSize(0.028);
        leg_R->SetTextFont(42);


        for(unsigned int i=0;i<funcsRight.size();++i)
        {
            int color = 1 + (i%9);
            funcsRight[i]->SetLineColor(color);
            funcsRight[i]->SetLineWidth(2);
            funcsRight[i]->Draw("same");
            leg_R->AddEntry(funcsRight[i],Form("Bar %d",barsRight[i]),"l");
        }
        leg_R->Draw();
        c_R->SaveAs(Form("AmplitudeWalkComparison_Right_th%02d.pdf",threshold));
    }

    file->Close();
}
