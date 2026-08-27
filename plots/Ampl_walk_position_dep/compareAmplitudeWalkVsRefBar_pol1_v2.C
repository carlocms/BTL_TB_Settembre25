#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TString.h>
#include <TStyle.h>
#include <TGraph.h>
#include <TLine.h>
#include <TH1F.h>
#include <iostream>
#include <vector>
#include <TLatex.h>
#include <TROOT.h>
#include <TGraphErrors.h>
#include <TPaveText.h>
#include <cmath>

#include "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/interface/SetTDRStyle.h"

//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
// Instruction to run:
// -- gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");
// -- .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc
// -- .L compareAmplitudeWalkVsRefBar_pol1_v2.C
// -- compareAmplitudeWalkVsRefBar_pol1_v2()
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


void compareAmplitudeWalkVsRefBar()
{
  
  setTDRStyle();
  gROOT->ForceStyle();
  gStyle->SetOptStat(0);

  //---------------------------------------
  // SETTINGS
  //---------------------------------------
  const int th = 10;
  const int bar_min = 2;
  const int bar_max = 3;

  double xMin = 200.;
  double xMax = 800.;

  double yMin = 0.;
  double yMax = 3500.;

  TString outDir = "./AmplitudeWalkComparison/";

  // -- Ref Bars
  std::vector<int> refBars = {3,4,5,6,8,9,10,11,12};
  
  // -- Loop over the root files
  std::vector<TFile*> files;
  for(auto refBar : refBars){

    TString fileName = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/""PKU_AA_83/refCharacterization/RefBar%02d/""moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_pol1_small.root",refBar);

    TFile* file = TFile::Open(fileName);

    if(!file || file->IsZombie()){
      
      std::cout << "Cannot open " << fileName << std::endl;
      continue;
    }

    files.push_back(file);
  }

  // -- Colors
  std::vector<int> colors = {kBlack, kRed+1, kBlue+1, kGreen+2, kMagenta+1,kOrange+7, kCyan+2, kViolet+2, kGray+2, kPink+6,kAzure+1, kYellow+2};


  // -- LOOP DUT BARS
  for(int bar=bar_min; bar<bar_max; ++bar)
  {
    for(int side=0; side<2; ++side)
    {
      TString LR = (side==0) ? "L" : "R";

      // -- Data
      std::vector<double> slopes;
      std::vector<int> usedRef;
      std::vector<double> slopeErrs;

      TCanvas* c = new TCanvas(Form("c_%s_bar%02d",LR.Data(),bar),"",1100,850);
      TPad* pad1 = new TPad("pad1","pad1",0,0.30,1,0.98);
      TPad* pad2 = new TPad("pad2","pad2",0,0,1,0.30);

      pad1->SetBottomMargin(0.08);
      pad2->SetTopMargin(0.06);
      pad2->SetBottomMargin(0.35);
      pad1->SetLeftMargin(0.14);
      pad2->SetLeftMargin(0.14);
      pad1->SetRightMargin(0.04);
      pad2->SetRightMargin(0.04);

      pad1->Draw();
      pad2->Draw();

      TLegend* leg = new TLegend(0.6,0.5,0.9,0.83);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextFont(42);
      leg->SetTextSize(0.03);

      bool first = true;

     
      // -- LOOP OVER REFBARS
      for(unsigned int iFile=0; iFile<files.size(); ++iFile)
      {
        int refBar = refBars[iFile];

        TString walkName = Form((LR=="L") ? "f_p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov3.00_th%02d_energyBin01" :"f_p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov3.00_th%02d_energyBin01",bar, th);

        TF1* fWalk = (TF1*)files[iFile]->Get(walkName);
        if(!fWalk) continue;

        TF1* fClone = (TF1*)fWalk->Clone(Form("%s_refBar%02d",walkName.Data(),refBar));
        fClone->SetLineColor(colors[iFile % colors.size()]);
        fClone->SetLineWidth(2);

        // -- DRAW PAD1
        pad1->cd();
        pad1->SetGrid();

        if(first)
        {
          TH1F* frame = pad1->DrawFrame(xMin,yMin,xMax,yMax);
          frame->SetTitle(";Energy [ADC];#Delta t correction [ps]");
	  first = false;
	       
	  frame->GetXaxis()->SetLabelSize(0.04);
          frame->GetYaxis()->SetLabelSize(0.04);
          frame->GetXaxis()->SetTitleSize(0.04);
          frame->GetYaxis()->SetTitleSize(0.04);
        }

        fClone->Draw("L SAME");

	double slope_leg = fClone->GetParameter(1);
	//double slope_err = fClone->GetParError(1);
	//leg->AddEntry(fClone,Form("Ref %02d : %.3f #pm %.3f", refBar, slope_leg, slope_err),"l");
        leg->AddEntry(fClone,Form("Ref %02d (%.2f)", refBar, slope_leg),"l");
        slopes.push_back(fWalk->GetParameter(1));
	slopeErrs.push_back(fWalk->GetParError(1));
        usedRef.push_back(refBar);
      }

      pad1->cd();
      leg->Draw();

      TLatex latex;
      latex.SetNDC();

      latex.SetTextFont(61);
      latex.SetTextSize(0.05);
      latex.DrawLatex(0.15,0.95,"CMS");

      latex.SetTextFont(52);
      latex.SetTextSize(0.038);
      latex.DrawLatex(0.23,0.95,"Preliminary");

      latex.SetTextFont(42);
      latex.SetTextSize(0.038);
      latex.DrawLatex(0.80,0.95,"BTL Test Beam");

      latex.SetTextFont(42);
      latex.SetTextSize(0.032);
      latex.SetTextAlign(31);
      latex.DrawLatex(0.8,0.88,Form("DUT Bar %02d | Side %s | V_{OV}=3.0 V | th=%d",bar, LR.Data(), th));
      
      // -- Draw PAD 2

      //Mean RMS calculation:
      double meanSlope = 0.;
      for(auto s : slopes) meanSlope += s;
      meanSlope /= slopes.size();

      double rmsSlope = 0.;
      for(auto s : slopes) rmsSlope += (s-meanSlope)*(s-meanSlope);
      
      rmsSlope = sqrt(rmsSlope/slopes.size());

      pad2->cd();
      pad2->SetGrid();

      int n = slopes.size();

      TGraphErrors* gr = new TGraphErrors(n);

      for(int i=0;i<n;i++)
      {
        gr->SetPoint(i, usedRef[i], slopes[i]);
	gr->SetPointError(i, 0., slopeErrs[i]);
      }

      double yLow  = meanSlope - 5.*rmsSlope;
      double yHigh = meanSlope + 5.*rmsSlope;
      gr->SetMinimum(yLow);
      gr->SetMaximum(yHigh);

      gr->SetMarkerStyle(20);
      gr->SetMarkerSize(1.2);
      gr->SetLineWidth(2);

      TH1F* frame2 = pad2->DrawFrame(2.5, yLow, 12.5, yHigh);
      frame2->SetTitle(";Selected Ref Bar;Slope p_{1}");
      frame2->GetXaxis()->SetNdivisions(10,0,0,false);

      frame2->GetXaxis()->SetLabelSize(0.09);
      frame2->GetYaxis()->SetLabelSize(0.08);
      frame2->GetXaxis()->SetTitleSize(0.10);
      frame2->GetYaxis()->SetTitleSize(0.08);
      frame2->GetYaxis()->SetTitleOffset(0.6);
      frame2->GetXaxis()->CenterTitle();
      frame2->GetYaxis()->CenterTitle();


      //gr->GetYaxis()->SetTitle("Slope (p_{1})");
      //gr->GetXaxis()->SetTitle("Selected Ref Bar");
      //gr->GetXaxis()->SetLabelSize(0.08);
      //gr->GetYaxis()->SetLabelSize(0.08);
      //gr->GetXaxis()->SetTitleSize(0.08);
      //gr->GetYaxis()->SetTitleSize(0.08);
      //gr->GetYaxis()->SetTitleOffset(0.6);
      gr->Draw("APL");
      //gr->GetXaxis()->CenterTitle();
      //gr->GetYaxis()->CenterTitle();
      //gr->GetXaxis()->SetLimits(2.0,13.0);
      //gr->GetXaxis()->SetNdivisions(10,0,0,false);

      TPaveText* stats = new TPaveText(0.65,0.72,0.90,0.90,"NDC");
      stats->SetFillStyle(0);
      stats->SetBorderSize(1);
      stats->SetTextFont(42);
      stats->SetTextSize(0.06);

      stats->AddText(Form("Mean = %.3f", meanSlope));
      stats->AddText(Form("RMS = %.3f", rmsSlope));
      stats->Draw();
      
      // -- SAVE
      //c->SaveAs(outDir + Form("combined_%s_bar%02d.png",LR.Data(),bar));
      c->SaveAs(outDir + Form("combined_%s_bar%02d.pdf",LR.Data(),bar));
    }
  }

  for(auto f:files) f->Close();
}
