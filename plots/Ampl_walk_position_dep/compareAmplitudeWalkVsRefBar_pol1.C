#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TString.h>
#include <TStyle.h>
#include <TGraph.h>
#include <iostream>
#include <vector>

void compareAmplitudeWalkVsRefBar()
{
  gStyle->SetOptStat(0);

  //---------------------------------------
  // Settings
  //---------------------------------------

  const int th = 10;
  const int bar_min = 6;
  const int bar_max = 9;

  double xMin = 200.;
  double xMax = 800.;

  double yMin = 0.;
  double yMax = 3500.;

  TString outDir = "./AmplitudeWalkComparison/";

  //---------------------------------------
  // Ref bars
  //---------------------------------------

  std::vector<int> refBars =
  {
    2,3,4,5,6,8,9,10,11,12
  };

  std::vector<TFile*> files;

  for(auto refBar : refBars)
  {
    TString fileName = Form(
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
      "PKU_AA_83/refCharacterization/RefBar%02d/"
      "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C_pol1.root",
      refBar
    );

    TFile* file = TFile::Open(fileName);

    if(!file || file->IsZombie())
    {
      std::cout << "Cannot open " << fileName << std::endl;
      continue;
    }

    files.push_back(file);
  }

  int colors[20] =
  {
    kBlack,kRed+1,kBlue+1,kGreen+2,kMagenta+1,
    kOrange+7,kCyan+2,kViolet+2,kGray+2,kPink+6,
    kAzure+1,kYellow+2,kRed-7,kBlue-7,kGreen-7,
    kMagenta-7,kOrange-3,kCyan-3,kViolet-3,kGray+1
  };

  //---------------------------------------
  // LOOP DUT bars
  //---------------------------------------

  for(int bar=bar_min; bar<bar_max; ++bar)
  {
    for(int side=0; side<2; ++side)
    {
      TString LR = (side==0) ? "L" : "R";

      //---------------------------------------
      // slope storage
      //---------------------------------------
      std::vector<double> slopes;
      std::vector<int> usedRef;

      TCanvas* c = new TCanvas(
        Form("c_%s_bar%02d",LR.Data(),bar),
        "",
        900,700
      );

      TLegend* leg = new TLegend(0.55,0.60,0.90,0.88);
      leg->SetBorderSize(0);

      bool first = true;

      for(unsigned int iFile=0; iFile<files.size(); ++iFile)
      {
        int refBar = refBars[iFile];

        TString walkName = Form(
          (LR=="L") ?
          "f_p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov3.00_th%02d_energyBin01" :
          "f_p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov3.00_th%02d_energyBin01",
          bar, th
        );

        TF1* fWalk = (TF1*)files[iFile]->Get(walkName);
        if(!fWalk) continue;

        //---------------------------------------
        // PLOT walk
        //---------------------------------------

        TF1* fClone = (TF1*)fWalk->Clone(
          Form("%s_refBar%02d",walkName.Data(),refBar)
        );

        fClone->SetLineColor(colors[iFile]);
        fClone->SetLineWidth(3);

        if(first)
        {
          TH1F* frame = c->DrawFrame(xMin,yMin,xMax,yMax);
          frame->SetTitle(
            Form("DUT bar %02d %s;Energy;#Delta t",bar,LR.Data())
          );
          first = false;
        }

        fClone->Draw("L SAME");
        leg->AddEntry(fClone,Form("RefBar%02d",refBar),"l");

        //---------------------------------------
        // STORE slope
        //---------------------------------------
        double p1 = fWalk->GetParameter(1);

        slopes.push_back(p1);
        usedRef.push_back(refBar);
      }

      leg->Draw();
      c->SaveAs(outDir + Form("walk_%s_bar%02d.png",LR.Data(),bar));

      //---------------------------------------
      // SLOPE vs RefBar plot
      //---------------------------------------

      TCanvas* c2 = new TCanvas(
        Form("c_slope_%s_bar%02d",LR.Data(),bar),
        "",
        700,500
      );

      int n = slopes.size();

      TGraph* gr = new TGraph(n);

      for(int i=0;i<n;++i)
      {
        gr->SetPoint(i, usedRef[i], slopes[i]);
      }

      gr->SetTitle(
        Form("Slope (p1) vs RefBar - DUT %02d %s;RefBar;slope p1",bar,LR.Data())
      );

      gr->SetMarkerStyle(20);
      gr->SetMarkerSize(1.2);
      gr->SetLineWidth(2);

      gr->Draw("APL");

      c2->SaveAs(outDir + Form("slope_%s_bar%02d.png",LR.Data(),bar));
    }
  }

  for(auto f:files) f->Close();
}
