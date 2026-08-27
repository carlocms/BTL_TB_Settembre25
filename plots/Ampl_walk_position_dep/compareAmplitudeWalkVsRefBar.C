#include <TFile.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TString.h>
#include <TStyle.h>
#include <iostream>
#include <vector>

void compareAmplitudeWalkVsRefBar()
{
  gStyle->SetOptStat(0);

  //---------------------------------------
  // User settings
  //---------------------------------------

  const int th = 10;

  double xMin = 200.;
  double xMax = 800.;

  double yMin = 0.;
  double yMax = 3500.;

  TString outDir = "./AmplitudeWalkComparison/";

  //---------------------------------------
  // Reference bars
  //---------------------------------------

  std::vector<int> refBars =
  {
    2,
    4,
    8,
    10
    
  };

  //---------------------------------------
  // Input files
  //---------------------------------------

  std::vector<TFile*> files;

  for(auto refBar : refBars)
  {
    TString fileName = Form(
      "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/"
      "PKU_AA_83/refCharacterization/RefBar%02d/"
      "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root",
      refBar
    );

    TFile* file = TFile::Open(fileName);

    if(!file || file->IsZombie())
    {
      std::cout << "Cannot open "
                << fileName
                << std::endl;
      continue;
    }

    files.push_back(file);
  }

  //---------------------------------------
  // Colors
  //---------------------------------------

  int colors[5] =
  {
    kBlack,
    kRed+1,
    kBlue+1,
    kGreen+2,
    kMagenta+1
  };

  //---------------------------------------
  // Loop on DUT bars
  //---------------------------------------

  for(int bar = 0; bar < 16; ++bar)
  {
    for(int side = 0; side < 2; ++side)
    {
      TString LR = (side==0) ? "L" : "R";

      TString canvasName =
        Form("c_%s_bar%02d",LR.Data(),bar);

      TCanvas* c =
        new TCanvas(canvasName,canvasName,900,700);

      TLegend* leg =
        new TLegend(0.60,0.65,0.88,0.88);

      leg->SetBorderSize(0);

      bool first = true;

      for(unsigned int iFile=0; iFile<files.size(); ++iFile)
      {
        int refBar = refBars[iFile];

        TString funcName;

        if(LR=="L")
        {
          funcName = Form(
            "f_p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov3.00_th%02d_energyBin01",
            bar,
            th
          );
        }
        else
        {
          funcName = Form(
            "f_p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov3.00_th%02d_energyBin01",
            bar,
            th
          );
        }

        TF1* f =
          (TF1*)files[iFile]->Get(funcName);

        if(!f)
        {
          std::cout
            << "Missing: "
            << funcName
            << " in RefBar"
            << refBar
            << std::endl;

          continue;
        }

        TF1* fClone =
          (TF1*)f->Clone(
            Form("%s_refBar%02d",
            funcName.Data(),
            refBar)
          );

        fClone->SetLineColor(colors[iFile]);
        fClone->SetLineWidth(3);

        if(first)
        {
          fClone->GetXaxis()->SetRangeUser(xMin,xMax);
          fClone->SetMinimum(yMin);
          fClone->SetMaximum(yMax);

          fClone->SetTitle(
            Form(
              "DUT bar %02d - side %s;"
              "Energy [ADC];"
              "#Delta t correction [ps]",
              bar,
              LR.Data()
            )
          );

          fClone->Draw();

          first = false;
        }
        else
        {
          fClone->Draw("same");
        }

        leg->AddEntry(
          fClone,
          Form("RefBar%02d",refBar),
          "l"
        );
      }

      leg->Draw();

      c->SaveAs(
        outDir +
        Form(
          "AmplitudeWalk_%s_bar%02d.png",
          LR.Data(),
          bar
        )
      );

      c->SaveAs(
        outDir +
        Form(
          "AmplitudeWalk_%s_bar%02d.pdf",
          LR.Data(),
          bar
        )
      );
    }
  }

  //---------------------------------------
  // Close files
  //---------------------------------------

  for(auto file : files)
    file->Close();
}
