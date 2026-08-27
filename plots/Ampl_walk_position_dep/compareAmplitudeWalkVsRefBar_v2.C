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

  double yMin = -500.;
  double yMax = 500.;

  TString outDir = "./AmplitudeWalkComparison/";

  //---------------------------------------
  // Reference bars
  //---------------------------------------

  std::vector<int> refBars =
  {
   // 2,
    3,
    4,
    5,
    6,
    8,
    9,
    10,
    11,
    12
   // 13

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

  int colors[9] =
{
  kBlack,
  kRed+1,
  kBlue+1,
  kGreen+2,
  kMagenta+1,
  kOrange+7,
  kCyan+2,
  kViolet+2,
  kGray+2,
  //kPink+6,
  //kAzure+1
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
        new TLegend(0.55,0.60,0.90,0.88);

      leg->SetBorderSize(0);
      leg->SetFillStyle(0);

      bool first = true;

      for(unsigned int iFile=0; iFile<files.size(); ++iFile)
      {
        int refBar = refBars[iFile];

        //---------------------------------------
        // Amplitude walk function
        //---------------------------------------

        TString walkName;

        if(LR=="L")
        {
          walkName = Form(
            "f_p1_deltaT_tL_tAveRefCor_vs_eL_bar%02d_Vov3.00_th%02d_energyBin01",
            bar,
            th
          );
        }
        else
        {
          walkName = Form(
            "f_p1_deltaT_tR_tAveRefCor_vs_eR_bar%02d_Vov3.00_th%02d_energyBin01",
            bar,
            th
          );
        }

        TF1* fWalk =
          (TF1*)files[iFile]->Get(walkName);

        if(!fWalk)
        {
          std::cout
            << "Missing amplitude walk function: "
            << walkName
            << std::endl;
          continue;
        }

        //---------------------------------------
        // Gaussian fit
        //---------------------------------------

        TString gausName;

        if(LR=="L")
        {
          gausName = Form(
            "f_h1_deltaT_tL_tAveRefCor_bar%02d_Vov3.00_th%02d_energyBin01_gaus",
            bar,
            th
          );
        }
        else
        {
          gausName = Form(
            "f_h1_deltaT_tR_tAveRefCor_bar%02d_Vov3.00_th%02d_energyBin01_gaus",
            bar,
            th
          );
        }

        TF1* fGaus =
          (TF1*)files[iFile]->Get(gausName);

        if(!fGaus)
        {
          std::cout
            << "Missing gaussian fit: "
            << gausName
            << std::endl;
          continue;
        }

        //---------------------------------------
        // Extract mean and align curve
        //---------------------------------------

        double meanDeltaT =
          fGaus->GetParameter(1);

        TF1* fClone =
          (TF1*)fWalk->Clone(
            Form("%s_refBar%02d",
            walkName.Data(),
            refBar)
          );

        // Shift only constant term (pol1/pol2)
        double p0 = fClone->GetParameter(0);

        fClone->SetParameter(
          0,
          p0 - meanDeltaT
        );

        //---------------------------------------
        // Style
        //---------------------------------------

        fClone->SetLineColor(colors[iFile]);
        fClone->SetLineWidth(3);

        //---------------------------------------
        // Draw
        //---------------------------------------

        if(first)
        {
          fClone->GetXaxis()->SetRangeUser(xMin,xMax);

          fClone->SetMinimum(yMin);
          fClone->SetMaximum(yMax);

          fClone->SetTitle(
            Form(
              "DUT bar %02d - side %s (mean subtracted);"
              "Energy [ADC];"
              "#Delta t correction - #mu_{#Delta t} [ps]",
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

        //---------------------------------------
        // Legend
        //---------------------------------------

        leg->AddEntry(
          fClone,
          Form("RefBar%02d  (#mu = %.1f ps)",
               refBar,
               meanDeltaT),
          "l"
        );
      }

      leg->Draw();

      //---------------------------------------
      // Save
      //---------------------------------------

      c->SaveAs(
        outDir +
        Form(
          "AmplitudeWalk_%s_bar%02d_meanSubtracted.png",
          LR.Data(),
          bar
        )
      );

      c->SaveAs(
        outDir +
        Form(
          "AmplitudeWalk_%s_bar%02d_meanSubtracted.pdf",
          LR.Data(),
          bar
        )
      );

      delete c;
    }
  }

  //---------------------------------------
  // Close files
  //---------------------------------------

  for(auto file : files)
    file->Close();
}
