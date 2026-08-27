#include <TROOT.h>

#include <iostream>

void runAmplitudeWalkSlopesAllBars()
{
  gROOT->SetBatch(kTRUE);

  const char* inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
    "Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/"
    "moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

  for(int bar = 0; bar <= 15; ++bar)
  {
    std::cout
      << "\n==================================================\n"
      << " Processing DUT bar " << bar << "\n"
      << "==================================================\n"
      << std::endl;

    plotAmplitudeWalkSlopesVsIth2(
      inputFileName,
      bar,
      selectedVov,
      selectedEnergyBin
    );
  }

  std::cout
    << "\nAll DUT bars processed successfully."
    << std::endl;
}
