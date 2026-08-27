#include <iostream>


//------------------------------------------------------------------------------------------
// how to run
//------------------------------------------------------------------------------------------
// root -l

// gInterpreter->AddIncludePath("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis");

// .L /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/src/SetTDRStyle.cc

// .L plotTBTMeanVsIth2.C

//.L runAllBars.C

// runAllBars();
//------------------------------------------------------------------------------------------
//------------------------------------------------------------------------------------------

void runAllBars()
{
  const char* inputFile =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/test/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";

  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

  for(int bar = 0; bar <= 15; ++bar)
  {
    std::cout << "==========================================" << std::endl;
    std::cout << " Processing DUT bar " << bar << std::endl;
    std::cout << "==========================================" << std::endl;

    plotTBTMeanVsIth2(
      inputFile,
      bar,
      selectedVov,
      selectedEnergyBin
    );
  }

  std::cout << std::endl;
  std::cout << "All bars processed successfully." << std::endl;
}
