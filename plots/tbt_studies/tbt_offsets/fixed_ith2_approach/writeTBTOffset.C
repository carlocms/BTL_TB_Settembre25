#include <TFile.h>
#include <TF1.h>
#include <TSystem.h>
#include <TString.h>
#include <TROOT.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

struct GaussianResult
{
  double mean = 0.;
  double meanError = 0.;
  double sigma = 0.;
  double sigmaError = 0.;
  bool valid = false;
};

GaussianResult GetGaussianResult(TF1* fit)
{
  GaussianResult result;

  if(fit == nullptr)
    return result;

  if(fit->GetNpar() < 3)
  {
    std::cerr << "[GetGaussianResult] Function " << fit->GetName()
              << " has fewer than 3 parameters" << std::endl;
    return result;
  }

  result.mean       = fit->GetParameter(1);
  result.meanError  = fit->GetParError(1);
  result.sigma      = std::abs(fit->GetParameter(2));
  result.sigmaError = std::abs(fit->GetParError(2));

  result.valid =
    std::isfinite(result.mean) &&
    std::isfinite(result.meanError) &&
    std::isfinite(result.sigma) &&
    std::isfinite(result.sigmaError) &&
    result.meanError >= 0. &&
    result.sigmaError >= 0.;

  return result;
}

GaussianResult GetTBTGaussianResult(TFile* inputFile,const int barID,const std::string& side,const double Vov,const int ith2,const int energyBin)
{
  GaussianResult result;

  if(inputFile == nullptr || inputFile->IsZombie())
    return result;

  const std::string functionName = Form("f_h1_tbt_%s_bar%02d_Vov%.2f_th%02d_energyBin%02d_gaus",side.c_str(),barID,Vov,ith2,energyBin);

  // No cycle specified: ROOT retrieves the latest/current cycle.
  TF1* fit = dynamic_cast<TF1*>(inputFile->Get(functionName.c_str()));

  if(fit == nullptr)
  {
    std::cerr << "[WARNING] Gaussian fit not found: " << functionName << std::endl;
    return result;
  }

  result = GetGaussianResult(fit);

  if(!result.valid)
  {
    std::cerr << "[WARNING] Invalid Gaussian parameters: " << functionName << std::endl;
  } 

  return result;
}

void writeTBTOffsets()
{
  gROOT->SetBatch(kTRUE);

  // ========================================================
  // Hardcoded configuration: edit only this block
  // ========================================================

  const std::string inputFileName =
    "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/refCharacterization/base/moduleCharacterization_step2_PKU_AA_config83_Vov3.00_T18C.root";
  
  const std::string outputDirectory = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/tbt_studies/tbt_offsets";
  
  const int selectedIth2 = 12;
  const double selectedVov = 3.00;
  const int selectedEnergyBin = 1;

  const int firstBar = 0;
  const int lastBar = 15;

  TFile* inputFile = TFile::Open(inputFileName.c_str(), "READ");

  if(inputFile == nullptr || inputFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input ROOT file:\n" << inputFileName << std::endl;
 
    if(inputFile != nullptr)
      delete inputFile;

    return;
  }

  if(gSystem->AccessPathName(outputDirectory.c_str()))
  {
    const int returnCode = gSystem->mkdir(outputDirectory.c_str(), true);

    if(returnCode != 0)
    {
      std::cerr << "[ERROR] Cannot create output directory:\n" << outputDirectory << std::endl;
 
      inputFile->Close();
      delete inputFile;
      return;
    }
  }

  const std::string outputFileName = Form("%s/tbt_offsets_Vov%.2f_ith2_%02d_energyBin%02d.txt",outputDirectory.c_str(),selectedVov,selectedIth2,selectedEnergyBin);
  
  std::ofstream outputFile(outputFileName);

  if(!outputFile.is_open())
  {
    std::cerr << "[ERROR] Cannot create output text file:\n" << outputFileName << std::endl;
 
    inputFile->Close();
    delete inputFile;
    return;
  }

  outputFile
    << "# TBT channel-centering offsets from Gaussian fits\n"
    << "# selected ith2 = " << selectedIth2 << " DAC\n"
    << "# selected Vov = " << selectedVov << " V\n"
    << "# selected energy bin = " << selectedEnergyBin << "\n"
    << "# Units: mean, meanError, sigma, sigmaError are in ns\n"
    << "# barID side ith2 Vov energyBin mean meanError sigma sigmaError\n";

  outputFile << std::fixed << std::setprecision(9);

  int writtenChannels = 0;
  int missingChannels = 0;

  for(int barID = firstBar; barID <= lastBar; ++barID)
  {
    for(const std::string side : {"L", "R"})
    {
      const GaussianResult result = GetTBTGaussianResult(inputFile,barID, side, selectedVov,selectedIth2,selectedEnergyBin);
          
      if(!result.valid)
      {
        ++missingChannels;
        std::cerr << "[WARNING] Missing/invalid result for bar " << barID << ", side " << side << std::endl;
        continue;
      }

      outputFile
        << std::setw(2) << barID << " "
        << side << " "
        << selectedIth2 << " "
        << selectedVov << " "
        << selectedEnergyBin << " "
        << result.mean << " "
        << result.meanError << " "
        << result.sigma << " "
        << result.sigmaError << "\n";

      ++writtenChannels;

      std::cout
        << "Bar " << std::setw(2) << barID
        << " side " << side
        << ": mean = " << result.mean
        << " +/- " << result.meanError
        << " ns, sigma = " << result.sigma
        << " +/- " << result.sigmaError
        << " ns" << std::endl;
    }
  }

  outputFile.close();

  inputFile->Close();
  delete inputFile;

  std::cout
    << "\n==============================================\n"
    << "TBT offset file written:\n"
    << outputFileName
    << "\nValid channels  : " << writtenChannels << " / 32"
    << "\nMissing channels: " << missingChannels
    << "\n==============================================\n"
    << std::endl;
}
