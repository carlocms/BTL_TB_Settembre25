#ifndef REFERENCECHARACTERIZATION_HELPER_H
#define REFERENCECHARACTERIZATION_HELPER_H

#include <cmath>
#include <map>
#include <vector>
#include <string>
#include <iostream>
#include <regex>
#include <dirent.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <tuple>
#include <utility>

// ROOT
#include "TH1F.h"
#include "TH2.h"
#include "TProfile.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TLegend.h"
#include "interface/AnalysisUtils.h"
#include "TLatex.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include "TPaveText.h"
#include "TMultiGraph.h"
#include "TLine.h"

struct EntryData {
  int index;
  float mpvL;
  float mpvR;
  float mpvLR;
  float slopeL;
  float slopeR;
  float offsetL;
  float offsetR;
  float slopeL_ref;
  float slopeR_ref;
  float offsetL_ref;
  float offsetR_ref;
  float sigmaLRef;
  float sigmaLR;
  float sigmaRRef;
  float sigmaRef;
  float sigmaL;
  float sigmaR;
  float sigmaDutRef;
};
struct SigmaResult {
  float sRef;
  float sL;
  float sR;
};
enum FitType { kGaussian, kLandau };

SigmaResult ilTriangoloNo(float sigma12, float sigma23, float sigma13, float sigmaCorr = 0);

TH1F* AutoRebinAndRange(TH1F* h, double nSigma = 5.);
void  AutoRangeRMS(TH1F* h, double nSigma = 5.);

void SaveHistoToCanvas(TFile* outFile, TH1F* histo, const std::string& plotdirectory);
void SaveHisto2ToCanvas(TFile* outFile, TH2* histo, const std::string& plotdirectory);
void SaveProfileToCanvas(TFile* outFile, TProfile* prof, const std::string& plotdirectory);

TF1* FitAndSaveHisto(TFile* outFile, TH1F* histo, const std::string& plotdirectory, double nSigmaLow = 1., double nSigmaUp = 1., int saveFlag=1, FitType fitType = kGaussian);
TF1* FitAndSaveProfile(TFile* outFile, TProfile* prof, const std::string& plotdirectory, int saveFlag=1);

bool PassSelection(ModuleEventWithRefClass* anEvent, double deltaTL, double deltaTR, double deltaTL_AveRef, double deltaTR_AveRef, std::map<std::string, std::map<int, std::vector<float>*> > &ranges, int index1, double energyL, double energyR);

std::string GetQuantityFromFilename(const std::string& name);
void SortPlotsByQuantity(const std::string& plotDir);

//--------------
void DrawHeaderLabel(const std::string& objName);
void SaveProfileOverlayToCanvas(TFile* outFile,TH2* histo2,TProfile* prof,const std::string& plotdirectory,TF1* fit = nullptr,int saveFlag = 1);
TF1* FitAndSaveAmplitudeWalkProfile(TFile* outFile,TProfile* prof,const std::string& plotdirectory,double energyMin,int polOrder = 2,int minEntriesPerBin = 20,double outlierNSigma = 3.,int saveFlag = 1);

enum FitModel
{
  kExpDecay,
  kInvSqrt
};
TF1* FitAndSaveAmplitudeWalkProfile_v2(TFile* outFile,TProfile* prof,double energyMin,double energyMax,bool saveFlag = 1,FitModel model = kExpDecay);


struct T1FineRangeInfo
{
  unsigned short t1fineMin = 1024;
  unsigned short t1fineMax = 0;

  float qT1AtMin = -999.;
  float qT1AtMax = -999.;
};

void UpdateT1FineMap(std::map<int,T1FineRangeInfo>& myMap,int vth,int barID,int side,unsigned short tacID,unsigned short t1fine,float qT1);
void SaveT1FineMapToTxt(const std::map<int,T1FineRangeInfo>& myMap,const std::string& outDir);
void UpdateT1FineMap_REF(std::map<int,T1FineRangeInfo>& myMap,int vth,int side,unsigned short tacID,unsigned short t1fine,float qT1);
void SaveT1FineMapToTxt_REF(const std::map<int,T1FineRangeInfo>& myMap,const std::string& outDir);



// ==========================================================
// Read channel-dependent TBT offsets
//
// Expected text-file columns:
//
// barID side ith2 Vov energyBin
// mean meanError sigma sigmaError
//
// Only the Gaussian mean is stored.
// The returned offset is expressed in ns.
// ==========================================================

using TBTOffsetMap = std::map<std::pair<int,std::string>,double>;
bool ReadTBTOffsets(const std::string& fileName,TBTOffsetMap& offsetMap);
 
#endif // REFERENCECHARACTERIZATION_HELPER_H
