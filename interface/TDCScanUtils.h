#ifndef TDC_SCAN_UTILS_H
#define TDC_SCAN_UTILS_H

#include <string>
#include <vector>

class TCanvas;
class TGraph;
class TH1D;

namespace TDCScanByT1fine
{
    constexpr double kClockPeriodPs = 6250.0;

    struct TDCCalib
    {
        int portID=-1, slaveID=-1, chipID=-1, channelID=-1, tacID=-1, branch=-1;
        double t0=0.0, a0=0.0, a1=0.0, a2=0.0, sigma=0.0;
    };

    struct LinearCorrection
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        double xMin=0.0, xMax=0.0, scale=1.0, offset=0.0;
        bool valid=false;
    };

    struct T1fineRange
    {
        int barID=-1;
        std::string side;
        int tacID=-1;
        int t1fineMin=0, t1fineMax=0;
        double qT1AtMin=0.0, qT1AtMax=0.0;
        bool valid=false;
    };

    struct ToyResults
    {
        std::vector<double> scanIndex, cycleIndex, Tcoarse, t1fineADC;
        std::vector<double> qT1Base, qT1Corrected;
        std::vector<double> qT1UnwrappedBase, qT1UnwrappedCorrected;
        std::vector<double> deltaQBaseFromFirst, deltaQCorrectedFromFirst;
        std::vector<double> timeBasePs, timeCorrectedPs;
        std::vector<double> deltaTimeBaseFromFirstPs, deltaTimeCorrectedFromFirstPs;
        std::vector<double> stepIndex;
        std::vector<double> consecutiveTimeBasePs, consecutiveTimeCorrectedPs;
        std::vector<double> consecutiveQBase, consecutiveQCorrected;
        std::vector<double> transitionStepIndex;
        std::vector<double> transitionTimeBasePs, transitionTimeCorrectedPs;
        std::vector<double> nonTransitionTimeBasePs, nonTransitionTimeCorrectedPs;
    };

    struct ChannelTransitionSummary
    {
        int barID=-1;
        std::string side;
        int tacID=-1;

        double qRangeBase=0.0;
        double qRangeDefect=0.0;

        double qRangeCorrected=0.0;
        double qRangeDefectCorrected=0.0;

        double transitionMeanBasePs=0.0;
        double transitionRmsBasePs=0.0;
        double transitionMeanErrorBasePs=0.0;

        double transitionMeanCorrectedPs=0.0;
        double transitionRmsCorrectedPs=0.0;
        double transitionMeanErrorCorrectedPs=0.0;

        int nTransitions=0;
    };

    bool GetChannelID(int barID,const std::string& side,int& channelID);

    bool LoadTDCCalibration(const std::string& fileName,int chipID,int channelID,int tacID,int branch,TDCCalib& selected);
    bool LoadLinearCorrection(const std::string& fileName,int requestedBarID,const std::string& requestedSide,int requestedTacID,LinearCorrection& correction);
    bool LoadT1fineRange(const std::string& fileName,int requestedBarID,const std::string& requestedSide,int requestedTacID,T1fineRange& selected);

    double QBaseFromT1fine(double t1fine,const TDCCalib& calibration);
    double ApplyLinearCorrection(double qBase,const LinearCorrection& correction);

    ToyResults RunT1fineScan(const TDCCalib& calibration,const LinearCorrection& correction,const T1fineRange& range,int t1fineStart,int nCycles,int scanDirection);
 
    void DrawCMSLabel();
    void DrawChannelLabel(int barID,const std::string& side,int tacID,double x=0.20,double y=0.85);
    void StyleGraph(TGraph* graph,int color,int markerStyle,double markerSize=0.65,double yTitleOffset=1.15);
    void PrepareCanvas(TCanvas* canvas);


    void SaveSingleHistogram(const std::string& canvasName,
                             TH1D* hist,
                             const std::string& outputFile,
                             int barID,
                             const std::string& side,
                             int tacID,
                             int lineColor,
                             bool logY=true);

    void SaveGraphWithMinMaxLines(const std::string& canvasName,
                                  TGraph* graph,
                                  const std::string& outputFile,
                                  int barID,
                                  const std::string& side,
                                  int tacID,
                                  const std::string& minLabel,
                                  const std::string& maxLabel,
                                  int lineColor=922,
                                  bool drawLine=true,
                                  double latexX=0.20,
                                  double latexY=0.87);

    void SaveT1fineGraphWithRange(const std::string& canvasName,
                                  TGraph* graph,
                                  const std::string& outputFile,
                                  int barID,
                                  const std::string& side,
                                  int tacID,
                                  int t1fineMin,
                                  int t1fineMax);

    void SaveSingleGraph(const std::string& canvasName,
                         TGraph* graph,
                         const std::string& outputFile,
                         int barID,
                         const std::string& side,
                         int tacID,
                         bool drawLine=true,
                         bool drawQReferenceLines=false);

    void SaveOverlay(const std::string& canvasName,
                     TGraph* base,
                     TGraph* corrected,
                     const std::string& outputFile,
                     int barID,
                     const std::string& side,
                     int tacID,
                     TGraph* transitionBase=nullptr,
                     TGraph* transitionCorrected=nullptr,
                     double yTopMargin=0.0);

    TH1D* MakeHistogram(const std::string& name,
                        const std::string& title,
                        const std::vector<double>& values,
                        int nBins=160);

    void MakeHistogramPair(const std::vector<double>& values1,
                           const std::vector<double>& values2,
                           const std::string& name1,
                           const std::string& name2,
                           const std::string& title,
                           TH1D*& hist1,
                           TH1D*& hist2,
                           int nBins=160);

    /*
    void MakePlots(const ToyResults& r,const std::string& outputDir,
                   int barID,const std::string& side,int tacID,int threshold,
                   int t1fineStart,int nCycles,int t1fineMin,int t1fineMax);
*/

void MakePlots(const ToyResults& r,const std::string& outputDir,
               int barID,const std::string& side,int tacID,int threshold,
               int t1fineStart,int nCycles,int t1fineMin,int t1fineMax,
               int comparisonStep=1);


    ChannelTransitionSummary BuildTransitionSummary(int barID,const std::string& side,int tacID,
                                                    const TDCCalib& calibration,
                                                    const LinearCorrection& correction,
                                                    const T1fineRange& range,
                                                    const ToyResults& results);

    void SaveTransitionCorrelationGraph(const std::vector<ChannelTransitionSummary>& summaries,
                                        const std::string& side,int tacID,int threshold,
                                        const std::string& outputFile);

    void SaveTransitionCorrelationBaseCorrected(const std::vector<ChannelTransitionSummary>& summaries,
                                                const std::string& side,int tacID,int threshold,
                                                const std::string& outputFile);

    void SaveTransitionVsBarID(const std::vector<ChannelTransitionSummary>& summaries,
                               const std::string& side,int tacID,int threshold,
                               const std::string& outputFile);
}

#endif
