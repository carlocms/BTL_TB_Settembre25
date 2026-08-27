#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <utility>
#include <sstream>
#include <string>
#include <cmath>

#include <TString.h>

using namespace std;


struct RangeInfo
{
    int bar;
    TString side;
    int tacID;

    double t1fineMin;
    double t1fineMax;

    double qMin;
    double qMax;
};


struct TDCCalib
{
    int portID;
    int slaveID;
    int chipID;
    int channelID;
    int tacID;
    int branch;

    double t0;
};


bool GetBarInfo(
    int channelID,
    int& barID,
    std::string& side)
{
    static const map<int, pair<int, string>> channelMap =
    {
        {4,  {0,  "L"}}, {29, {0,  "R"}},
        {1,  {1,  "L"}}, {25, {1,  "R"}},
        {0,  {2,  "L"}}, {24, {2,  "R"}},
        {3,  {3,  "L"}}, {30, {3,  "R"}},
        {2,  {4,  "L"}}, {31, {4,  "R"}},
        {6,  {5,  "L"}}, {28, {5,  "R"}},
        {7,  {6,  "L"}}, {27, {6,  "R"}},
        {9,  {7,  "L"}}, {22, {7,  "R"}},
        {5,  {8,  "L"}}, {26, {8,  "R"}},
        {11, {9,  "L"}}, {21, {9,  "R"}},
        {8,  {10, "L"}}, {23, {10, "R"}},
        {12, {11, "L"}}, {20, {11, "R"}},
        {10, {12, "L"}}, {19, {12, "R"}},
        {14, {13, "L"}}, {18, {13, "R"}},
        {15, {14, "L"}}, {16, {14, "R"}},
        {13, {15, "L"}}, {17, {15, "R"}}
    };

    const auto it = channelMap.find(channelID);

    if(it == channelMap.end())
        return false;

    barID = it->second.first;
    side  = it->second.second;

    return true;
}


bool GetT0(
    const vector<TDCCalib>& calib,
    int bar,
    const TString& side,
    int tac,
    double& t0)
{
    for(const auto& c : calib)
    {
        int currentBar = -1;
        string currentSide;

        if(!GetBarInfo(c.channelID, currentBar, currentSide))
            continue;

        if(currentBar == bar &&
           side == currentSide &&
           tac == c.tacID)
        {
            t0 = c.t0;
            return true;
        }
    }

    cerr
        << "[ERROR] No t0 found for "
        << "bar=" << bar
        << " side=" << side
        << " tac=" << tac
        << endl;

    return false;
}


void make_linear_TDC_correction()
{
    TString inputFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_ranges_th32.txt";
    TString outputFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT/DUT_t1fine_linearCorrection_th32.txt";

    const string calibFile =
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";


    // -------------------------------------
    // Read measured ranges
    // -------------------------------------

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cerr
            << "[ERROR] Cannot open input range file: "
            << inputFile
            << endl;

        return;
    }

    vector<RangeInfo> ranges;
    string line;

    while(getline(fin, line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        RangeInfo r;
        string side;

        stringstream ss(line);

        if(!(ss >> r.bar
                >> side
                >> r.tacID
                >> r.t1fineMin
                >> r.t1fineMax
                >> r.qMin
                >> r.qMax))
        {
            cerr
                << "[WARNING] Bad range line: "
                << line
                << endl;

            continue;
        }

        r.side = side;
        ranges.push_back(r);
    }

    fin.close();

    cout
        << "[INFO] Read "
        << ranges.size()
        << " range entries."
        << endl;


    // -------------------------------------
    // Read original PETsys TDC calibration
    // -------------------------------------

    ifstream finCalib(calibFile);

    if(!finCalib.is_open())
    {
        cerr
            << "[ERROR] Cannot open TDC calibration file: "
            << calibFile
            << endl;

        return;
    }

    vector<TDCCalib> calibrations;

    while(getline(finCalib, line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        stringstream ss(line);

        TDCCalib c;
        double d1, d2, d3, d4;

        if(!(ss >> c.portID
                >> c.slaveID
                >> c.chipID
                >> c.channelID
                >> c.tacID
                >> c.branch
                >> c.t0
                >> d1
                >> d2
                >> d3
                >> d4))
        {
            cerr
                << "[WARNING] Bad TDC calibration line: "
                << line
                << endl;

            continue;
        }

        // branch 1 corresponds to T1 timing calibration
        if(c.branch != 1)
            continue;

        // DUT ASIC/chip selection
        if(c.chipID != 7)
            continue;

        calibrations.push_back(c);
    }

    finCalib.close();

    cout
        << "[INFO] Read "
        << calibrations.size()
        << " matching TDC calibration entries."
        << endl;


    // -------------------------------------
    // Write correction file
    // -------------------------------------

    ofstream fout(outputFile.Data());

    if(!fout.is_open())
    {
        cerr
            << "[ERROR] Cannot create output file: "
            << outputFile
            << endl;

        return;
    }

    fout
        << "# bar\tside\ttacID"
        << "\tt0"
        << "\txMin\txMax"
        << "\tscale\toffset"
        << endl;

    int nWritten = 0;
    int nMissingT0 = 0;

    for(const auto& r : ranges)
    {
        double t0 = 0.;

        if(!GetT0(
            calibrations,
            r.bar,
            r.side,
            r.tacID,
            t0))
        {
            ++nMissingT0;
            continue;
        }

        const double xMin = r.qMin + t0;
        const double xMax = r.qMax + t0;

        if(!std::isfinite(xMin) ||
           !std::isfinite(xMax) ||
           xMax <= xMin)
        {
            cerr
                << "[ERROR] Invalid interval for "
                << "bar=" << r.bar
                << " side=" << r.side
                << " tac=" << r.tacID
                << ": xMin=" << xMin
                << " xMax=" << xMax
                << endl;

            continue;
        }

        // Map [xMin,xMax] into [0.5,1.5]
        //
        // xCorr = scale*x + offset
        //
        // scale*xMin + offset = 0.5
        // scale*xMax + offset = 1.5
        const double scale =
            (1.5 - 0.5) / (xMax - xMin);

        const double offset =
            0.5 - scale*xMin;

        fout
            << r.bar  << "\t"
            << r.side << "\t"
            << r.tacID << "\t"
            << t0 << "\t"
            << xMin << "\t"
            << xMax << "\t"
            << scale << "\t"
            << offset
            << endl;

        ++nWritten;
    }

    fout.close();

    cout
        << "[INFO] Created file: "
        << outputFile
        << endl;

    cout
        << "[INFO] Written entries: "
        << nWritten
        << endl;

    if(nMissingT0 > 0)
    {
        cout
            << "[WARNING] Entries skipped because t0 was missing: "
            << nMissingT0
            << endl;
    }
}
