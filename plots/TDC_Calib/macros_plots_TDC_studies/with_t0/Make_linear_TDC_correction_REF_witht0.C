
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>

#include <TString.h>

using namespace std;


struct RangeInfo
{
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


bool GetREFT0(
    const vector<TDCCalib>& calibrations,
    const TString& side,
    int tacID,
    int refChannelL,
    int refChannelR,
    double& t0)
{
    int requestedChannel = -1;

    if(side == "L")
        requestedChannel = refChannelL;
    else if(side == "R")
        requestedChannel = refChannelR;
    else
    {
        cerr
            << "[ERROR] Invalid REF side: "
            << side
            << endl;

        return false;
    }

    for(const auto& calibration : calibrations)
    {
        if(calibration.channelID == requestedChannel &&
           calibration.tacID == tacID)
        {
            t0 = calibration.t0;
            return true;
        }
    }

    cerr
        << "[ERROR] No REF t0 found for "
        << "side=" << side
        << " channel=" << requestedChannel
        << " tac=" << tacID
        << endl;

    return false;
}


void compute_REF_linearCorrection(
    int threshold = 10,
    int refChipID = 4,
    int refChannelL = 9,
    int refChannelR = 22)
{
    const TString inputFile =
        Form(
            "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
            "Lab5015Analysis/plots/TDC_Calib/qT1_min_max_REF/"
            "REF_t1fine_ranges_th%02d.txt",
            threshold
        );

    const TString outputFile =
        Form(
            "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
            "Lab5015Analysis/plots/TDC_Calib/linear_transformation_REF/"
            "REF_t1fine_linearCorrection_th%02d.txt",
            threshold
        );

    const string calibrationFile =
        "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/"
        "MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/"
        "tdc_calibration.tsv";


    // -------------------------------------
    // Read measured REF ranges
    // -------------------------------------

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cerr
            << "[ERROR] Cannot open REF range file: "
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

        RangeInfo range;
        string side;

        stringstream ss(line);

        if(!(ss >> side
                >> range.tacID
                >> range.t1fineMin
                >> range.t1fineMax
                >> range.qMin
                >> range.qMax))
        {
            cerr
                << "[WARNING] Bad REF range line: "
                << line
                << endl;

            continue;
        }

        range.side = side;
        ranges.push_back(range);
    }

    fin.close();

    cout
        << "[INFO] Read "
        << ranges.size()
        << " REF range entries."
        << endl;


    // -------------------------------------
    // Read original PETsys TDC calibration
    // -------------------------------------

    ifstream finCalibration(calibrationFile);

    if(!finCalibration.is_open())
    {
        cerr
            << "[ERROR] Cannot open TDC calibration file: "
            << calibrationFile
            << endl;

        return;
    }

    vector<TDCCalib> calibrations;

    while(getline(finCalibration, line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        stringstream ss(line);

        TDCCalib calibration;

        double d1;
        double d2;
        double d3;
        double d4;

        if(!(ss >> calibration.portID
                >> calibration.slaveID
                >> calibration.chipID
                >> calibration.channelID
                >> calibration.tacID
                >> calibration.branch
                >> calibration.t0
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

        // T1 timing branch
        if(calibration.branch != 1)
            continue;

        // Select REF ASIC/chip
        if(calibration.chipID != refChipID)
            continue;

        // Keep only the two REF channels
        if(calibration.channelID != refChannelL &&
           calibration.channelID != refChannelR)
        {
            continue;
        }

        calibrations.push_back(calibration);
    }

    finCalibration.close();

    cout
        << "[INFO] Read "
        << calibrations.size()
        << " matching REF TDC calibration entries."
        << endl;

    cout
        << "[INFO] REF configuration: "
        << "chipID=" << refChipID
        << " channelL=" << refChannelL
        << " channelR=" << refChannelR
        << endl;


    // -------------------------------------
    // Create output correction file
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
        << "# side"
        << "\ttacID"
        << "\tt0"
        << "\txMin"
        << "\txMax"
        << "\tscale"
        << "\toffset"
        << endl;

    cout << endl;
    cout << "REF linear correction parameters" << endl;
    cout << "------------------------------------------------------------" << endl;

    int nWritten = 0;
    int nMissingT0 = 0;

    for(const auto& range : ranges)
    {
        double t0 = 0.0;

        if(!GetREFT0(
            calibrations,
            range.side,
            range.tacID,
            refChannelL,
            refChannelR,
            t0))
        {
            ++nMissingT0;
            continue;
        }

        // The linear transformation acts on qT1
        const double xMin =
            range.qMin;

        const double xMax =
            range.qMax;

        if(!std::isfinite(xMin) ||
           !std::isfinite(xMax) ||
           xMax <= xMin)
        {
            cerr
                << "[ERROR] Invalid REF interval for "
                << "side=" << range.side
                << " tac=" << range.tacID
                << ": xMin=" << xMin
                << " xMax=" << xMax
                << endl;

            continue;
        }

        // Linear map:
        //
        // [xMin,xMax] --> [0.5,1.5]
        //
        // xCorrected = scale*x + offset
        const double scale =
            (1.5 - 0.5) / (xMax - xMin);

        const double offset =
            0.5 - scale*xMin;

        const double mappedMin =
            scale*xMin + offset;

        const double mappedMax =
            scale*xMax + offset;

        fout
            << range.side << "\t"
            << range.tacID << "\t"
            << t0 << "\t"
            << xMin << "\t"
            << xMax << "\t"
            << scale << "\t"
            << offset
            << endl;

        cout
            << "side=" << range.side
            << " tac=" << range.tacID
            << " t0=" << t0
            << " oldRange=[" << xMin
            << ", " << xMax << "]"
            << " newRange=[" << mappedMin
            << ", " << mappedMax << "]"
            << " scale=" << scale
            << " offset=" << offset
            << endl;

        ++nWritten;
    }

    fout.close();

    cout << endl;
    cout
        << "[INFO] Output written to: "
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

