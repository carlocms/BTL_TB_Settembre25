#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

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


void compute_REF_linearCorrection(int threshold = 10)
{
    const TString inputFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_REF_min_max/REF_t1fine_ranges_th%02d.txt",threshold );
    const TString outputFile = Form( "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation_REF/REF_linearCorrection_th%02d.txt",threshold);


    // -------------------------------------
    // Read measured REF qT1 ranges
    // -------------------------------------

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cerr << "[ERROR] Cannot open REF range file: " << inputFile << endl;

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
            cerr  << "[WARNING] Bad REF range line: " << line << endl;

            continue;
        }

        if(side != "L" && side != "R")
        {
            cerr << "[WARNING] Invalid REF side in line: " << line<< endl;

            continue;
        }

        range.side = side;
        ranges.push_back(range);
    }

    fin.close();

    cout
        << "[INFO] Read "
        << ranges.size()
        << " REF qT1 range entries for threshold "
        << threshold
        << "."
        << endl;


    // -------------------------------------
    // Create output correction file
    // -------------------------------------

    ofstream fout(outputFile.Data());

    if(!fout.is_open())
    {
        cerr  << "[ERROR] Cannot create output file: " << outputFile << endl;

        return;
    }

    fout << setprecision(15);
    cout << setprecision(15);

    fout
        << "# side"
        << "\ttacID"
        << "\txMin"
        << "\txMax"
        << "\tscale"
        << "\toffset"
        << endl;

    cout << endl;
    cout
        << "REF qT1 linear correction parameters"
        << endl;

    cout
        << "------------------------------------------------------------"
        << endl;

    int nWritten = 0;
    int nInvalidRanges = 0;

    for(const auto& range : ranges)
    {
        // The linear transformation acts only on qT1
        const double xMin = range.qMin;
        const double xMax = range.qMax;

        if(!std::isfinite(xMin) ||
           !std::isfinite(xMax) ||
           xMax <= xMin)
        {
            cerr
                << "[ERROR] Invalid REF qT1 interval for "
                << "side=" << range.side
                << " tac=" << range.tacID
                << ": xMin=" << xMin
                << " xMax=" << xMax
                << endl;

            ++nInvalidRanges;
            continue;
        }

        // Linear transformation:
        //
        // [xMin,xMax] --> [0.5,1.5]
        //
        // qT1Corrected = scale*qT1 + offset
        const double scale = (1.5 - 0.5) / (xMax - xMin);
        const double offset = 0.5 - scale*xMin;

        // Numerical verification
        const double mappedMin = scale*xMin + offset;
        const double mappedMax = scale*xMax + offset;

        fout
            << range.side << "\t"
            << range.tacID << "\t"
            << xMin << "\t"
            << xMax << "\t"
            << scale << "\t"
            << offset
            << endl;

        cout
            << "side=" << range.side
            << " tac=" << range.tacID
            << " oldRange=["
            << xMin << ", " << xMax << "]"
            << " mappedRange=["
            << mappedMin << ", " << mappedMax << "]"
            << " scale=" << scale
            << " offset=" << offset
            << endl;

        ++nWritten;
    }

    fout.close();
    cout << endl;
    cout << "[INFO] Output written to: "<< outputFile<< endl;
    cout << "[INFO] Written entries: "<< nWritten<< endl;

    if(nInvalidRanges > 0)
    {
        cout << "[WARNING] Invalid ranges skipped: "<< nInvalidRanges<< endl;
    }
}

