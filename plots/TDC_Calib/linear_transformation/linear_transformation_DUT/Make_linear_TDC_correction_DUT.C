#include <fstream>
#include <iostream>
#include <vector>
#include <sstream>
#include <string>
#include <cmath>
#include <iomanip>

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

/*
void make_linear_TDC_correction()
{
    const TString inputFile =
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
        "Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/"
        "DUT_t1fine_ranges_th32.txt";

    const TString outputFile =
        "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/"
        "Lab5015Analysis/plots/TDC_Calib/linear_transformation_DUT/"
        "DUT_t1fine_linearCorrection_th32.txt";
*/
void make_linear_TDC_correction(int threshold = 10) 
{ 
	const TString inputFile = Form( "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/RANGES_DUT_min_max/DUT_t1fine_ranges_th%02d.txt", threshold ); 
	const TString outputFile = Form( "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/linear_transformation/linear_transformation_DUT/DUT_linearCorrection_th%02d.txt", threshold );

    // -------------------------------------
    // Read measured qT1 ranges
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

        RangeInfo range;
        string side;

        stringstream ss(line);

        if(!(ss >> range.bar
                >> side
                >> range.tacID
                >> range.t1fineMin
                >> range.t1fineMax
                >> range.qMin
                >> range.qMax))
        {
            cerr << "[WARNING] Bad range line: "<< line<< endl;

            continue;
        }

        if(side != "L" && side != "R")
        {
            cerr << "[WARNING] Invalid side in line: " << line<< endl;
            continue;
        }

        range.side = side;
        ranges.push_back(range);
    }

    fin.close();
    cout << "[INFO] Read " << ranges.size() << " DUT qT1 range entries."<< endl;


    // -------------------------------------
    // Write linear-correction parameters
    // -------------------------------------

    ofstream fout(outputFile.Data());

    if(!fout.is_open())
    {
        cerr << "[ERROR] Cannot create output file: " << outputFile << endl;
        return;
    }

    fout << setprecision(15);
    cout << setprecision(15);

    fout
        << "# bar"
        << "\tside"
        << "\ttacID"
        << "\txMin"
        << "\txMax"
        << "\tscale"
        << "\toffset"
        << endl;

    int nWritten = 0;
    int nInvalidRanges = 0;

    cout << endl;
    cout << "DUT qT1 linear correction parameters" << endl;
    cout << "------------------------------------------------------------" << endl;

    for(const auto& range : ranges)
    {
        // The transformation acts only on qT1
        const double xMin = range.qMin;
        const double xMax = range.qMax;

        if(!std::isfinite(xMin) ||
           !std::isfinite(xMax) ||
           xMax <= xMin)
        {
            cerr
                << "[ERROR] Invalid qT1 interval for "
                << "bar=" << range.bar
                << " side=" << range.side
                << " tac=" << range.tacID
                << ": xMin=" << xMin
                << " xMax=" << xMax
                << endl;

            ++nInvalidRanges;
            continue;
        }

        // Linear map:
        //
        // [xMin,xMax] --> [0.5,1.5]
        //
        // qT1Corrected = scale*qT1 + offset
        const double scale = (1.5 - 0.5) / (xMax - xMin);
        const double offset = 0.5 - scale*xMin;
        const double mappedMin = scale*xMin + offset;
        const double mappedMax = scale*xMax + offset;

        fout
            << range.bar << "\t"
            << range.side << "\t"
            << range.tacID << "\t"
            << xMin << "\t"
            << xMax << "\t"
            << scale << "\t"
            << offset
            << endl;

        cout
            << "bar=" << range.bar
            << " side=" << range.side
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
    cout<< "[INFO] Created file: "<< outputFile<< endl;
    cout<< "[INFO] Written entries: "<< nWritten<< endl;

    if(nInvalidRanges > 0)
    {
        cout << "[WARNING] Invalid ranges skipped: "<< nInvalidRanges<< endl;
    }
}

