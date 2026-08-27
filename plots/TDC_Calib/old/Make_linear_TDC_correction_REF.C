#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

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

    TString inputFile =
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/REF_t1fine_ranges_th%02d.txt",
             threshold);

    TString outputFile =
        Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/REF_t1fine_linearCorrection_th%02d.txt",
             threshold);

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cout << "Cannot open " << inputFile << endl;
        return;
    }

    vector<RangeInfo> ranges;

    string line;

    while(getline(fin,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        RangeInfo r;

        string side;

        stringstream ss(line);

        ss >> side
           >> r.tacID
           >> r.t1fineMin
           >> r.t1fineMax
           >> r.qMin
           >> r.qMax;

        r.side = side;

        ranges.push_back(r);
    }

    fin.close();

    ofstream fout(outputFile.Data());

    fout << "# side"
         << "\ttacID"
         << "\txMin"
         << "\txMax"
         << "\tscale"
         << "\toffset"
         << endl;

    cout << endl;
    cout << "Linear correction parameters" << endl;
    cout << "-------------------------------------------" << endl;

    for(const auto& r : ranges)
    {

        double scale = 1./(r.qMax-r.qMin);

        double offset = 0.5 - scale*r.qMin;

        fout
            << r.side << "\t"
            << r.tacID << "\t"
            << r.qMin << "\t"
            << r.qMax << "\t"
            << scale << "\t"
            << offset
            << endl;

        cout
            << "Side "
            << r.side
            << "  TAC "
            << r.tacID
            << "  scale = "
            << scale
            << "  offset = "
            << offset
            << endl;
    }

    fout.close();

    cout << endl;
    cout << "Output written to" << endl;
    cout << outputFile << endl;
}
