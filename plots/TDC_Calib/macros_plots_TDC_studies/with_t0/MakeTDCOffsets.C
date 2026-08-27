#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <map>

#include <TString.h>

using namespace std;

//======================================================================
// Structs
//======================================================================

struct RangeInfo
{
    int bar;
    TString side;
    int tacID;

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

//======================================================================
// Channel -> Bar map
//======================================================================

bool GetBarInfo(int channelID, int& barID, std::string& side)
{
    static std::map<int,std::pair<int,std::string>> channelMap =
    {
        {4,{ 0,"L"}}, {29,{ 0,"R"}},
        {1,{ 1,"L"}}, {25,{ 1,"R"}},
        {0,{ 2,"L"}}, {24,{ 2,"R"}},
        {3,{ 3,"L"}}, {30,{ 3,"R"}},
        {2,{ 4,"L"}}, {31,{ 4,"R"}},
        {6,{ 5,"L"}}, {28,{ 5,"R"}},
        {7,{ 6,"L"}}, {27,{ 6,"R"}},
        {9,{ 7,"L"}}, {22,{ 7,"R"}},
        {5,{ 8,"L"}}, {26,{ 8,"R"}},
        {11,{ 9,"L"}}, {21,{ 9,"R"}},
        {8,{10,"L"}}, {23,{10,"R"}},
        {12,{11,"L"}}, {20,{11,"R"}},
        {10,{12,"L"}}, {19,{12,"R"}},
        {14,{13,"L"}}, {18,{13,"R"}},
        {15,{14,"L"}}, {16,{14,"R"}},
        {13,{15,"L"}}, {17,{15,"R"}}
    };

    auto it = channelMap.find(channelID);

    if(it == channelMap.end())
        return false;

    barID = it->second.first;
    side  = it->second.second;

    return true;
}

//======================================================================

void MakeTDCOffsets(int vth=10)
{

    //------------------------------------------------------------------
    // files
    //------------------------------------------------------------------

    TString inputFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_ranges_th%02d.txt",vth);
    TString outputFile = Form("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_offsets_th%02d.txt",vth);
    TString calibFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    //------------------------------------------------------------------
    // Read TDC calibration
    //------------------------------------------------------------------

    ifstream finCalib(calibFile.Data());

    if(!finCalib.is_open())
    {
        cout << "Cannot open calibration file." << endl;
        return;
    }

    map<int,double> t0Map;

    string line;

    while(getline(finCalib,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        TDCCalib c;

        double dummy1,dummy2,dummy3,dummy4;

        stringstream ss(line);

        ss >> c.portID
           >> c.slaveID
           >> c.chipID
           >> c.channelID
           >> c.tacID
           >> c.branch
           >> c.t0
           >> dummy1
           >> dummy2
           >> dummy3
           >> dummy4;

        if(c.branch!=1) continue;
        if(c.chipID!=7) continue;

        int bar;
        string side;

        if(!GetBarInfo(c.channelID,bar,side))
            continue;

        int sideID = (side=="R");

        int key = 1000*bar + 100*sideID + c.tacID;

        t0Map[key] = c.t0;
    }

    finCalib.close();
    cout << "Loaded "<< t0Map.size()<< " TDC calibrations"<< endl;

    //------------------------------------------------------------------
    // Read ranges
    //------------------------------------------------------------------

    ifstream fin(inputFile.Data());

    if(!fin.is_open())
    {
        cout << "Cannot open input file." << endl;
        return;
    }

    ofstream fout(outputFile.Data());

    fout
        << "# bar\t"
        << "side\t"
        << "tacID\t"
        << "deltaMin\t"
        << "deltaMax\t"
        << "offset\n";

    while(getline(fin,line))
    {
        if(line.empty()) continue;
        if(line[0]=='#') continue;

        RangeInfo r;

        string side;

        double t1min,t1max;

        stringstream ss(line);

        ss >> r.bar
           >> side
           >> r.tacID
           >> t1min
           >> t1max
           >> r.qMin
           >> r.qMax;

        r.side = side;

        int sideID = (side=="R");

        int key = 1000*r.bar + 100*sideID + r.tacID;

        auto it = t0Map.find(key);

        if(it==t0Map.end())
        {
            cout << "Missing t0 for bar "
                 << r.bar
                 << " side "
                 << side
                 << " TAC "
                 << r.tacID
                 << endl;

            continue;
        }

        double t0 = it->second;

        double deltaMin = 0.5 - (r.qMin + t0);

        double deltaMax = 1.5 - (r.qMax + t0);

        double offset = 0.5*(deltaMin + deltaMax);

        fout
            << r.bar      << "\t"
            << side       << "\t"
            << r.tacID    << "\t"
            << deltaMin   << "\t"
            << deltaMax   << "\t"
            << offset
            << "\n";
    }

    fin.close();
    fout.close();

    cout << endl;
    cout << "Created:" << endl;
    cout << outputFile << endl;
    cout << endl;
}
