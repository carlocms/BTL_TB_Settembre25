#include <fstream>
#include <iostream>
#include <vector>
#include <map>
#include <utility>
#include <sstream>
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



bool GetBarInfo(int channelID, int& barID, std::string& side)
{
    static map<int,pair<int,string>> channelMap =
    {
        {4,{0,"L"}}, {29,{0,"R"}},
        {1,{1,"L"}}, {25,{1,"R"}},
        {0,{2,"L"}}, {24,{2,"R"}},
        {3,{3,"L"}}, {30,{3,"R"}},
        {2,{4,"L"}}, {31,{4,"R"}},
        {6,{5,"L"}}, {28,{5,"R"}},
        {7,{6,"L"}}, {27,{6,"R"}},
        {9,{7,"L"}}, {22,{7,"R"}},
        {5,{8,"L"}}, {26,{8,"R"}},
        {11,{9,"L"}}, {21,{9,"R"}},
        {8,{10,"L"}}, {23,{10,"R"}},
        {12,{11,"L"}}, {20,{11,"R"}},
        {10,{12,"L"}}, {19,{12,"R"}},
        {14,{13,"L"}}, {18,{13,"R"}},
        {15,{14,"L"}}, {16,{14,"R"}},
        {13,{15,"L"}}, {17,{15,"R"}}
    };


    auto it=channelMap.find(channelID);

    if(it==channelMap.end())
        return false;


    barID=it->second.first;
    side=it->second.second;

    return true;
}



double GetT0(vector<TDCCalib>& calib,
             int bar,
             TString side,
             int tac)
{

    for(auto& c:calib)
    {

        int b=-1;
        string s;


        if(!GetBarInfo(c.channelID,b,s))
            continue;


        if(b==bar &&
           side==s &&
           tac==c.tacID)
        {
            return c.t0;
        }
    }


    cout<<"WARNING no t0 "
        <<bar<<" "
        <<side<<" "
        <<tac<<endl;


    return 0.;
}





void make_linear_TDC_correction()
{

    TString inputFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_ranges_th09.txt";

    TString outputFile = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/TDC_Calib/t1fine_min_max/DUT_t1fine_linearCorrection_th09.txt";


    ifstream fin(inputFile.Data());


    vector<RangeInfo> ranges;


    string line;


    while(getline(fin,line))
    {

        if(line.empty()) continue;
        if(line[0]=='#') continue;


        RangeInfo r;
        string side;


        stringstream ss(line);


        ss >> r.bar
           >> side
           >> r.tacID
           >> r.t1fineMin
           >> r.t1fineMax
           >> r.qMin
           >> r.qMax;


        r.side=side;


        ranges.push_back(r);
    }



    fin.close();



    //--------------------------------------
    // read calibration
    //--------------------------------------

    string calibFile = "/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/TOFHIR/configs/config_83.00/tdc_calibration.tsv";

    ifstream finCalib(calibFile);

    vector<TDCCalib> calibrations;

    while(getline(finCalib,line))
    {

        if(line.empty()) continue;
        if(line[0]=='#') continue;

        stringstream ss(line);

        TDCCalib c;

        double d1,d2,d3,d4;

        ss >> c.portID
           >> c.slaveID
           >> c.chipID
           >> c.channelID
           >> c.tacID
           >> c.branch
           >> c.t0
           >> d1
           >> d2
           >> d3
           >> d4;


        if(c.branch!=1) continue;
        if(c.chipID!=7) continue;


        calibrations.push_back(c);

    }


    finCalib.close();



    //--------------------------------------
    // output
    //--------------------------------------

    ofstream fout(outputFile.Data());


    fout
    <<"# bar\tside\ttacID"
    <<"\txMin\txMax"
    <<"\tscale\toffset"
    <<endl;



    for(auto& r:ranges)
    {

        double t0 =
        GetT0(calibrations,
              r.bar,
              r.side,
              r.tacID);



        double xMin=r.qMin+t0;
        double xMax=r.qMax+t0;


        double scale =
        1./(xMax-xMin);


        double offset =
        0.5-scale*xMin;



        fout
        <<r.bar<<"\t"
        <<r.side<<"\t"
        <<r.tacID<<"\t"
	<<c.t0 <<"\t"
        <<xMin<<"\t"
        <<xMax<<"\t"
        <<scale<<"\t"
        <<offset
        <<endl;

    }


    fout.close();


    cout<<"Created file:"<<endl;
    cout<<outputFile<<endl;

}
