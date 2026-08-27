#include "interface/LinearTimeCorrection.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>


namespace
{
    // Conversion factor between clock-period units and
    // the integer units used by the stored time branch.
    constexpr double kTimeScale = 6250.0;

    // Small tolerance used only for range comparisons.
    constexpr double kRangeTolerance = 1.0e-4; //-->default 5
}


LinearTimeCorrection::LinearTimeCorrection()
{
}


// ============================================================================
// DUT calibration loading
// ============================================================================

bool LinearTimeCorrection::LoadDUT(const std::string& directory)
{
    const std::vector<int> thresholds = {7, 8, 9, 10, 11, 12, 13, 18, 25, 32};
    bool ok = true;

    for(const int threshold : thresholds)
    {
        std::stringstream filename;

        filename << directory << "/DUT_linearCorrection_th";

        if(threshold < 10)
            filename << "0";

        filename << threshold << ".txt";

        if(!LoadSingleDUTFile(filename.str(), threshold))
            ok = false;
    }

    std::cout << "[LinearTimeCorrection] Loaded " << dutMap_.size()<< " DUT calibration constants." << std::endl;
    return ok;
}

//-----------------------------------------------------------------------------------------------------------------------------


bool LinearTimeCorrection::LoadSingleDUTFile(const std::string& filename,int threshold)
{
    std::ifstream fin(filename);

    if(!fin.is_open())
    {
        std::cerr<< "[LinearTimeCorrection] Cannot open DUT file: "<< filename<< std::endl;

        return false;
    }

    std::string line;
    int nLoaded = 0;
    int nBadLines = 0;

    while(std::getline(fin, line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        std::stringstream ss(line);

        int bar;
        std::string side;
        int tacID;

        LinearCorrection parameters;

        if(!(ss >> bar
                >> side
                >> tacID
                >> parameters.xmin
                >> parameters.xmax
                >> parameters.scale
                >> parameters.offset))
        {
            std::cerr << "[LinearTimeCorrection] Bad DUT line in " << filename << ": " << line << std::endl;
            
	    ++nBadLines;
            continue;
        }

        if(side != "L" && side != "R")
        {
            std::cerr << "[LinearTimeCorrection] Invalid DUT side in " << filename << ": " << line << std::endl;

            ++nBadLines;
            continue;
        }

        if(tacID < 0)
        {
            std::cerr << "[LinearTimeCorrection] Invalid DUT TAC ID in " << filename << ": " << line << std::endl;

            ++nBadLines;
            continue;
        }

        if(!std::isfinite(parameters.xmin) ||
           !std::isfinite(parameters.xmax) ||
           !std::isfinite(parameters.scale) ||
           !std::isfinite(parameters.offset))
        {
            std::cerr << "[LinearTimeCorrection] Non-finite DUT parameter in " << filename << ": " << line << std::endl;

            ++nBadLines;
            continue;
        }

        if(parameters.xmax <= parameters.xmin)
        {
            std::cerr<< "[LinearTimeCorrection] Invalid DUT range in "<< filename<< ": xmin="<< parameters.xmin<< " xmax=" << parameters.xmax<< std::endl;

            ++nBadLines;
            continue;
        }

        const DUTKey key = std::make_tuple(threshold,bar,side,tacID);

        dutMap_[key] = parameters;
        ++nLoaded;
    }

    fin.close();

    std::cout << "[LinearTimeCorrection] DUT threshold " << threshold << ": loaded " << nLoaded << " constants from " << filename;

    if(nBadLines > 0)
    {
        std::cout << " (" << nBadLines << " bad lines)";
    }

    std::cout << std::endl;

    return nBadLines == 0;
}


// ============================================================================
// REF calibration loading
// ============================================================================

bool LinearTimeCorrection::LoadREF(const std::string& directory)
{
    const std::vector<int> thresholds ={7, 8, 9, 10, 11, 12, 13, 18, 25, 32};

    bool ok = true;
    for(const int threshold : thresholds)
    {
        std::stringstream filename;

        filename << directory << "/REF_linearCorrection_th";

        if(threshold < 10)
            filename << "0";

        filename
            << threshold
            << ".txt";

        if(!LoadSingleREFFile(filename.str(), threshold))
            ok = false;
    }

    std::cout  << "[LinearTimeCorrection] Loaded " << refMap_.size() << " REF calibration constants." << std::endl;
    return ok;
}

//------------------------------------------------------------------------------------------------------------------------


bool LinearTimeCorrection::LoadSingleREFFile( const std::string& filename,int threshold)
{
    std::ifstream fin(filename);

    if(!fin.is_open())
    {
        std::cerr<< "[LinearTimeCorrection] Cannot open REF file: "<< filename<< std::endl;
        return false;
    }

    std::string line;
    int nLoaded = 0;
    int nBadLines = 0;

    while(std::getline(fin, line))
    {
        if(line.empty())
            continue;

        if(line[0] == '#')
            continue;

        std::stringstream ss(line);

        std::string side;
        int tacID;

        LinearCorrection parameters;

        // Expected REF format:
        //
        // side tacID xmin xmax scale offset
        if(!(ss >> side
                >> tacID
                >> parameters.xmin
                >> parameters.xmax
                >> parameters.scale
                >> parameters.offset))
        {
            std::cerr<< "[LinearTimeCorrection] Bad REF line in "<< filename<< ": "<< line<< std::endl;
            ++nBadLines;
            continue;
        }

        if(side != "L" && side != "R")
        {
            std::cerr<< "[LinearTimeCorrection] Invalid REF side in "<< filename<< ": "<< line << std::endl;
            ++nBadLines;
            continue;
        }

        if(tacID < 0)
        {
            std::cerr<< "[LinearTimeCorrection] Invalid REF TAC ID in "<< filename<< ": "<< line<< std::endl;
            ++nBadLines;
            continue;
        }

        if(!std::isfinite(parameters.xmin) ||
           !std::isfinite(parameters.xmax) ||
           !std::isfinite(parameters.scale) ||
           !std::isfinite(parameters.offset))
        {
            std::cerr<< "[LinearTimeCorrection] Non-finite REF parameter in "<< filename<< ": "<< line<< std::endl;
            ++nBadLines;
            continue;
        }

        if(parameters.xmax <= parameters.xmin)
        {
            std::cerr<< "[LinearTimeCorrection] Invalid REF range in "<< filename<< ": xmin="<< parameters.xmin<< " xmax="<< parameters.xmax<< std::endl;
            ++nBadLines;
            continue;
        }

        const REFKey key =std::make_tuple(threshold,side,tacID);
        refMap_[key] = parameters;
        ++nLoaded;
    }

    fin.close();
    std::cout<< "[LinearTimeCorrection] REF threshold "<< threshold<< ": loaded "<< nLoaded<< " constants from " << filename;

    if(nBadLines > 0)
    {
        std::cout<< " ("<< nBadLines<< " bad lines)";
    }

    std::cout << std::endl;
    return nBadLines == 0;
}


// ============================================================================
// DUT time correction
// ============================================================================

long long LinearTimeCorrection::CorrectTimeDUT(long long time,float qT1,int threshold,int bar,const std::string& side,int tacID) const
{
    const DUTKey key = std::make_tuple(threshold,bar,side,tacID);
    const auto it = dutMap_.find(key);

    if(it == dutMap_.end())
    {
        static int nMissingWarnings = 0;

        if(nMissingWarnings < 20)
        {
            std::cerr<< "[LinearTimeCorrection] Missing DUT calibration: "<< "th=" << threshold<< " bar=" << bar<< " side=" << side<< " tac=" << tacID<< std::endl;
            ++nMissingWarnings;
        }

        return time;
    }

    const LinearCorrection& parameters = it->second;
    const double originalQT1 = static_cast<double>(qT1);

    if(!std::isfinite(originalQT1))
    {
        static int nInvalidWarnings = 0;
        if(nInvalidWarnings < 20)
        {
            std::cerr<< "[LinearTimeCorrection] Invalid DUT qT1: "<< "qT1=" << qT1 << " th=" << threshold << " bar=" << bar << " side=" << side << " tac=" << tacID << std::endl;
            ++nInvalidWarnings;
        }
        return time;
    }

    // The coefficients were determined from the qT1 interval
    // [xmin,xmax].
    //
    // A small numerical tolerance is allowed at the edges.
    if(originalQT1 < parameters.xmin - kRangeTolerance || originalQT1 > parameters.xmax + kRangeTolerance)
    {
        static int nRangeWarnings = 0;

        if(nRangeWarnings < 20)
        {
            std::cerr
                << "[LinearTimeCorrection] DUT qT1 outside range: "
                << "value=" << originalQT1
                << " range=["
                << parameters.xmin
                << ", "
                << parameters.xmax
                << "]"
                << " th=" << threshold
                << " bar=" << bar
                << " side=" << side
                << " tac=" << tacID
		<< std::endl;

            ++nRangeWarnings;
        }

        //return time;
    }

    // Linear transformation applied only to qT1:
    //
    // qT1Corrected = scale*qT1 + offset
    const double correctedQT1 = parameters.scale * originalQT1 + parameters.offset;

    if(!std::isfinite(correctedQT1))
    {
        static int nCorrectedWarnings = 0;
        if(nCorrectedWarnings < 20)
        {
            std::cerr << "[LinearTimeCorrection] Invalid corrected DUT qT1: "<< "qT1=" << originalQT1<< " corrected=" << correctedQT1<< " scale=" << parameters.scale<< " offset=" << parameters.offset<< std::endl;

            ++nCorrectedWarnings;
        }
        return time;
    }

    // PETsys reconstruction:
    //
    // oldTime = rawTime - (qT1+t0)*6250
    //
    // The new correction modifies only qT1:
    //
    // newTime = rawTime - (qT1Corrected+t0)*6250
    //
    // Hence:
    //
    // newTime = oldTime + (qT1-qT1Corrected)*6250
    
    //const double correctedTime = static_cast<double>(time) + (originalQT1 - correctedQT1) * kTimeScale;
    //return std::llround(correctedTime);
    
    const double deltaTimeCorrectionPs = (originalQT1-correctedQT1)*6250.0;
 
    return time + std::llround(deltaTimeCorrectionPs);
}


// ============================================================================
// REF time correction
// ============================================================================

long long LinearTimeCorrection::CorrectTimeREF(
    long long time,
    float qT1,
    int threshold,
    const std::string& side,
    int tacID) const
{
    const REFKey key = std::make_tuple(threshold,side,tacID);
    const auto it = refMap_.find(key);

    if(it == refMap_.end())
    {
        static int nMissingWarnings = 0;
        if(nMissingWarnings < 20)
        {
            std::cerr
                << "[LinearTimeCorrection] Missing REF calibration: "
                << "th=" << threshold
                << " side=" << side
                << " tac=" << tacID
                << std::endl;

            ++nMissingWarnings;
        }
        return time;
    }

    const LinearCorrection& parameters = it->second;

    const double originalQT1 = static_cast<double>(qT1);

    if(!std::isfinite(originalQT1))
    {
        static int nInvalidWarnings = 0;
        if(nInvalidWarnings < 20)
        {
            std::cerr
                << "[LinearTimeCorrection] Invalid REF qT1: "
                << "qT1=" << qT1
                << " th=" << threshold
                << " side=" << side
                << " tac=" << tacID
                << std::endl;

            ++nInvalidWarnings;
        }
        return time;
    }

    if(originalQT1 < parameters.xmin - kRangeTolerance || originalQT1 > parameters.xmax + kRangeTolerance)
    {
        static int nRangeWarnings = 0;
        if(nRangeWarnings < 20)
        {
            std::cerr
                << "[LinearTimeCorrection] REF qT1 outside range: "
                << "value=" << originalQT1
                << " range=["
                << parameters.xmin
                << ", "
                << parameters.xmax
                << "]"
                << " th=" << threshold
                << " side=" << side
                << " tac=" << tacID
                << std::endl;

            ++nRangeWarnings;
        }
        //return time;
    }

    const double correctedQT1 = parameters.scale * originalQT1 + parameters.offset;

    if(!std::isfinite(correctedQT1))
    {
        static int nCorrectedWarnings = 0;
        if(nCorrectedWarnings < 20)
        {
            std::cerr
                << "[LinearTimeCorrection] Invalid corrected REF qT1: "
                << "qT1=" << originalQT1
                << " corrected=" << correctedQT1
                << " scale=" << parameters.scale
                << " offset=" << parameters.offset
                << std::endl;

            ++nCorrectedWarnings;
        }
        return time;
    }
 
    //const double correctedTime = static_cast<double>(time) + (originalQT1 - correctedQT1) * kTimeScale;

    //return std::llround(correctedTime);
        
    const double deltaTimeCorrectionPs_REF = (originalQT1-correctedQT1)*6250.0;

    return time + std::llround(deltaTimeCorrectionPs_REF);
}


