#ifndef LinearTimeCorrection_h
#define LinearTimeCorrection_h

#include <map>
#include <string>
#include <tuple>


struct LinearCorrection
{
    double xmin;
    double xmax;
    double scale;
    double offset;
};


class LinearTimeCorrection
{
public:

    LinearTimeCorrection();

    // Load linear-correction files
    bool LoadDUT(const std::string& directory);
    bool LoadREF(const std::string& directory);

    // Correct DUT time by applying the linear transformation
    // only to qT1.
    long long CorrectTimeDUT(
        long long time,
        float qT1,
        int threshold,
        int bar,
        const std::string& side,
        int tacID) const;

    // Correct REF time by applying the linear transformation
    // only to qT1.
    long long CorrectTimeREF(
        long long time,
        float qT1,
        int threshold,
        const std::string& side,
        int tacID) const;


private:

    typedef std::tuple<int, int, std::string, int> DUTKey;
    typedef std::tuple<int, std::string, int> REFKey;

    std::map<DUTKey, LinearCorrection> dutMap_;
    std::map<REFKey, LinearCorrection> refMap_;

    bool LoadSingleDUTFile(
        const std::string& filename,
        int threshold);

    bool LoadSingleREFFile(
        const std::string& filename,
        int threshold);
};

#endif


