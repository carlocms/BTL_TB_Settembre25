
# =====================================================
# ROOT environment
# =====================================================

source /cvmfs/sft.cern.ch/lcg/app/releases/ROOT/6.36.00/x86_64-almalinux9.5-gcc115-opt/bin/thisroot.sh

# =====================================================
# XRootD compatibility libraries
# =====================================================

export XROOTD_LIB=/cvmfs/sft.cern.ch/lcg/releases/xrootd/5.8.3-1e12b/x86_64-el9-gcc11-opt/lib64

export LD_LIBRARY_PATH="$XROOTD_LIB:$LD_LIBRARY_PATH"

# =====================================================
# Local analysis libraries
# =====================================================

export LD_LIBRARY_PATH=./lib:DynamicTTree/lib/:CfgManager/lib/:$LD_LIBRARY_PATH

export DYLD_LIBRARY_PATH=./lib:DynamicTTree/lib/:CfgManager/lib/:$DYLD_LIBRARY_PATH

export ROOT_INCLUDE_PATH=./interface:DynamicTTree/interface/:CfgManager/interface/:$ROOT_INCLUDE_PATH

