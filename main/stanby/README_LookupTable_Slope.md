slopeLookupCharacterization

Purpose

Derive a channel-by-channel calibration of the average pulse slope as a function of signal energy from a dedicated calibration data sample.

For each (bar, side, ith2, Vov) the module computes the event-by-event slope

S = DeltaI / TBT_raw, with DeltaI = 0.313 * (ith2 - ith1) in microampere and TBT_raw = t2 - t1 in ns.

The TBT channel-centering offset is intentionally not used in the slope denominator.

Input

The module reads Output.refFileName, i.e. the ROOT file produced by refCharacterization. It reuses:

the corrected data_* event trees;

the ranges tree;

the same PassSelection logic used in the step-2 analysis;

optionally the same TCoarse-transition rejection used in the current slope study.

Nominal LUT

For each energy bin the module projects the slope distribution and extracts the Gaussian-core mean. The discrete lookup table is therefore

E_i -> S_LUT(E_i).

The output also stores the raw mean, raw RMS, Gaussian sigma and all statistical errors for QA.

A linear parametrization is then fitted:

S_LUT(E) = p0 + p1 * E.

The discrete LUT points are saved even if the linear fit fails.

Outputs

ROOT

Configured with Output.slopeLookupFileName.

Contains:

slopeLookupPoints TTree;

slopeLookupFits TTree;

slopeLookupConfiguration metadata;

per-channel ROOT directories barXX/L(or R)/thYY/ containing:

h2_slopeVsEnergy_*;

p1_slopeVsEnergy_* (RMS error option for visualization);

g_slopeLookup_*;

f_slopeLookupLinear_* when the fit succeeds;

g_slopeLookupResidual_* when the fit succeeds.

Text payloads

Output.slopeLookupPointsFileName: discrete LUT points;

Output.slopeLookupFitFileName: linear fit parameters.

The fit payload has the form

bar side ith2 Vov nPoints fitEmin fitEmax p0 p0Error p1 p1Error chi2 ndf chi2ndf.

Plots

Configured with Output.slopeLookupPlotDir and organized as

barXX/L(or R)/thYY/.

For each channel/threshold:

slope-vs-energy TH2 + TProfile + Gaussian-mean LUT points + linear fit;

LUT residuals with respect to the linear parametrization.

New configuration block

See the supplied moduleCharacterization_PKU_AA_config83_Vov3.00_T18C_slopeLookup.cfg.

Recommended starting values:

energyBins 50 over 0--1024 ADC (~20.5 ADC/bin);

minEntriesPerEnergyBin 100;

gaussianFitNSigma 1.5;

fitEnergyMax 940;

vthList 11 12 13 18 25 32.

Intended workflow

Calibration sample:

moduleCharacterization_step1 -> refCharacterization -> slopeLookupCharacterization

Validation sample:

moduleCharacterization_step1 -> refCharacterization -> moduleCharacterization_withRef_step2, with the frozen slope-LUT calibration loaded from the independent calibration sample.

Build integration

Place slopeLookupCharacterization.cpp alongside the existing analysis executables and add it to the build system in the same way as refCharacterization.cpp. The build configuration itself was not supplied, so no Makefile/CMake target is included here.
