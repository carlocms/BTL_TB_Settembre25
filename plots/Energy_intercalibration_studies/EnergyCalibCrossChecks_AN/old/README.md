# Energy intercalibration cross-checks — AN

Independent study for the current `Lab5015Analysis` workflow. Do not replace `macros/utils.py`, `writeTOFHIRcalib.py`, the timing executables, or any nominal calibration files. The supplied Python driver replaces the need to compile the old `module_intercalib.cpp` for these two comparisons. It reads only the DUT energies from the current TTree (whose class is `ModuleEventWithRefClass`, with member `vth`, not `vth1`). All output paths must be new. No step 2/3 is needed.

## Run on LXPLUS

Extract the ZIP in `Lab5015Analysis/plots/Energy_intercalibration_studies/` (it contains the directory `EnergyCalibCrossChecks_AN`). Work from the repository root:

```bash
cd /eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis
source scripts/setup.sh
S=plots/Energy_intercalibration_studies/EnergyCalibCrossChecks_AN
D=plots/PKU_AA_83/Ene_intercalib/AN_cross_checks
python3 -c 'import ROOT,numpy; print(ROOT.gROOT.GetVersion(),numpy.__version__)'
python3 "$S/tests/test_numerics.py"
```

If ROOT reports missing XRootD `.so.3`, use the environment fix already checked on LXPLUS; do not replace system symlinks. `lib/libTBStudies.so` must match the current step1 dictionary. Compile the current step1 with `make -j4 bin/moduleCharacterization_step1.exe` if required.

### 1. Raw input

Prefer the original raw step1 ROOT file and its actual cfg if recovered. Otherwise create a new one. The example deliberately disables a fixed REF coincidence (the historical choice is not known); keep the current vetoOtherBars and other settings. If the historical cfg required coincidence, reproduce that selection instead (`--coincidence yes` retains the base cfg's channel numbers). Do not assume REF bar 7 for energy calibration. With coincidence disabled, `saveRefInfo=0` avoids reading absent REF channels.

```bash
python3 "$S/prepare_raw_cfg_AN.py" \
  --base cfg/moduleCharacterization_PKU_AA_config83_Vov3.00_T18C.cfg \
  --cfg cfg/moduleCharacterization_PKU_AA_config83_EnergyCalibChecks_raw.cfg \
  --root "$D/moduleCharacterization_step1_PKU_AA_config83_raw.root" \
  --runs 4176,4177 --coincidence no
CFG=cfg/moduleCharacterization_PKU_AA_config83_EnergyCalibChecks_raw.cfg
RAW="$D/moduleCharacterization_step1_PKU_AA_config83_raw.root"
./bin/moduleCharacterization_step1.exe "$CFG" > "$D/step1.log" 2>&1
```

The generated cfg disables both intercalibrations, retains veto and channel mapping, sets Vov=3 V, `Input.vth vth2`, `saveRefInfo 0`, and writes a new ROOT file. It leaves `Cuts.selectedVth=-1` because the supplied current step1 does not use this key. The calibration driver selects th12 by object name. Check step1 exit status and log before proceeding. If using an existing raw file, set RAW and CFG to its actual paths. The script checks raw calibration flags in the provided cfg but cannot prove that cfg was used to create the file.

### 2. LO from QA/QC

```bash
QAQC=/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/SMs_QAQC/module_32110020004436_analysis.root
python3 "$S/writeLOcalib_AN.py" --qaqc "$QAQC" --out "$D/LO"
```

Alternative if the QA/QC file is not accessible: use the already verified global LO CSV from the repository, not the combined factors. The separated factors follow exactly from the reciprocal of the global LO factors (up to rounding).

```bash
python3 "$S/writeLOcalib_AN.py" \
  --global-csv plots/PKU_AA_83/Ene_intercalib/DUT_PKU_AA/module_32110020004436_LO_calibration_factors.csv \
  --out "$D/LO"
```

Run only one of these commands for a given destination. Both produce `LO_global.csv/.txt`, `LO_separated_side.csv/.txt`, provenance and LO_input.csv.

### 3. Historical recipes

```bash
python3 "$S/energyIntercalibrationCrossChecks_AN.py" \
  --input "$RAW" --raw-cfg "$CFG" --lo-dir "$D/LO" \
  --min-energy cfg/minEnergies_PKU_AA_config83.txt \
  --vov 3.0 --threshold 12 --threshold-type 2 \
  --profile historical --historical-dir "$S/historical" \
  --out "$D/historical_th12"
```

Historical histogram: old `utils.py` bin-centre rule, old adaptive rebinning (thresholds from `calibration_utils.py` in Brach_Final), one Landau fit minE–850, no extra MIP selection. Historical event: raw average-energy Landau-derived MIP interval `[max/min fallback, min(2*MPV,940))`, matching `FindBin` semantics, 512 bins, first Landau fit 0–1000 then adaptive range (up to 940). The historical average-energy fit uses the C++ Landau part; the redundant preceding Gaussian is not run. Historical recipes are reproductions of algorithms, not a bit-identical port: stricter fit acceptance, PyROOT implementation, and no recovered original cfg/old exact dependency versions. Old hist remap can extrapolate negative bin weights and drops initial flows; preserved only for this profile, with diagnostics. The fit parameter called MPV is ROOT Landau location parameter (p1) in both old codes, not the mode. The mode is also exported. Raw tree and stored hist must match; no placeholder coefficients on failure.

### 4. Controlled comparison (recommended for interpretation in the note)

```bash
python3 "$S/energyIntercalibrationCrossChecks_AN.py" \
  --input "$RAW" --raw-cfg "$CFG" --lo-dir "$D/LO" \
  --min-energy cfg/minEnergies_PKU_AA_config83.txt \
  --vov 3.0 --threshold 12 --threshold-type 2 \
  --profile controlled --selection all --rebin 1 \
  --out "$D/controlled_th12"
```

Both methods use the same events, requiring both raw energies in [0,1024). `--selection all` imposes no further MIP cut; `--selection mip` applies the same historical MIP window to both. Raw selected spectra rebuilt from TTree match stored spectra before additional selection; the bin-based correction then operates on the selected histogram. Both use the same 512 bins, fixed rebin factor (default 1, can use 2 or 4 for low stats), same fit range [minE,850], same Landau function, seeds rule and fit constraints. Corrected histogram counts are interpolated only between bracketing bin centres, with nonnegative weights; true out-of-range corrected values go to flows. Near boundaries assign to edge bin. Histogram fit errors use approximate sqrt(content), without interpolation-induced bin correlations; uncertainty on the *difference* of calibration factors is not computed because the samples are correlated. Output MPV errors are fit-only. The controlled profile deliberately does not claim to reproduce old numbers.

### 5. Output and inspection

Each profile contains four folders `histogram/global`, `histogram/separated_side`, `event_by_event/global`, `event_by_event/separated_side`. Each has `TOFHIR_calibration_factors.csv/.txt` (the old C++ **RESIDUAL_TOFHIR**), `TOFHIR_LO_calibration_factors.csv/.txt` (combined), and LO CSV. The old C++ quantity `RESIDUAL_TOFHIR/LO` is intentionally omitted; not part of the note's definition. CSV columns match current `loadCalibrationMap`.

- `raw_checks.csv`: 48 comparisons (L, R, L-R for 16 bars), including flows; L1 difference must be zero within tolerance.
- `selection.csv`: 128 LO fits, counts, MIP ranges, status, covariance status, chi2 and negative bins.
- `fits.csv`: 512 fits (32 × four configurations × four stages: raw, LO, TOFHIR-only, combined). Combined and TOFHIR-only spectra always reconstructed from individual raw energies, even for hist-derived factors. Closure on same events is a self-consistency check, not independent validation.
- `spectra.root`: spectra and separately named TF1s, including rebinned fit spectra. Inspect any large chi2/ndf, flows or residuals before using for physics.
- `differences.csv`: signed absolute and relative differences (event minus hist divided by hist; separated minus global divided by global).
- `summary.csv`: arithmetic mean, population RMS (standard deviation around mean), max absolute; factors and percent differences by side.
- `historical_comparison.csv` (optional): reproduction vs three recovered TXT files, with TOFHIR event coefficient reconstructed as old combined event divided by old LO (old combined hist / old TOFHIR hist). This comparison is only relevant for the historical conditions.
- `plots/*.pdf` and `.png`: CMS-style comparison plots, relative differences, refitted MPV L/R in the two modes on a common y range and MPV ratios. Coefficient points have no invented errors; MPV error bars are statistical fit errors. The two data sets are correlated.
- `settings.json`, `raw_input.cfg`, `SUCCESS`: provenance and completion marker. `FAILED.txt` and partial CSVs when a study fails after opening output. Only use results from a directory with SUCCESS. Output directories cannot already exist; choose new ones for reruns.

For the note send `summary.csv`, `differences.csv`, `fits.csv`, `selection.csv`, `raw_checks.csv`, `historical_comparison.csv` (historical), and the PDFs: `TOFHIR_method_relativeDifference_global`, `LO_global_vs_side_relativeDifference_event_by_event`, `TOFHIR_global_vs_side_relativeDifference_event_by_event`, `MPV_global_calibration_LR_event_by_event`, `MPV_separated_side_calibration_LR_event_by_event`, optionally the corresponding MPV ratio plots. Do not directly use new factors in timing jobs before review.

## Validation

`tests/test_numerics.py` checks algebra, complete channel coverage, interpolation, recovered historic factors and rebin thresholds without ROOT. `tests/smoke_root.py` is an optional integration test on LXPLUS using the actual event class, synthetic data and the controlled path:

```bash
python3 "$S/tests/smoke_root.py" --out "$D/synthetic_smoke"
```

The smoke test is not a test-beam measurement and should never be used in the note. ROOT/PyROOT is not available in the preparation environment. Syntax and numerical tests were run, but ROOT fitting, drawing and actual EOS data processing remain to be verified on LXPLUS.
