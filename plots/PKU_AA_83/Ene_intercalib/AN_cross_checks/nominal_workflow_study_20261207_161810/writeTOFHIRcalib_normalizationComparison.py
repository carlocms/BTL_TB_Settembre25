#!/usr/bin/env python3
from utils import *
import numpy as np

def clone(h, name, reset=False):
    o=h.Clone(name); o.SetDirectory(0)
    if reset: o.Reset(); o.GetListOfFunctions().Clear()
    o.GetXaxis().SetRange(0,0)
    return o


def from_events(template, name, energies):
    h=clone(template,name,True)
    # FillN expects contiguous doubles and weights. Energies are floats in step1.
    vals=np.ascontiguousarray(energies,dtype=np.float64)
    for start in range(0,len(vals),200000):
        x=vals[start:start+200000]; w=np.ones(len(x),dtype=np.float64)
        h.FillN(len(x),x,w)
    return h


def contents(h):
    return np.array([h.GetBinContent(i) for i in range(h.GetNbinsX()+2)])


def read_events(tree):
    # TTree::Draw uses TTreeFormula; no dependence on the old vth1 member.
    # Prefer qualified names, with fallback for split leaf layouts.
    fields=None
    for expr in ('event.energyL:event.energyR','energyL:energyR'):
        if tree.Draw(expr,'','goff',1,0)==1:
            fields=expr; break
    if fields is None: raise RuntimeError(f'Cannot read energyL/R in {tree.GetName()}')
    n=int(tree.GetEntries()); parts=[[],[]]; chunk=200000
    tree.SetEstimate(chunk+1)
    for start in range(0,n,chunk):
        size=min(chunk,n-start)
        got=int(tree.Draw(fields,'','goff',size,start))
        if got!=size: raise RuntimeError(f'{tree.GetName()}: selected {got} / {size} entries')
        for j,buf in enumerate((tree.GetV1(),tree.GetV2())):
            try:
                buf.reshape((got,))
                vals=np.array(buf,dtype=np.float64,copy=True)
                if vals.shape != (got,): raise ValueError('Unexpected Draw buffer shape')
            except (AttributeError, TypeError, ValueError):
                vals=np.fromiter((buf[i] for i in range(got)),dtype=np.float64,count=got)
            parts[j].append(vals)
    x,y=(np.concatenate(p) for p in parts)
    if not np.isfinite(x).all() or not np.isfinite(y).all(): raise ValueError('Nonfinite tree energies')
    return x,y



ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptFit(0)
ROOT.gErrorIgnoreLevel = ROOT.kWarning

# -------------------------------------------------------
# YOUR PATHS
eos_path = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis"
outdir_base = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/Ene_intercalib/AN_cross_checks/nominal_workflow_study_20261207_161810"
# ------------------------------------------------------- 

# ------- parser -------
parser = argparse.ArgumentParser(description="Energy spectra calibration")
parser.add_argument("-i", "--inputFile", required=True, type=str, help="Input ROOT file")
parser.add_argument("-o", "--outFolder", required=False,default=None, type=str, help="Output folder. default=input name")
parser.add_argument("-sm", "--sensorModuleID", required=True, type=str, help="Sensor module ID for QAQC calibrations (e.g. 32110020000691)")
parser.add_argument("--minEnergy", required=True, type=str, help="minEnergy config file name")
parser.add_argument("--drawCalib", required=False, action="store_true", help="Produce calibration plots vs bar")
parser.add_argument("--writeOutFile", required=False, action="store_true", help="Write output file with corrected energy spectra")
parser.add_argument("--drawComparison", required=False, action="store_true", help="Draw comparison: raw vs LO vs LO+TOFHIR")
parser.add_argument("--fitCheck", required=False, action="store_true", help="Check energy spectrum fit")
parser.add_argument("--drawMPVvsBar", required=False, action="store_true", help="Draw MPV vs bar at different calibration stages")
parser.add_argument("--method", choices=("histogram", "event_by_event"),
                    default="histogram", help="Method of applying the LO correction")
parser.add_argument("--normalization", choices=("global", "separated_side"),
                    default="global", help="Reference mean over all channels or each side")
args = parser.parse_args()
if args.writeOutFile or args.drawComparison or args.drawMPVvsBar or args.drawCalib:
    parser.error("For this comparison use --fitCheck; the legacy spectrum-output options are not supported.")
if args.method == "event_by_event":
    if ROOT.gSystem.Load("./lib/libTBStudies.so") < 0:
        raise RuntimeError("Cannot load ./lib/libTBStudies.so")
input_file = args.inputFile
sensor_module_id = args.sensorModuleID
if args.outFolder is None:
    args.outFolder = args.method + "_" + args.normalization + "_diagnostics"

# -- directories
inputdir = f"{eos_path}/plots"
outdir = f"{outdir_base}/{args.outFolder}"
os.makedirs(outdir, exist_ok=False)
if args.fitCheck:
    outdir_check = f"{outdir}/fit_check"
    os.makedirs(outdir_check, exist_ok=True)

# -- csv files
LO_csv = "/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/Ene_intercalib/AN_cross_checks/nominal_workflow_study_20261207_161810/LO_global.csv"
TOFHIR_csv = f"{outdir}/TOFHIR_calibration_factors.csv"
TOFHIR_LO_csv = f"{outdir}/TOFHIR_LO_calibration_factors.csv"
# -- min energy values for the fit range 
minEnergy_txt = f"{eos_path}/cfg/minEnergies_{args.minEnergy}.txt"
min_energy_dict = read_min_energy(minEnergy_txt)

# ------------------------------------------------------- 
# STEP 1: get LO calibration from csv 
# -------------------------------------------------------
if not os.path.exists(LO_csv):
    print("[ERROR] LO csv file not found:", LO_csv)
    sys.exit(0)
LO_df = pd.read_csv(LO_csv)
calib_LO = LO_df.set_index(["bar","side"])["calib"].to_dict()
# Both normalizations use the same QA/QC measurements.
# From C_global = mean_LO_global / LO_ch, the side scale is
# mean_side(1/C_global) = mean_LO_side / mean_LO_global.
expected_channels = {(b, side) for b in range(16) for side in ("L", "R")}
if len(LO_df) != 32 or set(calib_LO) != expected_channels:
    raise ValueError("Expected one LO factor for each of the 32 channels")
if not all(np.isfinite(c) and c > 0 for c in calib_LO.values()):
    raise ValueError("LO factors must be finite and positive")
if args.normalization == "separated_side":
    for side in ("L", "R"):
        keys = [(b, side) for b in range(16)]
        scale = sum(1.0 / calib_LO[k] for k in keys) / len(keys)
        print(f"[INFO] LO side/global scale {side}: {scale:.12f}")
        for k in keys:
            calib_LO[k] *= scale
with open(f"{outdir}/LO_calibration_factors.csv", "w", newline="") as lo_file:
    writer = csv.writer(lo_file)
    writer.writerow(["bar", "side", "calib"])
    for (bar, side), val in sorted(calib_LO.items()):
        writer.writerow([bar, side, val])

print(f"[INFO] LO calibration factors extracted")

# -------------------------------------------------------
# STEP 2: fit energy calibrated spectra with a Landau fit
# ------------------------------------------------------- 
# -- read energy spectra from moduleChar_step1 file
# -- apply LO calibration factors 
h_energy_raw = {}
h_energy = {}
failed_keys = []
raw_checks = []
fit_rows = []
event_cache = {}
bars, sides, Vovs, thresholds = set(), set(), set(), set()
f = ROOT.TFile.Open("/eos/home-c/cgiraldi/MTD/TB_CERN_Sep25/Lab5015Analysis/plots/PKU_AA_83/Ene_intercalib/AN_cross_checks/moduleCharacterization_step1_PKU_AA_config83_raw.root")
for key_obj in f.GetListOfKeys():
    name = key_obj.GetName()
    if not name.startswith("h1_energy_bar"):
        continue
    parts = name.split("_")
    bar = int(parts[2][3:5])
    side = parts[2][5:]  # L or R
    vov = float(parts[3][3:])
    thr = int(parts[4][2:])
    bars.add(bar)
    sides.add(side)
    Vovs.add(vov)
    thresholds.add(thr)
    h = f.Get(name).Clone()
    h.SetDirectory(0)
    if h.GetEntries()<10:
        print(f"[WARNING] Less than 10 events in {name}")
        failed_keys.append((bar, side, vov, thr))
        continue
    h_energy_raw[(bar, side, vov, thr)] = h.Clone()
    h_energy_raw[(bar, side, vov, thr)].SetDirectory(0)
    h_calib = h.Clone()
    if "L-R" != side:
        h_calib.Reset()
        if args.method == "histogram":
            h_calib = correct_histogram_x(h, p0=0, p1=calib_LO[(bar,side)], new_name=f"{h.GetName()}_LOcalib")
        else:
            tree_name = f"data_bar{bar:02d}L-R_Vov{vov:.2f}_th{thr:02d}"
            # Step1 may use an unpadded threshold in its object names.
            if tree_name not in event_cache:
                tree = f.Get(tree_name)
                if not tree:
                    tree = f.Get(f"data_bar{bar:02d}L-R_{parts[3]}_{parts[4]}")
                if not tree:
                    raise RuntimeError(f"Missing TTree {tree_name}")
                event_cache[tree_name] = dict(zip(("L","R"), read_events(tree)))
            x = event_cache[tree_name][side]
            # Verify the original spectrum, including underflow and overflow.
            rebuilt = from_events(h, name + "_raw_rebuilt", x)
            delta = float(np.abs(contents(h)-contents(rebuilt)).sum())
            entries_delta = float(h.GetEntries()-len(x))
            if delta > 0.01 or abs(entries_delta) > 0.01:
                raise RuntimeError(f"Raw mismatch {name}: bin difference={delta}, entry difference={entries_delta}")
            # Match the nominal remap, which loops only over ordinary raw bins.
            mask = (x >= h.GetXaxis().GetXmin()) & (x < h.GetXaxis().GetXmax())
            selected = x[mask]
            raw_checks.append([bar, side, vov, thr, len(x), len(selected), delta, entries_delta])
            if len(selected) < 10:
                print(f"[WARNING] Less than 10 in-range events in {name}")
                failed_keys.append((bar,side,vov,thr))
                continue
            h_calib = from_events(h, name + "_LOcalib_evt", selected * calib_LO[(bar,side)])
    h_energy[(bar, side, vov, thr)] = h_calib
    h_energy[(bar, side, vov, thr)].SetDirectory(0)
f.Close()
event_cache.clear()
if args.method == "event_by_event":
    with open(f"{outdir}/raw_checks.csv", "w", newline="") as checks_file:
        writer = csv.writer(checks_file)
        writer.writerow(["bar","side","vov","th","tree_entries","selected_entries","l1_bin_difference","entry_difference"])
        writer.writerows(raw_checks)
print("[INFO] Energy calibrated per LO variations")
bars = sorted(bars)
sides = sorted(sides)
Vovs = sorted(Vovs)
thresholds = sorted(thresholds)

# -- fit Landau MPV for channel intercalibrations
mpv_l = {}
# loop over energy histograms corrected for LO variations
for key,h in h_energy.items():
    bar, side, vov, thr = key
    if "L-R" == side:
        continue
    h_clone = h.Clone()
    f_landau, result = fit_landau_langaus(h_clone, min_energy_dict[(bar,vov)], 850, landau_only=True)
    if result is None:
        print(f"[WARNING] Fit failed for {key}")
        failed_keys.append(key)
        continue
    mpv_l[key] = result["landau_mpv"]
    fit_rows.append([bar, side, vov, thr, args.method,
                     h_energy_raw[key].GetEntries(),
                     h.Integral(), h.GetBinContent(0), h.GetBinContent(h.GetNbinsX()+1),
                     sum(h.GetBinContent(i) < 0 for i in range(1,h.GetNbinsX()+1)),
                     h.GetNbinsX() // h_clone.GetNbinsX(),
                     min_energy_dict[(bar,vov)], 850,
                     result["landau_mpv"], result["landau_mpv_err"],
                     result["landau_width"], result["landau_width_err"],
                     f_landau.GetChisquare(), f_landau.GetNDF()])
    # ------------------------------------------------------- 
    # optional : check fit
    # -------------------------------------------------------
    if args.fitCheck:
        c = ROOT.TCanvas("c","c",800,600)
        h_clone.SetLineColor(ROOT.kBlue)
        h_clone.GetXaxis().SetTitle("Energy")
        h_clone.GetYaxis().SetTitle("Entries")
        h_clone.Draw("hist")
        f_landau.SetLineColor(2)
        f_landau.Draw("same")
        legend = ROOT.TLegend(0.55, 0.7, 0.92, 0.92)
        legend.SetBorderSize(0)
        legend.SetFillStyle(0)
        legend.SetTextSize(0.045)
        legend.SetTextFont(42)
        legend_text = f"MPV = {mpv_l[key]:.2f}"
        legend.AddEntry(f_landau, legend_text, "l")
        legend.Draw("same")
        c.SaveAs(f"{outdir_check}/energy_fit_bar{bar:02d}{side}_vov{vov:.2f}_th{thr:02d}.png")
        del c
    del f_landau

# -------------------------------------------------------
# Save diagnostics without changing the nominal fitting function.
# The original utility discards the TFitResultPtr, so status/covariance are not available.
# -------------------------------------------------------
with open(f"{outdir}/fit_diagnostics.csv", "w", newline="") as diag_file:
    writer = csv.writer(diag_file)
    writer.writerow(["bar","side","vov","th","method","raw_entries",
                     "lo_integral","lo_underflow","lo_overflow","negative_bins",
                     "rebin","fit_min","fit_max","mpv","mpv_err","width","width_err","chi2","ndf"])
    writer.writerows(fit_rows)

# -------------------------------------------------------
# STEP 3: once LO effects are factored out,
#         the only remaining effects are due to TOFHIR.
#         This is what we will call TOFHIRcalib.
# ------------------------------------------------------- 
# -- derive intercalibration over MPV mean    
calib_tofhir_only = {}
for vov in Vovs:
    for thr in thresholds:
        mpv_vals = []
        # mean computed on all channels
        for bar in bars:
            for side in ["L", "R"]:
                key = (bar, side, vov, thr)
                if key in mpv_l:
                    mpv_vals.append(mpv_l[key])        
        if len(mpv_vals)==0:
            print(f"[WARNING] No MPVs available for Vov={vov:.2f}, th={thr}. Skipping.")
            continue
        mean_mpv = sum(mpv_vals) / len(mpv_vals)
        mean_by_side = {}
        if args.normalization == "separated_side":
            for side in ("L", "R"):
                side_mpvs = [mpv_l[(bar, side, vov, thr)] for bar in bars
                             if (bar, side, vov, thr) in mpv_l]
                if side_mpvs:
                    mean_by_side[side] = sum(side_mpvs) / len(side_mpvs)
                else:
                    print(f"[WARNING] No MPVs for side {side}, Vov={vov:.2f}, th={thr}.")
        for bar in bars:
            for side in ["L", "R"]:
                key = (bar, side, vov, thr)
                if key in failed_keys:
                    calib_tofhir_only[key] = 1.0
                else:
                    if key in mpv_l:
                        target = mean_mpv if args.normalization == "global" else mean_by_side[side]
                        calib_tofhir_only[key] = target / mpv_l[key]
                    else:
                        print(f"[ERROR] Missing MPV for {key}")
                        calib_tofhir_only[key] = 1.0
                        failed_keys.append(key)

# -- save tofhir calibration factors to csv file
with open(TOFHIR_csv,"w",newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["bar","side","vov","th","calib"])
    for key,val in calib_tofhir_only.items():
        bar, side, vov, thr = key
        writer.writerow([bar, side, vov, thr, val])
print("[INFO] TOFHIR only calib factors saved to ", TOFHIR_csv)


# -------------------------------------------------------
# STEP 4: compute combined effect of TOFHIR+LO calibration
#         factors
# -------------------------------------------------------
calib_tofhir_lo = {}
for key, val in calib_tofhir_only.items():
    bar, side, vov, thr = key
    # average cannot be calibrated, it will be computed per event in step1
    if side == "L-R":
        continue
    if (bar, side) not in calib_LO:
        print("[ERROR] Missing ", bar, " -  ", side, " in LO calibration factors.")
        sys.exit(0)
    if key in failed_keys:
        calib_tofhir_lo[key] = 1.0
        continue
    calib_tofhir_lo[key] = val * calib_LO[(bar, side)]

# -- save to csv
with open(TOFHIR_LO_csv, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["bar","side","vov","th","calib"])
    for key, val in calib_tofhir_lo.items():
        bar, side, vov, thr = key
        writer.writerow([bar, side, vov, thr, val])
print("[INFO] TOFHIR+LO calibration factors saved to ", TOFHIR_LO_csv)

# -------------------------------------------------------
# optional : apply TOFHIR+LO calib and save to output file
# ------------------------------------------------------- 
if args.writeOutFile:
    f_out = ROOT.TFile(f"{inputdir}/energy_TOFHIR_LOcalib_{args.inputFile}.root","RECREATE")
    for key,h in h_energy.items():
        bar, side, vov, thr = key
        h_calib = h.Clone()
        if "L-R" != side:
            h_calib.Reset()
            h_calib = correct_histogram_x(h, p0=0, p1=calib_tofhir_lo[key], new_name=f"{h.GetName()}_TOFHIR_LOcalib")
        h_calib.Write()
    f_out.Close()
    print("[INFO] Calibrated energy spectra (TOFHIR+LO) saved in:", f_out.GetName())

# -------------------------------------------------------
# optional : draw TOFHIR calibrations
# ------------------------------------------------------- 
if args.drawCalib:
    plot_TOFHIR_calibration(TOFHIR_csv)

# ------------------------------------------------------- 
# optional : draw comparison energy spectra
# -------------------------------------------------------
if args.drawComparison:
    outdir_check = f"{outdir}/calibration_check"
    os.makedirs(outdir_check, exist_ok=True)
    for key,h_lo in h_energy.items():
        bar, side, vov, thr = key
        if side == "L-R":
            continue
        h_raw = h_energy_raw[key].Clone()
        h_localib = h_lo.Clone()
        h_tof = correct_histogram_x(h_raw, p0=0, p1=calib_tofhir_only[key], new_name=f"{h_lo.GetName()}_TOFHIRcalib")
        h_tofcalib = h_tof.Clone()
        h_tof_lo = correct_histogram_x(h_raw, p0=0, p1=calib_tofhir_lo[key], new_name=f"{h_lo.GetName()}_TOFHIR_LOcalib")
        h_tof_localib = h_tof_lo.Clone()

        integral = h_raw.Integral()
        rebin = get_rebin_factor(integral)
        h_raw.Rebin(rebin)
        h_localib.Rebin(rebin)
        h_tofcalib.Rebin(rebin)
        h_tof_localib.Rebin(rebin)
        
        c = ROOT.TCanvas("c","c",800,600)
        h_raw.SetLineColor(cms_colors[0])
        h_localib.SetLineColor(cms_colors[1])
        h_tofcalib.SetLineColor(cms_colors[2])
        h_tof_localib.SetLineColor(cms_colors[3])
        
        h_raw.GetXaxis().SetTitle("Energy")
        h_raw.GetYaxis().SetTitle("Entries")
        h_raw.Draw("hist")
        h_localib.Draw("hist same")
        h_tofcalib.Draw("hist same")
        h_tof_localib.Draw("hist same")
        
        leg = ROOT.TLegend(0.55,0.7,0.92,0.92)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.AddEntry(h_raw,"Raw","l")
        leg.AddEntry(h_localib,"LO calib","l")
        leg.AddEntry(h_tofcalib,"TOFHIR calib","l")
        leg.AddEntry(h_tof_localib,"TOFHIR+LO calib","l")
        leg.Draw()
        c.SaveAs(f"{outdir_check}/energy_bar{bar:02d}{side}_vov{vov:.2f}_th{thr:02d}.png")
        del c

# -------------------------------------------------------
# optional : draw MPV vs bar at different calibration stages
# -------------------------------------------------------
# -- MPV vs bar plots
if args.drawMPVvsBar:
    outdir_mpv = f"{outdir}/mpv_vs_bar"
    os.makedirs(outdir_mpv, exist_ok=True)
    # --- raw energy (no calibrations)
    mpv_raw = {}
    mpv_tof = {}
    mpv_lo = {}
    mpv_tof_lo = {}
    for key, h in h_energy_raw.items():
        bar, side, vov, thr = key
        if side == "L-R":
            continue
        h_clone = h.Clone()
        _,result = fit_landau_langaus(h_clone, min_energy_dict[(bar,vov)], 850, landau_only=True)
        mpv_raw[key] = result["landau_mpv"]
        mpv_tof[key] = mpv_raw[key]*calib_tofhir_only[key]
        mpv_lo[key] = mpv_raw[key]*calib_LO[(bar,side)]
        mpv_tof_lo[key] = mpv_raw[key]*calib_tofhir_lo[key]
        
    for vov in Vovs:
        for thr in thresholds:
            for side in ["L","R"]:
                c = ROOT.TCanvas("c","c",600,500)
                g_raw = ROOT.TGraph()
                g_tof = ROOT.TGraph()
                g_lo = ROOT.TGraph()
                g_tof_lo = ROOT.TGraph()
                for bar in bars:
                    key = (bar, side, vov, thr)
                    if key not in mpv_raw or key not in mpv_tof or key not in mpv_lo or key not in mpv_tof_lo:
                        continue
                    g_raw.SetPoint(g_raw.GetN(), bar, mpv_raw[key])
                    g_tof.SetPoint(g_tof.GetN(), bar, mpv_tof[key])
                    g_lo.SetPoint(g_lo.GetN(), bar, mpv_lo[key])
                    g_tof_lo.SetPoint(g_tof_lo.GetN(), bar, mpv_tof_lo[key])
                # style
                g_raw.SetLineColor(cms_colors[0])
                g_tof.SetLineColor(cms_colors[1])
                g_lo.SetLineColor(cms_colors[2])
                g_tof_lo.SetLineColor(cms_colors[3])

                g_raw.SetMarkerColor(cms_colors[0])
                g_tof.SetMarkerColor(cms_colors[1])
                g_lo.SetMarkerColor(cms_colors[2])
                g_tof_lo.SetMarkerColor(cms_colors[3])

                g_raw.SetMarkerStyle(20)
                g_tof.SetMarkerStyle(21) 
                g_lo.SetMarkerStyle(22)
                g_tof_lo.SetMarkerStyle(23)
                
                g_raw.SetTitle(f"{side} - Vov={vov} thr={thr};bar;MPV")
                g_raw.GetYaxis().SetRangeUser(150,550)
                g_raw.Draw("APL")
                g_lo.Draw("PL same")
                g_tof.Draw("PL same")
                g_tof_lo.Draw("PL same")

                leg = ROOT.TLegend(0.55,0.7,0.92,0.92)
                leg.SetBorderSize(0)
                leg.SetFillStyle(0)

                leg.AddEntry(g_raw,"Raw","lp")
                leg.AddEntry(g_tof,"TOFHIR calib","lp")
                leg.AddEntry(g_lo,"LO calib","lp")
                leg.AddEntry(g_tof_lo,"TOFHIR + LO calib","lp")
                leg.Draw()
                c.SaveAs(f"{outdir_mpv}/mpv_vs_bar_{side}_vov{vov:.2f}_th{thr:02d}.png")
                del c


if len(failed_keys)>1:
    print("\n\n =============================\n ------- Failed keys --------- \n =============================\n")
    for k in failed_keys:
        print(f"   {k}")
    print("\n ============================= \n")
