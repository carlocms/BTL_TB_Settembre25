#!/usr/bin/env python3
"""Derive TOFHIR-only and combined energy calibration constants from raw step1.

The nominal correct_histogram_x and fit_landau_langaus in macros/utils.py are
intentionally unchanged. The event method uses the same fit and normalization.
"""
import argparse
import json
import math
import re
from pathlib import Path
from collections import defaultdict

from writeLOcalib import (REPO, MODES, SIDES, channels, lo_filename, read_lo_csv,
                         write_csv, write_lo_csv, plot_factors)

HIST_RE = re.compile(r'^h1_energy_bar(\d+)(L|R)_Vov([0-9.]+)_th(\d+)$')
METHODS = ('histogram', 'event_by_event')


def resolve_input(value):
    # Full paths (including root:// URLs) or legacy step1 input name.
    if '://' in value:
        return value
    if value.endswith('.root') or '/' in value:
        return str(Path(value).expanduser().resolve())
    return str(REPO/'plots'/f'moduleCharacterization_step1_{value}.root')


def resolve_min_energy(value):
    if value.endswith('.txt') or '/' in value:
        return Path(value).expanduser().resolve()
    return REPO/'cfg'/f'minEnergies_{value}.txt'


def from_events(template, name, energies):
    import numpy as np
    h = template.Clone(name)
    h.SetDirectory(0)
    h.Reset()
    h.GetListOfFunctions().Clear()
    h.GetXaxis().SetRange(0, 0)
    vals = np.ascontiguousarray(energies, dtype=np.float64)
    for start in range(0, len(vals), 200000):
        x = vals[start:start+200000]
        h.FillN(len(x), x, np.ones(len(x), dtype=np.float64))
    return h


def contents(h):
    import numpy as np
    return np.array([h.GetBinContent(i) for i in range(h.GetNbinsX()+2)])


def read_events(tree):
    import numpy as np
    fields = None
    for expr in ('event.energyL:event.energyR', 'energyL:energyR'):
        if tree.Draw(expr, '', 'goff', 1, 0) == 1:
            fields = expr
            break
    if fields is None:
        raise RuntimeError(f'Cannot read energyL/R in {tree.GetName()}')
    n = int(tree.GetEntries())
    chunk = 200000
    parts = [[], []]
    tree.SetEstimate(chunk+1)
    for start in range(0, n, chunk):
        size = min(chunk, n-start)
        got = int(tree.Draw(fields, '', 'goff', size, start))
        if got != size:
            raise RuntimeError(f'{tree.GetName()}: read {got}/{size} entries')
        for j, buf in enumerate((tree.GetV1(), tree.GetV2())):
            try:
                buf.reshape((got,))
                vals = np.array(buf, dtype=np.float64, copy=True)
                if vals.shape != (got,):
                    raise ValueError('Unexpected Draw buffer shape')
            except (AttributeError, TypeError, ValueError):
                vals = np.fromiter((buf[i] for i in range(got)), dtype=np.float64, count=got)
            parts[j].append(vals)
    x, y = (np.concatenate(p) for p in parts)
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError(f'Nonfinite energies in {tree.GetName()}')
    return {'L': x, 'R': y}


def derive_factors(mpvs, lo, conditions, normalization, n_bars, require_complete=False):
    """Preserve nominal arithmetic means and explicit unity fallback policy."""
    tof, combined, condition_rows = {}, {}, []
    for vov, th in sorted(conditions):
        keys = [(b, s, vov, th) for b, s in channels(n_bars)]
        valid = [k for k in keys if k in mpvs]
        complete = len(valid) == len(keys)
        exported = bool(valid) and (complete or not require_complete)
        groups = [valid] if normalization == 'global' else [
            [k for k in valid if k[1] == s] for s in SIDES]
        targets = {}
        for group in groups:
            if group:
                target = sum(mpvs[k] for k in group) / len(group)
                targets.update({k: target for k in group})
        if exported:
            for k in keys:
                if k in targets:
                    tof[k] = targets[k] / mpvs[k]
                    combined[k] = tof[k] * lo[k[:2]]
                else:
                    # Same fallback as the nominal script; not measured coefficients.
                    tof[k] = combined[k] = 1.0
        condition_rows.append([vov, th, len(keys), len(valid),
                               sum(k[1]=='L' for k in valid), sum(k[1]=='R' for k in valid),
                               int(complete), int(exported)])
    return tof, combined, condition_rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i', '--inputFile', required=True, help='Full raw step1 ROOT path or legacy file suffix')
    p.add_argument('-sm', '--sensorModuleID', required=True)
    p.add_argument('--minEnergy', '--min-energy', required=True, help='Full minEnergies TXT path or legacy suffix')
    p.add_argument('--method', choices=METHODS, default='histogram')
    p.add_argument('--normalization', '--mode', choices=MODES, default='global')
    p.add_argument('--lo-csv', type=Path, help='Matching LO CSV; defaults to module-specific file in plots/')
    p.add_argument('-o', '--out-dir', '--outFolder', type=Path, help='Exact output directory (relative to current directory or absolute)')
    p.add_argument('--n-bars', type=int, default=16)
    p.add_argument('--library', default=str(REPO/'lib'/'libTBStudies.so'), help='Event dictionary library')
    p.add_argument('--drawCalib', '--draw', action='store_true', help='Optional coefficient quick-look plots')
    p.add_argument('--fitCheck', action='store_true', help='Save LO-corrected spectra with Landau fit as PNG plots')
    p.add_argument('--require-complete', action='store_true', help='Do not export conditions with missing fitted channels')
    p.add_argument('--overwrite', action='store_true', help='Explicitly replace existing output files')
    a = p.parse_args()
    if a.n_bars <= 0 or not a.sensorModuleID.isdigit():
        p.error('Expected positive --n-bars and numeric sensorModuleID')
    source = resolve_input(a.inputFile)
    min_file = resolve_min_energy(a.minEnergy)
    lo_file = (a.lo_csv or REPO/'plots'/lo_filename(a.sensorModuleID, a.normalization)).expanduser().resolve()
    stem = Path(source.split('?')[0]).stem
    if a.out_dir is None:
        a.out_dir = REPO/'plots'/f'module_{a.sensorModuleID}'/stem/f'{a.method}_{a.normalization}'
    out = a.out_dir.expanduser().resolve()
    outputs = ['LO_calibration_factors.csv','TOFHIR_calibration_factors.csv',
               'TOFHIR_LO_calibration_factors.csv','fit_diagnostics.csv','fit_diagnostics_excluded.csv','raw_checks.csv',
               'conditions.csv','failed_channels.csv','settings.json','SUCCESS','fit_check','coefficient_plots']
    if not a.overwrite and any((out/x).exists() for x in outputs):
        p.error(f'Calibration outputs already exist in {out}. Use another --out-dir or --overwrite.')
    if lo_file == out/'LO_calibration_factors.csv':
        p.error('Use a different output directory: source LO CSV would be overwritten.')
    lo = read_lo_csv(lo_file, a.normalization, a.n_bars)
    # If available, use the metadata written by writeLOcalib.py to catch wrong SM/mode.
    meta_file = lo_file.with_suffix('.json')
    if meta_file.exists():
        meta = json.loads(meta_file.read_text())
        for field, expected in [('sensorModuleID', a.sensorModuleID), ('normalization', a.normalization), ('n_bars', a.n_bars)]:
            if field in meta and meta[field] != expected:
                raise ValueError(f'LO metadata mismatch: {field}: {meta[field]} != {expected}')
    # Import the actual nominal routines, not copies or reimplementations.
    import ROOT
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    from utils import correct_histogram_x, fit_landau_langaus, read_min_energy
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptFit(0)
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    if a.method == 'event_by_event' and ROOT.gSystem.Load(a.library) < 0:
        raise RuntimeError(f'Cannot load {a.library}')
    min_energy = read_min_energy(str(min_file))
    out.mkdir(parents=True, exist_ok=True)
    # Remove old success marker before starting an explicit rerun.
    (out/'SUCCESS').unlink(missing_ok=True)
    if a.fitCheck:
        (out/'fit_check').mkdir(exist_ok=True)
    mpvs, fit_rows, raw_checks, failed = {}, [], [], {}
    f = ROOT.TFile.Open(source, 'READ')
    if not f or f.IsZombie():
        raise OSError(f'Cannot open raw step1 {source}')
    try:
        # Group L/R to read each TTree once and bound memory usage.
        grouped = defaultdict(dict)
        for obj in f.GetListOfKeys():
            name = obj.GetName()
            m = HIST_RE.fullmatch(name)
            if not m:
                continue
            b, side, ov, thr = m.groups()
            b, vov, th = int(b), float(ov), int(thr)
            if not 0 <= b < a.n_bars:
                raise ValueError(f'Unexpected bar {b}: adjust --n-bars only if appropriate')
            k = (b, vov, th)
            if side in grouped[k] and grouped[k][side] != name:
                raise ValueError(f'Ambiguous histogram names for {k}, {side}')
            grouped[k][side] = name
        if not grouped:
            raise ValueError('No h1_energy_bar...L/R_Vov..._th... histograms found')
        conditions = {(vov, th) for _, vov, th in grouped}
        for (bar, vov, th), names in grouped.items():
            events = None
            for side, name in names.items():
                k = (bar, side, vov, th)
                h = f.Get(name).Clone(name+'_input')
                h.SetDirectory(0)
                if h.GetEntries() < 10:
                    failed[k] = 'fewer_than_10_raw_entries'
                    continue
                if a.method == 'histogram':
                    corrected = correct_histogram_x(h, p0=0, p1=lo[bar,side], new_name=name+'_LOcalib')
                    corrected.SetDirectory(0)
                else:
                    if events is None:
                        tag = name.split('_Vov', 1)[1]
                        bar_tag = HIST_RE.fullmatch(name).group(1)
                        tree = f.Get(f'data_bar{bar_tag}L-R_Vov{tag}')
                        if not tree:
                            tree = f.Get(f'data_bar{bar:02d}L-R_Vov{vov:.2f}_th{th:02d}')
                        if not tree:
                            raise RuntimeError(f'Missing TTree for {k}')
                        events = read_events(tree)
                    x = events[side]
                    rebuilt = from_events(h, name+'_raw_rebuilt', x)
                    delta = float(np.abs(contents(h)-contents(rebuilt)).sum())
                    entry_delta = float(h.GetEntries()-len(x))
                    if delta > .01 or abs(entry_delta) > .01:
                        raise RuntimeError(f'Raw mismatch {name}: bins={delta}, entries={entry_delta}')
                    selected = x[(x >= h.GetXaxis().GetXmin()) & (x < h.GetXaxis().GetXmax())]
                    raw_checks.append([bar,side,vov,th,len(x),len(selected),delta,entry_delta])
                    if len(selected) < 10:
                        failed[k] = 'fewer_than_10_in_range_entries'
                        continue
                    corrected = from_events(h, name+'_LOcalib_evt', selected*lo[bar,side])
                emin = min_energy.get((bar,vov))
                if emin is None or not math.isfinite(emin) or emin >= 850:
                    raise ValueError(f'Missing/invalid minimum energy for bar={bar}, Vov={vov}')
                hc = corrected.Clone(name+'_fit_hist')
                hc.SetDirectory(0)
                func, result = fit_landau_langaus(hc, emin, 850, landau_only=True)
                if result is None:
                    failed[k] = 'missing_fit_result'
                    continue
                mpv, width = float(result['landau_mpv']), float(result['landau_width'])
                mpv_err, width_err = float(result['landau_mpv_err']), float(result['landau_width_err'])
                chi2, ndf = float(func.GetChisquare()), int(func.GetNDF())
                # A minimal numerical guard, not a minimizer-status or goodness-of-fit cut.
                valid = math.isfinite(mpv) and mpv > 0 and math.isfinite(width) and width > 0
                if valid:
                    mpvs[k] = mpv
                else:
                    failed[k] = 'nonpositive_or_nonfinite_mpv_or_width'
                fit_rows.append([bar,side,vov,th,a.method,h.GetEntries(),corrected.Integral(),
                                 corrected.GetBinContent(0),corrected.GetBinContent(corrected.GetNbinsX()+1),
                                 sum(corrected.GetBinContent(i)<0 for i in range(1,corrected.GetNbinsX()+1)),
                                 corrected.GetNbinsX()//hc.GetNbinsX(),emin,850,mpv,mpv_err,width,width_err,chi2,ndf,int(valid)])
                if a.fitCheck:
                    c = ROOT.TCanvas(f'c_{name}', '', 800, 600)
                    hc.SetLineColor(ROOT.kBlue)
                    hc.GetXaxis().SetTitle('Energy [a.u.]')
                    hc.GetYaxis().SetTitle('Entries')
                    hc.Draw('hist')
                    func.SetLineColor(ROOT.kRed)
                    func.Draw('same')
                    leg = ROOT.TLegend(.54,.72,.92,.91)
                    leg.SetBorderSize(0); leg.SetFillStyle(0)
                    leg.AddEntry(func, f'MPV = {mpv:.2f}', 'l')
                    leg.AddEntry(ROOT.nullptr, f'Width = {width:.2f}', '')
                    leg.AddEntry(ROOT.nullptr, f'#chi^{{2}}/ndf = {chi2:.1f}/{ndf}', '')
                    leg.Draw()
                    c.SaveAs(str(out/'fit_check'/f'energy_fit_bar{bar:02d}{side}_vov{vov:.2f}_th{th:02d}.png'))
                    c.Close()
                print(f'[FIT] {bar:02d}{side} Vov={vov:.2f} th={th}: MPV={mpv:.3f}, width={width:.3f}, chi2/ndf={chi2:.2f}/{ndf}')
    finally:
        f.Close()
    tof, combined, condition_rows = derive_factors(mpvs, lo, conditions, a.normalization, a.n_bars, a.require_complete)
    for vov, th in sorted(conditions):
        for b,s in channels(a.n_bars):
            k = (b,s,vov,th)
            if k not in mpvs:
                failed.setdefault(k, 'missing_histogram_or_fit')
    fit_header = ['bar','side','vov','th','method','raw_entries','lo_integral','lo_underflow','lo_overflow','negative_bins','rebin','fit_min','fit_max','mpv','mpv_err','width','width_err','chi2','ndf','numerically_valid']
    # Existing closure/plot macros expect diagnostics to contain only fitted
    # channels whose coefficients were actually exported. Keep other attempts
    # separately so they cannot be mistaken for measured coefficients.
    write_csv(out/'fit_diagnostics.csv', fit_header,
              [r for r in fit_rows if r[-1] and tuple(r[:4]) in tof])
    write_csv(out/'fit_diagnostics_excluded.csv', fit_header,
              [r for r in fit_rows if not r[-1] or tuple(r[:4]) not in tof])
    write_csv(out/'conditions.csv', ['vov','th','expected_channels','fitted_channels','fitted_L','fitted_R','complete','exported'], condition_rows)
    write_csv(out/'failed_channels.csv', ['bar','side','vov','th','reason','unity_fallback_exported'],
              [(*k,reason,int(k in tof)) for k,reason in sorted(failed.items())])
    if a.method == 'event_by_event':
        write_csv(out/'raw_checks.csv', ['bar','side','vov','th','tree_entries','selected_entries','l1_bin_difference','entry_difference'],raw_checks)
    elif (out/'raw_checks.csv').exists():
        (out/'raw_checks.csv').unlink()
    if not tof:
        raise RuntimeError('No exportable conditions. Inspect conditions.csv and fit_diagnostics.csv.')
    write_lo_csv(out/'LO_calibration_factors.csv', lo)
    for filename, vals in [('TOFHIR_calibration_factors.csv',tof),('TOFHIR_LO_calibration_factors.csv',combined)]:
        write_csv(out/filename,['bar','side','vov','th','calib'],[(*k,v) for k,v in sorted(vals.items())])
    settings = {'sensorModuleID':a.sensorModuleID,'input':source,'lo_csv':str(lo_file),
                'min_energy':str(min_file),'method':a.method,'normalization':a.normalization,
                'n_bars':a.n_bars,'require_complete':a.require_complete,'fit_max':850,
                'fit_function':'macros/utils.py:fit_landau_langaus(landau_only=True)',
                'mpv_convention':'TMath::Landau location parameter 1',
                'root_version':ROOT.gROOT.GetVersion(),'numpy_version':np.__version__,
                'fit_status_available':False}
    (out/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    for row in condition_rows:
        vov,th,n,nfit,_,_,complete,exported=row
        print(f'[{"INFO" if complete else "WARNING"}] Vov={vov:.2f} th={th}: {nfit}/{n} fitted; exported={bool(exported)}')
    print(f'[INFO] Saved {len(tof)} TOFHIR and combined factors in {out}')
    if a.drawCalib:
        plots = out/'coefficient_plots'
        plots.mkdir(exist_ok=True)
        plot_factors(lo,plots/'LO_calibration','LO calibration factor',f'SM {a.sensorModuleID} | {a.normalization}',a.n_bars)
        for vov, th, _, _, _, _, complete, exported in condition_rows:
            if not exported:
                continue
            # Omit unit fallback points from the quick-look plots.
            for label, vals in [('TOFHIR',tof),('Combined',combined)]:
                data = {k[:2]:v for k,v in vals.items() if k[2:]==(vov,th) and k in mpvs}
                subtitle = f'SM {a.sensorModuleID} | OV={vov:.2f} V, th={th} DAC | {a.method}, {a.normalization}'
                if not complete: subtitle += ' (partial)'
                plot_factors(data,plots/f'{label}_Vov{vov:.2f}_th{th:02d}',label+' calibration factor',subtitle,a.n_bars)
    (out/'SUCCESS').write_text(f'{len(tof)} coefficients per CSV; {len(mpvs)} numerically valid fitted channels.\nNot a fit-status check.\n')


if __name__ == '__main__':
    main()
