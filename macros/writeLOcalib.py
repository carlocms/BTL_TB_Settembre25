#!/usr/bin/env python3
"""Derive BTL light-output calibration constants from QA/QC TGraphs."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean, pstdev

REPO = Path(__file__).resolve().parent.parent
QAQC_DIR = '/eos/cms/store/group/dpg_mtd/comm_mtd/TB/MTDTB_H8_Sep2025/SMs_QAQC'
MODES = ('global', 'separated_side')
SIDES = ('L', 'R')


def channels(n_bars):
    return [(b, s) for b in range(n_bars) for s in SIDES]


def lo_filename(sm, normalization):
    suffix = '' if normalization == 'global' else '_separated_side'
    return f'module_{sm}_LO_calibration_factors{suffix}.csv'


def validate_values(values, n_bars):
    expected = set(channels(n_bars))
    if set(values) != expected:
        raise ValueError(f'Channel coverage: missing={sorted(expected-set(values))}, '
                         f'unexpected={sorted(set(values)-expected)}')
    if not all(math.isfinite(x) and x > 0 for x in values.values()):
        raise ValueError('All light outputs / LO factors must be finite and positive')


def normalize(values, normalization, n_bars):
    """Arithmetic reference mean divided by channel value, no weighting."""
    validate_values(values, n_bars)
    if normalization not in MODES:
        raise ValueError(normalization)
    groups = [channels(n_bars)] if normalization == 'global' else [
        [(b, s) for b in range(n_bars)] for s in SIDES]
    out = {}
    for group in groups:
        target = sum(values[k] for k in group) / len(group)
        out.update({k: target / values[k] for k in group})
    return out


def read_lo_csv(path, normalization, n_bars):
    out = {}
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            k = (int(row['bar']), row['side'])
            if k in out:
                raise ValueError(f'Duplicate LO channel {k} in {path}')
            out[k] = float(row['calib'])
    validate_values(out, n_bars)
    # Inverse coefficients have unit mean in the normalization group.
    groups = [channels(n_bars)] if normalization == 'global' else [
        [(b, s) for b in range(n_bars)] for s in SIDES]
    for group in groups:
        inv_mean = mean(1 / out[k] for k in group)
        if not math.isclose(inv_mean, 1., rel_tol=1e-5, abs_tol=1e-7):
            raise ValueError(f'{path}: inconsistent with {normalization} LO normalization '
                             f'(mean inverse = {inv_mean:.8g}). Use matching LO CSV.')
    return out


def write_csv(path, header, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def write_lo_csv(path, values):
    write_csv(path, ['bar', 'side', 'calib'],
              [(b, s, values[b, s]) for b, s in sorted(values)])


def plot_factors(values, path, ylabel, subtitle, n_bars):
    """Optional quick-look plot. Lists avoid the pandas/Matplotlib incompatibility."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5.8))
    fig.subplots_adjust(left=.15, right=.97, bottom=.15, top=.87)
    for side, color, marker in [('L', '#c62828', 'o'), ('R', '#245bb5', 's')]:
        bars = [b for b in range(n_bars) if (b, side) in values]
        ys = [values[b, side] for b in bars]
        if ys:
            ax.plot(bars, ys, linestyle='none', marker=marker, color=color,
                    label=f'{side}: mean = {mean(ys):.4f}, RMS = {pstdev(ys):.4f}')
    ax.axhline(1, color='0.5', ls='--', lw=1)
    ax.set(xlabel='Bar index', ylabel=ylabel, xlim=(-.5, n_bars-.5), xticks=range(n_bars))
    ax.tick_params(direction='in', top=True, right=True)
    ax.legend(frameon=False, fontsize=9, loc='best')
    ax.set_title(subtitle, fontsize=10, color='#a21c1c', pad=8)
    fig.text(.15, .94, 'CMS', weight='bold', fontsize=15)
    fig.text(.25, .94, 'Private Work', style='italic', fontsize=12)
    fig.text(.97, .94, 'BTL Test Beam', ha='right', fontsize=11)
    for ext in ('pdf', 'png'):
        fig.savefig(str(path) + '.' + ext, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-sm', '--sensorModuleID', required=True)
    p.add_argument('--normalization', '--mode', choices=MODES, default='global')
    p.add_argument('--qaqc-file', help='Full QA/QC ROOT path or ROOT URL (overrides --qaqc-dir)')
    p.add_argument('--qaqc-dir', default=QAQC_DIR)
    p.add_argument('--extraLabel', default='', help='Suffix of QA/QC ROOT file, as in the old script')
    p.add_argument('-o', '--out-dir', '--outFolder', type=Path, default=REPO/'plots')
    p.add_argument('--n-bars', type=int, default=16)
    p.add_argument('--draw', '--drawCalib', action='store_true')
    p.add_argument('--overwrite', action='store_true', help='Replace existing outputs explicitly')
    a = p.parse_args()
    if a.n_bars <= 0 or not a.sensorModuleID.isdigit():
        p.error('Expected positive --n-bars and numeric sensorModuleID')
    suffix = '_' + a.extraLabel if a.extraLabel else ''
    source = a.qaqc_file or f'{a.qaqc_dir.rstrip("/")}/module_{a.sensorModuleID}_analysis{suffix}.root'
    out = a.out_dir.expanduser().resolve()
    dest = out / lo_filename(a.sensorModuleID, a.normalization)
    meta = dest.with_suffix('.json')
    if not a.overwrite and (dest.exists() or meta.exists()):
        p.error(f'Output already exists: {dest}. Use another --out-dir or --overwrite.')
    import ROOT
    ROOT.gROOT.SetBatch(True)
    f = ROOT.TFile.Open(source, 'READ')
    if not f or f.IsZombie():
        raise OSError(f'Cannot open QA/QC ROOT file {source}')
    values = {}
    try:
        for side in SIDES:
            name = f'g_{side}_light_yield_vs_bar'
            g = f.Get(name)
            if not g or not g.InheritsFrom('TGraph'):
                raise ValueError(f'Missing TGraph {name} in {source}')
            for i in range(g.GetN()):
                x, y = float(g.GetPointX(i)), float(g.GetPointY(i))
                if not math.isfinite(x) or not x.is_integer():
                    raise ValueError(f'Invalid bar index {x} in {name}')
                k = (int(x), side)
                if k in values:
                    raise ValueError(f'Duplicate QA/QC channel {k}')
                values[k] = y
        factors = normalize(values, a.normalization, a.n_bars)
    finally:
        f.Close()
    out.mkdir(parents=True, exist_ok=True)
    write_lo_csv(dest, factors)
    meta.write_text(json.dumps({'sensorModuleID': a.sensorModuleID,
                                'qaqc_file': source, 'normalization': a.normalization,
                                'n_bars': a.n_bars, 'root_version': ROOT.gROOT.GetVersion()}, indent=2)+'\n')
    print(f'[INFO] LO factors ({a.normalization}, {len(factors)} channels): {dest}')
    if a.draw:
        plot_factors(factors, dest.with_suffix(''), 'LO calibration factor',
                     f'SM {a.sensorModuleID} | {a.normalization}', a.n_bars)


if __name__ == '__main__':
    main()
