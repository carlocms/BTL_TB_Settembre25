"""Independent numerical helpers. No imports from legacy utils.py."""
import csv
import math
from pathlib import Path
from statistics import fmean, pstdev

CHANNELS = [(i, s) for i in range(16) for s in ('L', 'R')]
MODES = ('global', 'separated_side')


def validate(values, label):
    if set(values) != set(CHANNELS):
        raise ValueError(f'{label}: missing {set(CHANNELS)-set(values)}, extra {set(values)-set(CHANNELS)}')
    if any(not math.isfinite(v) or v <= 0 for v in values.values()):
        raise ValueError(f'{label}: non-positive or non-finite value')
    return values


def normalize(values, mode):
    validate(values, 'normalization input')
    if mode not in MODES:
        raise ValueError(mode)
    return {k: fmean(values[j] for j in CHANNELS if mode == 'global' or j[1] == k[1])/values[k]
            for k in CHANNELS}


def read_lo(path):
    values = {}
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            k = int(row['bar']), row['side'].strip().upper()
            if k in values:
                raise ValueError(f'Duplicate LO {k}')
            values[k] = float(row['calib'])
    return validate(values, str(path))


def read_txt(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        line = line.split('#')[0].strip()
        if not line:
            continue
        b,s,v = line.split()
        k = int(b),s.upper()
        if k in values:
            raise ValueError(f'Duplicate {k}')
        values[k] = float(v)
    return validate(values, str(path))


def read_min_energy(path, vov):
    values = {}
    for line in Path(path).read_text().splitlines():
        line = line.split('#')[0].strip()
        if not line:
            continue
        b,v,e = line.split()
        if abs(float(v)-vov) < 1e-6:
            if int(b) in values:
                raise ValueError(f'Duplicate min energy for bar {b}')
            values[int(b)] = float(e)
    if set(values) != set(range(16)) or any(not math.isfinite(v) or v < 0 or v >= 850 for v in values.values()):
        raise ValueError(f'Invalid/missing minimum energies at {vov} V')
    return values


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f'Empty output {path}')
    with open(path,'w',newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def stats(values):
    vals = list(values)
    return dict(mean=fmean(vals), rms=pstdev(vals), max_abs=max(map(abs,vals)))


def historical_rebin(integral):
    # From calibration_utils.py in Brach_Final; old utils.py imports it.
    return 1 if integral > 23000 else 2 if integral > 15000 else 4 if integral > 8000 else 8 if integral > 4000 else 16


def remap_weights(x, lo, hi, n):
    """Linear interpolation between actual bin centres, ROOT 1-based bins.
    For in-range values near an edge use the edge bin. Outside -> flow."""
    if not math.isfinite(x):
        raise ValueError('Non-finite corrected energy')
    if x < lo:
        return [(0,1.)]
    if x >= hi:
        return [(n+1,1.)]
    u = (x-lo)/((hi-lo)/n)+0.5
    if u <= 1:
        return [(1,1.)]
    if u >= n:
        return [(n,1.)]
    left = math.floor(u); w = u-left
    return [(left,1-w),(left+1,w)]


def percent(test, base):
    return 100*(test/base-1)
