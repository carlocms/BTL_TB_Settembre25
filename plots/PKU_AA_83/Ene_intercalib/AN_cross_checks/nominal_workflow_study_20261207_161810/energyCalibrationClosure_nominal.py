#!/usr/bin/env python3
"""Closure test using frozen calibration CSVs and the unmodified nominal fit.
Run from Lab5015Analysis with PYTHONPATH pointing to macros/.
Only complete 32-channel conditions common to the four configurations are used.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np
from utils import ROOT, fit_landau_langaus, read_min_energy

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

CONFIGS = {
    ('histogram','global'): 'histogram_global_diagnostics',
    ('event_by_event','global'): 'event_global',
    ('histogram','separated_side'): 'histogram_separated_side',
    ('event_by_event','separated_side'): 'event_separated_side',
}
CHANNELS = {(b,s) for b in range(16) for s in ('L','R')}

def read_table(path, fields, value):
    out = {}
    with path.open(newline='') as f:
        for row in csv.DictReader(f):
            key = tuple(int(row[k]) if k in ('bar','th') else
                        round(float(row[k]),2) if k=='vov' else row[k] for k in fields)
            if key in out: raise ValueError(f'Duplicate key {key} in {path}')
            v = float(row[value])
            if not math.isfinite(v) or v <= 0: raise ValueError(f'Invalid {value} at {key} in {path}')
            out[key] = v
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--work-dir',required=True,type=Path)
    p.add_argument('--min-energy',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--threshold',type=int,default=None,help='Optional restriction for closure only')
    a=p.parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptFit(0)
    ROOT.gErrorIgnoreLevel=ROOT.kWarning
    if ROOT.gSystem.Load('./lib/libTBStudies.so') < 0:
        raise RuntimeError('Cannot load ./lib/libTBStudies.so')
    emin=read_min_energy(str(a.min_energy))
    lo={'global':read_table(a.work_dir/'LO_global.csv',('bar','side'),'calib')}
    data={}; complete=[]; conditions=set()
    keys=('bar','side','vov','th')
    for cfg,directory in CONFIGS.items():
        d=a.work_dir/directory
        if cfg[1]=='separated_side':
            side_lo=read_table(d/'LO_calibration_factors.csv',('bar','side'),'calib')
            if cfg[1] in lo and side_lo != lo[cfg[1]]: raise ValueError('Side LO tables differ')
            lo[cfg[1]]=side_lo
        tof=read_table(d/'TOFHIR_calibration_factors.csv',keys,'calib')
        combined=read_table(d/'TOFHIR_LO_calibration_factors.csv',keys,'calib')
        mpv=read_table(d/'fit_diagnostics.csv',keys,'mpv')
        if set(tof)!=set(combined) or not set(mpv)<=set(tof): raise ValueError(f'Inconsistent keys: {cfg}')
        for k in mpv:
            if not math.isclose(combined[k],tof[k]*lo[cfg[1]][k[:2]],rel_tol=1e-10):
                raise ValueError(f'Combined factor mismatch {cfg} {k}')
        cond={k[2:] for k in tof}
        conditions |= cond
        complete.append({c for c in cond if all((*ch,*c) in mpv for ch in CHANNELS)})
        targets={}
        for k,v in mpv.items():
            group=(*k[2:], k[1] if cfg[1]=='separated_side' else 'LR')
            targets.setdefault(group,[]).append(v)
        targets={k:sum(v)/len(v) for k,v in targets.items()}
        for k,v in mpv.items():
            group=(*k[2:], k[1] if cfg[1]=='separated_side' else 'LR')
            if not math.isclose(tof[k],targets[group]/v,rel_tol=1e-10):
                raise ValueError(f'TOF normalization mismatch {cfg} {k}')
        data[cfg]=(tof,combined,targets)
    if any(set(v)!=CHANNELS for v in lo.values()): raise ValueError('Incomplete LO table')
    valid=set.intersection(*complete)
    selected=sorted(c for c in valid if a.threshold is None or c[1]==a.threshold)
    print('Excluded incomplete conditions:',sorted(conditions-valid),flush=True)
    print('Closure conditions:',selected,flush=True)
    if not selected: raise ValueError('No complete conditions to process')
    a.out.mkdir(parents=True,exist_ok=False)
    f=ROOT.TFile.Open(str(a.input),'READ')
    if not f or f.IsZombie(): raise OSError(f'Cannot open {a.input}')
    rootout=ROOT.TFile.Open(str(a.out/'spectra_th12.root'),'RECREATE')
    if not rootout or rootout.IsZombie(): raise OSError('Cannot create spectra_th12.root')
    fields=['method','normalization','bar','side','vov','th','stage','factor','raw_entries','selected_entries','integral','underflow','overflow','rebin','fit_min','fit_max','mpv','mpv_err','width','width_err','chi2','ndf','numeric_ok','spectrum_name','target_mpv','closure_percent']
    counts=0; flagged=0
    with (a.out/'closure_fits.csv').open('w',newline='') as outf:
        w=csv.DictWriter(outf,fieldnames=fields); w.writeheader()
        for vov,th in selected:
            for bar in range(16):
                print(f'Closure Vov={vov:.2f} th={th} bar={bar:02d}',flush=True)
                tag=f'Vov{vov:.2f}_th{th:02d}'
                tree=f.Get(f'data_bar{bar:02d}L-R_{tag}')
                if not tree:
                    tag=f'Vov{vov:.2f}_th{th}'
                    tree=f.Get(f'data_bar{bar:02d}L-R_{tag}')
                if not tree: raise RuntimeError(f'Missing tree bar={bar} {tag}')
                energies=dict(zip(('L','R'),read_events(tree)))
                for side,x in energies.items():
                    key=(bar,side,vov,th)
                    h=f.Get(f'h1_energy_bar{bar:02d}{side}_{tag}')
                    if not h: raise RuntimeError(f'Missing spectrum {key}')
                    rebuilt=from_events(h,'raw_check',x)
                    if np.abs(contents(h)-contents(rebuilt)).sum()>0.01 or abs(h.GetEntries()-len(x))>0.01:
                        raise RuntimeError(f'Raw mismatch {key}')
                    x=x[(x>=h.GetXaxis().GetXmin()) & (x<h.GetXaxis().GetXmax())]
                    if len(x)<10: raise RuntimeError(f'Insufficient events {key}')
                    cache={}
                    def fit_factor(factor):
                        # Reuse identical raw/LO fits across configurations, without changing the fit.
                        if factor in cache: return cache[factor]
                        name=f'b{bar:02d}{side}_{tag}_f{len(cache):02d}'
                        spec=from_events(h,name,x*factor)
                        integ=spec.Integral(); uf=spec.GetBinContent(0); of=spec.GetBinContent(spec.GetNbinsX()+1)
                        original_bins=spec.GetNbinsX()
                        fn,r=fit_landau_langaus(spec,emin[bar,vov],850,landau_only=True)
                        if r is None: raise RuntimeError(f'No fit result {key}, factor={factor}')
                        mpv,err,width,widtherr=(float(r[k]) for k in ('landau_mpv','landau_mpv_err','landau_width','landau_width_err'))
                        chi,ndf=float(fn.GetChisquare()),int(fn.GetNDF())
                        ok=all(math.isfinite(z) for z in (mpv,err,width,widtherr,chi)) and 0<mpv<900 and err>0 and 0<width<100 and ndf>0 and chi>=0
                        result=dict(spectrum_name=name if th==12 else '',integral=integ,underflow=uf,overflow=of,rebin=original_bins//spec.GetNbinsX(),fit_min=emin[bar,vov],fit_max=850,mpv=mpv,mpv_err=err,width=width,width_err=widtherr,chi2=chi,ndf=ndf,numeric_ok=int(ok))
                        if th==12:
                            rootout.cd(); spec.Write(name); f.cd()
                        cache[factor]=result
                        return result
                    for (method,mode),(tof,combined,targets) in data.items():
                        target=targets[vov,th,side if mode=='separated_side' else 'LR']
                        for stage,factor in [('raw',1.),('LO',lo[mode][bar,side]),('TOFHIR_only',tof[key]),('combined',combined[key])]:
                            r=fit_factor(factor)
                            w.writerow(dict(method=method,normalization=mode,bar=bar,side=side,vov=vov,th=th,stage=stage,factor=factor,raw_entries=len(energies[side]),selected_entries=len(x),target_mpv=target if stage=='combined' else '',closure_percent=100*(r['mpv']/target-1) if stage=='combined' else '',**r))
                            counts+=1; flagged+=not r['numeric_ok']
                outf.flush()
    rootout.Close(); f.Close()
    (a.out/'SUCCESS').write_text(f'Rows: {counts}\nNumerically flagged rows: {flagged}\nConditions: {selected}\n')
    print(f'Closure completed: {counts} rows; {flagged} numerically flagged rows (not a fit-status check).',flush=True)

if __name__=='__main__':
    main()
