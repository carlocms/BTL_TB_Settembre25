#!/usr/bin/env python3
"""Generate both LO normalizations from QA/QC or a complete global LO CSV."""
import argparse
from pathlib import Path
from energy_calib_utils_AN import CHANNELS, MODES, validate, normalize, read_lo, write_csv


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--qaqc', help='QA/QC ROOT file (local/EOS/root://)')
    g.add_argument('--global-csv',type=Path,help='Existing complete global LO factors; recover relative LO as 1/C')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.qaqc:
        import ROOT
        ROOT.PyConfig.IgnoreCommandLineOptions=True
        ROOT.gROOT.SetBatch(True)
        f=ROOT.TFile.Open(a.qaqc,'READ')
        if not f or f.IsZombie(): raise RuntimeError('Cannot open QA/QC '+a.qaqc)
        lo={}
        for s in ('L','R'):
            g=f.Get(f'g_{s}_light_yield_vs_bar')
            if not g or not g.InheritsFrom('TGraph'): raise RuntimeError(f'Missing LO graph {s}')
            for j in range(g.GetN()):
                x=float(g.GetPointX(j)); b=int(round(x)); k=b,s
                if abs(x-b)>1e-6 or k in lo: raise ValueError(f'Invalid/duplicate bar {x} {s}')
                lo[k]=float(g.GetPointY(j))
        f.Close(); validate(lo,'QA/QC LO')
    else:
        c=read_lo(a.global_csv); lo={k:1/v for k,v in c.items()}
        # Global normalization requires mean reciprocal = 1.
        if abs(sum(lo.values())/32-1)>1e-4: raise ValueError('Input CSV not globally normalized')
    a.out.mkdir(parents=True,exist_ok=False)
    for mode in MODES:
        vals=normalize(lo,mode)
        write_csv(a.out/f'LO_{mode}.csv', [dict(bar=b,side=s,calib=vals[b,s]) for b,s in CHANNELS])
        with open(a.out/f'LO_{mode}.txt','w') as f:
            f.write('# bar side calib\n')
            for b,s in CHANNELS: f.write(f'{b} {s} {vals[b,s]:.17g}\n')
    write_csv(a.out/'LO_input.csv',[dict(bar=b,side=s,LO=lo[b,s]) for b,s in CHANNELS])
    (a.out/'source.txt').write_text(str(a.qaqc or a.global_csv)+'\n'+('QA/QC units\n' if a.qaqc else 'Relative LO reconstructed from reciprocal factors; arbitrary scale\n'))
    print('LO files:',a.out)

if __name__=='__main__': main()
