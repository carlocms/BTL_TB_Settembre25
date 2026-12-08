#!/usr/bin/env python3
"""Compare energy intercalibration recipes at one Vov/threshold, from raw step1.
Run from the repository root after source scripts/setup.sh.
"""
import argparse
import json
import math
import sys
from pathlib import Path
from array import array
from energy_calib_utils_AN import (CHANNELS, MODES, normalize, read_lo, read_min_energy,
    read_txt, validate, write_csv, stats, percent, historical_rebin, remap_weights)

R = None
np = None


def require(obj, name, cls):
    if not obj or not obj.InheritsFrom(cls):
        raise RuntimeError(f'Missing or invalid {cls}: {name}')
    return obj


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


def remap(h, factor, name, legacy=False):
    o=clone(h,name,True); n=h.GetNbinsX(); lo=h.GetXaxis().GetXmin(); hi=h.GetXaxis().GetXmax()
    if not legacy and any(h.GetBinContent(i)!=0 for i in (0,n+1)):
        raise ValueError('Controlled source histogram must not contain raw flows')
    for i in range(1,n+1):
        count=h.GetBinContent(i)
        if not count: continue
        x=factor*h.GetBinCenter(i)
        if legacy:
            # Exact legacy utils.py rule, including extrapolation/negative weights.
            left=max(1,o.GetXaxis().FindBin(x)-1); right=left+1
            xl,xr=o.GetBinCenter(left),o.GetBinCenter(right)
            w=(x-xl)/(xr-xl) if xr!=xl else 0.
            dest=((left,1-w),(right,w))
        else:
            dest=remap_weights(x,lo,hi,n)
        for b,w in dest: o.SetBinContent(b,o.GetBinContent(b)+count*w)
    if not legacy:
        # Reproducible approximate diagonal errors for the redistributed counts.
        # Covariances between adjacent bins are not included.
        for b,v in enumerate(contents(o)): o.SetBinError(b,math.sqrt(max(0.,v)))
        o.ResetStats(); o.SetEntries(h.GetEntries())
        if not math.isclose(float(contents(o).sum()),float(contents(h).sum()),rel_tol=1e-6,abs_tol=0.05):
            raise RuntimeError('Remapping did not conserve counts')
    return o



def controlled_landau_fit(hh, emin, emax, name, rb):
    """Fixed bin-integrated Poisson-deviance objective and fit window.

    The same fixed physical width bound is used for all rebin factors.
    For redistributed fractional counts the Poisson deviance is a fitting
    contrast, not an exact likelihood: bin correlations are not modeled.
    Choose the smallest objective among numerically valid starts.
    """
    ax=hh.GetXaxis()
    bins=[b for b in range(1,hh.GetNbinsX()+1)
          if emin <= ax.GetBinCenter(b) <= emax]
    if len(bins)<8: raise RuntimeError(f'Too few bins in fit range {name}')
    centers=np.array([ax.GetBinCenter(b) for b in bins],dtype=float)
    counts=np.array([hh.GetBinContent(b) for b in bins],dtype=float)
    if not np.isfinite(counts).all() or np.any(counts<0):
        raise RuntimeError(f'Invalid bin contents {name}')
    peak=float(centers[np.argmax(counts)]); height=float(counts.max())
    if height<=0 or peak<=0: raise RuntimeError(f'Invalid peak {name}')
    bin_width=float(ax.GetBinWidth(bins[0]))
    width_min=4.0  # two ORIGINAL 2-a.u. bins; independent of fit rebinning
    width_max=min(300.,emax-emin)
    if width_max<=width_min: raise RuntimeError(f'Invalid width limits {name}')
    # Smooth ONLY to seed the minimizer, not the data being fitted.
    kernel_size=min(7,len(bins))
    smooth=np.convolve(counts,np.ones(kernel_size)/kernel_size,mode='same')
    smooth_peak=float(centers[np.argmax(smooth)])
    scale=height/0.18
    starts=[]
    for seed in (smooth_peak,peak):
        for frac in (.06,.10,.15,.20):
            w=min(.8*width_max,max(1.5*width_min,seed*frac))
            loc=min(emax-.01,max(emin+.01,seed+0.22278298*w))
            pair=(loc,w)
            if pair not in starts: starts.append(pair)
    candidates=[]; attempts=[]
    for i,(mpv0,width0) in enumerate(starts,1):
        f=R.TF1(f'{name}_try{i}',f'[0]*{scale:.17g}*TMath::Landau(x,[1],[2])',emin,emax)
        f.SetParNames('Scaled amplitude','Landau location','Landau width')
        f.SetParameters(1.,mpv0,width0)
        f.SetParLimits(0,0.,100.)
        f.SetParLimits(1,emin,emax)
        f.SetParLimits(2,width_min,width_max)
        res=hh.Fit(f,'QRSNLI')  # L: Poisson deviance; I: bin-average model
        mpv=float(f.GetParameter(1)); width=float(f.GetParameter(2)); err=float(f.GetParError(1))
        amp=float(f.GetParameter(0)); status=int(res)
        cov=int(res.CovMatrixStatus()) if res.Get() else -1
        objective=float(res.MinFcnValue()) if res.Get() else float('nan')
        deviance=float(res.Chi2()) if res.Get() else float('nan')
        mode=mpv-0.22278298*width
        d=dict(mpv=mpv,mpv_err=err,landau_width=width,landau_mode=mode,
               status=status,cov_status=cov,initial_status=-1,ndf=int(f.GetNDF()),chi2=deviance,
                fit_objective='poisson_deviance_bin_integral',objective_value=objective,
                fit_bin_width=bin_width,fit_empty_bins=int(np.count_nonzero(counts==0)),
                fit_fractional_small_bins=int(np.count_nonzero((counts>0)&(counts<1))),
               fit_min=float(emin),fit_max=float(emax),rebin=rb,fit_attempt=i)
        valid=(status==0 and cov>=2 and d['ndf']>0
               and all(math.isfinite(z) for z in (mpv,width,err,amp,d['chi2'],objective))
               and emin<mode<emax and 50<=mpv<900
               and width_min*1.001<width<width_max*.999
               and err>0 and 0<amp<100 and d['chi2']>=0)
        attempts.append(d)
        if valid: candidates.append((objective,i,f,d))
    if not candidates:
        raise RuntimeError(f'Unreliable Landau fit {name}: no resolved valid minimum: {attempts}')
    _,i,f,d=min(candidates,key=lambda t:(t[0],t[1]))
    d.update(fit_n_starts=len(starts),fit_n_valid=len(candidates),
             fit_width_min=width_min,fit_width_max=width_max,
             fit_objective_span=max(t[0] for t in candidates)-min(t[0] for t in candidates))
    f.SetName(name); hh.GetXaxis().SetRange(0,0)
    if i>1 or len(candidates)<len(starts) or d['chi2']/d['ndf']>20:
        print(f'Fit multistart {name}: best={i}/{len(starts)}, valid={len(candidates)}, '
              f'width={d["landau_width"]:.4g}, deviance/ndf={d["chi2"]/d["ndf"]:.4g}',flush=True)
    return hh,f,d


def fit(h, emin, name, recipe, rebin=1, emax=850.):
    """Return independent fitted histogram and TF1, with diagnostics.
    Historic recipes retain their distinct initialization/ranges/rebinning.
    Controlled uses same fixed rebin/range for both methods.
    """
    hh=clone(h,name+'_hist'); n=hh.GetNbinsX()
    rb=historical_rebin(hh.Integral()) if recipe=='legacy_hist' else rebin if recipe=='controlled' else 1
    if n%rb: raise ValueError(f'{name}: rebin {rb} does not divide {n}')
    if rb>1: hh.Rebin(rb)
    if hh.Integral()<=0: raise RuntimeError(f'Empty spectrum {name}')
    if recipe=='controlled': return controlled_landau_fit(hh,emin,emax,name,rb)
    initial_status=-1
    if recipe in ('legacy_evt','legacy_rawavg'):
        peak=hh.GetBinCenter(hh.GetMaximumBin())
        if recipe=='legacy_rawavg': hh.GetXaxis().SetRangeUser(emin,950)
        xmin=peak*0.65 if recipe=='legacy_rawavg' else 0.
        xmax=min(peak*2.5,940.) if recipe=='legacy_rawavg' else 1000.
        if not xmin<xmax or peak<=0: raise RuntimeError(f'Invalid initial range {name}')
        f=R.TF1(name,'[0]*TMath::Landau(x,[1],[2])',xmin,xmax)
        f.SetParameters(hh.Integral(hh.GetMaximumBin(),hh.GetNbinsX())/10.,peak,0.1*peak)
        f.SetParLimits(1,0,9999); f.SetParLimits(2,0,9999)
        first=hh.Fit(f,'QRSN'); initial_status=int(first)
        if f.GetParameter(1)>0:
            xmin=max(emin,f.GetParameter(1)-2*abs(f.GetParameter(2)))
            xmax=min(f.GetParameter(1)*2.5,940.)
            if xmin>=xmax: raise RuntimeError(f'Invalid refined range {name}')
            f.SetRange(xmin,xmax)
            f.SetParameters(hh.Integral(hh.GetMaximumBin(),hh.GetNbinsX())/10.,f.GetParameter(1),0.1*f.GetParameter(1))
    else:
        xmin,xmax=emin,emax
        ax=hh.GetXaxis()
        bins=range(max(1,ax.FindBin(xmin)),min(hh.GetNbinsX(),ax.FindBin(xmax))+1)
        b=max(bins,key=hh.GetBinContent); peak=hh.GetBinCenter(b)
        f=R.TF1(name,'[0]*TMath::Landau(x,[1],[2])',xmin,xmax)
        f.SetParameters(hh.GetBinContent(b),peak,peak*0.15)
    res=hh.Fit(f,'QRSN')
    mpv=float(f.GetParameter(1)); width=float(f.GetParameter(2)); err=float(f.GetParError(1))
    status=int(res); cov=int(res.CovMatrixStatus()) if res.Get() else -1
    d=dict(mpv=mpv,mpv_err=err,landau_width=width,landau_mode=mpv-0.22278298*width,
           status=status,cov_status=cov,initial_status=initial_status,ndf=int(f.GetNDF()),chi2=float(f.GetChisquare()),
           fit_min=float(xmin),fit_max=float(xmax),rebin=rb)
    # Historical code accepted some failed fits. Do not silently turn them into constants.
    if status!=0 or cov<2 or f.GetNDF()<=0 or not all(math.isfinite(z) for z in (mpv,width,err)) or not 50<=mpv<=900 or width<=0 or err<=0:
        raise RuntimeError(f'Unreliable Landau fit {name}: {d}')
    hh.GetXaxis().SetRange(0,0)
    return hh,f,d


def mip_range(rawavg, emin, name):
    hh,f,d=fit(rawavg,emin,name,'legacy_rawavg')
    lower=d['mpv']-2*abs(d['landau_width'])
    if not (d['mpv']>emin and emin<=lower<950): lower=emin
    upper=min(d['mpv']*2,940.)
    if upper<=lower: raise RuntimeError(f'Invalid MIP interval {name}')
    return lower,upper


def diagnose(h):
    c=contents(h)
    return dict(entries=float(h.GetEntries()),integral=float(c[1:-1].sum()),
                underflow=float(c[0]),overflow=float(c[-1]),negative_bins=int((c<0).sum()))


def style():
    R.gROOT.SetBatch(True); R.gStyle.SetOptStat(0); R.gStyle.SetOptFit(0); R.gStyle.SetOptTitle(0)
    R.gStyle.SetTextFont(42); R.gStyle.SetLabelFont(42,'XYZ'); R.gStyle.SetTitleFont(42,'XYZ')
    R.gStyle.SetLabelSize(.043,'XYZ'); R.gStyle.SetTitleSize(.048,'XYZ')
    R.gStyle.SetTitleOffset(1.15,'Y'); R.gStyle.SetTitleOffset(1.1,'X')


def plot(out,name,series,ytitle,header,zero=None,yrange=None):
    """series = (label, values keyed by bar, color, marker, optional fit errors)."""
    c=R.TCanvas('c_'+name,'',800,700); c.SetLeftMargin(.16); c.SetRightMargin(.05); c.SetTopMargin(.08); c.SetBottomMargin(.13); c.SetTicks(1,1)
    allv=[v for _,vals,_,_,_ in series for v in vals.values()]
    lower=min(allv+[zero] if zero is not None else allv); upper=max(allv+[zero] if zero is not None else allv)
    # Include all errors when setting axes and leave room for legend.
    for _,vals,_,_,errors in series:
        if errors:
            lower=min(lower,min(v-errors[b] for b,v in vals.items())); upper=max(upper,max(v+errors[b] for b,v in vals.items()))
    span=max(upper-lower,abs(upper)*.025,.01)
    ymin,ymax=yrange or (lower-.16*span,upper+.65*span)
    frame=R.TH1F('frame_'+name,';DUT bar index;'+ytitle,16,-.5,15.5); frame.SetDirectory(0)
    # A frame with integer labels at bin centres avoids half-integer ticks.
    for i in range(16): frame.GetXaxis().SetBinLabel(i+1,str(i))
    frame.GetXaxis().SetLabelSize(.039); frame.GetXaxis().SetTickLength(.015); frame.GetXaxis().SetNdivisions(16,False)
    frame.SetMinimum(ymin); frame.SetMaximum(ymax); frame.Draw('AXIS')
    line=None
    if zero is not None:
        line=R.TLine(-.5,zero,15.5,zero); line.SetLineStyle(2); line.SetLineColor(R.kGray+2); line.Draw()
    leg=R.TLegend(.20,.76,.92,.86); leg.SetNColumns(2 if len(series)>2 else 1); leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42); leg.SetTextSize(.030)
    gs=[]
    for label,vals,color,marker,errors in series:
        g=R.TGraphErrors(len(vals))
        for j,b in enumerate(sorted(vals)):
            g.SetPoint(j,b,vals[b]); g.SetPointError(j,0.,errors[b] if errors else 0.)
        g.SetLineColor(color); g.SetMarkerColor(color); g.SetMarkerStyle(marker); g.SetMarkerSize(.9); g.SetLineWidth(2); g.Draw('PL SAME' if not errors else 'PL E1 SAME')
        q=stats(vals.values()); leg.AddEntry(g,f"{label} (#mu={q['mean']:.3g}, RMS={q['rms']:.3g})",'lp'); gs.append(g)
    leg.Draw()
    text=R.TLatex(); text.SetNDC(); text.SetTextColor(R.kBlack); text.SetTextAlign(11); text.SetTextFont(62); text.SetTextSize(.052); text.DrawLatex(.16,.932,'CMS')
    text.SetTextFont(52); text.SetTextSize(.039); text.DrawLatex(.278,.932,'Private Work'); text.SetTextFont(42); text.SetTextAlign(31); text.DrawLatex(.95,.932,'BTL Test Beam')
    text.SetTextAlign(21); text.SetTextColor(R.kRed+1); text.SetTextSize(.031); text.DrawLatex(.555,.875,header)
    c.Modified(); c.Update(); c.SaveAs(str(out/(name+'.pdf'))); c.SaveAs(str(out/(name+'.png'))); c.Close()


def series_side(label,values,side,marker=20,errors=None):
    return (label,{b:values[b,side] for b in range(16)}, R.kRed+1 if side=='L' else R.kBlue+1,marker,
            {b:errors[b,side] for b in range(16)} if errors else None)


def export_factors(out, vov, th, lo, tof, combined):
    for fname,vals in [('TOFHIR_calibration_factors',tof),('TOFHIR_LO_calibration_factors',combined)]:
        write_csv(out/(fname+'.csv'),[dict(bar=b,side=s,vov=f'{vov:.2f}',th=th,calib=vals[b,s]) for b,s in CHANNELS])
        with open(out/(fname+'.txt'),'w') as f:
            f.write('# bar side calib\n')
            for b,s in CHANNELS: f.write(f'{b} {s} {vals[b,s]:.17g}\n')
    write_csv(out/'LO_calibration_factors.csv',[dict(bar=b,side=s,calib=lo[b,s]) for b,s in CHANNELS])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True); p.add_argument('--lo-dir',type=Path,required=True); p.add_argument('--min-energy',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True); p.add_argument('--profile',choices=['historical','controlled'],required=True)
    p.add_argument('--selection',choices=['all','mip'],default='all',help='Controlled only: common raw MIP selection or no extra MIP cut; both require in-range pair')
    p.add_argument('--vov',type=float,default=3.); p.add_argument('--threshold',type=int,default=12); p.add_argument('--rebin',type=int,default=1); p.add_argument('--fit-max',type=float,default=850.)
    p.add_argument('--library',default='./lib/libTBStudies.so'); p.add_argument('--raw-cfg',type=Path,required=True,help='Actual cfg used to generate this step1 (for provenance and raw check)')
    p.add_argument('--label',default='PKU AA (FE4587)'); p.add_argument('--threshold-type',choices=['1','2','E'],default='2')
    p.add_argument('--historical-dir',type=Path,default=None,help='Compare recovered old coefficients (only PKU AA 3 V th12)')
    a=p.parse_args()
    global R,np
    import ROOT as R
    import numpy as np
    R.PyConfig.IgnoreCommandLineOptions=True; style(); R.TH1.AddDirectory(False)
    if R.gSystem.Load(a.library)<0: raise RuntimeError('Failed to load '+a.library)
    if a.profile=='controlled':
        R.Math.MinimizerOptions.SetDefaultMinimizer('Minuit2','Migrad')
        R.Math.MinimizerOptions.SetDefaultStrategy(2)
        R.Math.MinimizerOptions.SetDefaultMaxFunctionCalls(20000)
    if a.rebin<1 or not 0<a.fit_max<=1024: p.error('Invalid controlled fit options')
    if a.profile=='historical' and (a.selection!='all' or a.rebin!=1 or a.fit_max!=850): p.error('Historical profile has fixed per-method selection and fit recipes')
    # Require explicit cfg attestation; check known fields, but cannot authenticate ROOT provenance.
    import re
    cfg=a.raw_cfg.read_text(); inp=re.search(r'<Input>(.*?)</Input>',cfg,re.S)
    if not inp: raise ValueError('Missing Input block')
    keys=dict(re.findall(r'^[ \t]*(\w+)[ \t]+([^\s#]+)',inp[1],re.M))
    if keys.get('interCalibration')!='0' or keys.get('interCalibration_ref')!='0': raise ValueError('Input cfg must have both calibrations disabled')
    if keys.get('vth')!='vth'+a.threshold_type: raise ValueError('Threshold type inconsistent with cfg')
    if a.historical_dir and (a.vov!=3. or a.threshold!=12 or a.threshold_type!='2'): p.error('Historical reference corresponds to 3 V, T2 12')
    lo={m:read_lo(a.lo_dir/f'LO_{m}.csv') for m in MODES}
    if abs(sum(1/v for v in lo['global'].values())/32-1)>1e-4: raise ValueError('LO_global is not globally normalized')
    expected=normalize({k:1/v for k,v in lo['global'].items()},'separated_side')
    if max(abs(expected[k]-lo['separated_side'][k]) for k in CHANNELS)>1e-5: raise ValueError('Inconsistent LO normalizations')
    emin=read_min_energy(a.min_energy,a.vov)
    if a.profile=='controlled' and a.fit_max<=max(emin.values()): p.error('Fit max <= minimum energy')
    f=R.TFile.Open(a.input,'READ')
    if not f or f.IsZombie(): raise RuntimeError('Cannot open step1 '+a.input)
    a.out.mkdir(parents=True,exist_ok=False); (a.out/'raw_input.cfg').write_text(cfg)
    (a.out/'settings.json').write_text(json.dumps({**{k:str(v) for k,v in vars(a).items()},'ROOT':str(R.gROOT.GetVersion()),'numpy':np.__version__,'fit_revision':'controlled_integrated_poisson_deviance_v4' if a.profile=='controlled' else 'historical_original', 'controlled_fit_objective':'Poisson deviance with bin-average model; fractional bins treated as fitting contrast', 'controlled_width_min_au':4.0},indent=2)+'\n')
    rfile=R.TFile.Open(str(a.out/'spectra.root'),'RECREATE')
    if not rfile or rfile.IsZombie(): raise RuntimeError('Cannot create output ROOT')
    raw_checks=[]; results={}; allrows=[]; diffrows=[]; summaries=[]
    for method in ('histogram','event_by_event'):
        for mode in MODES:
            results[method,mode]={'lo':lo[mode],'mpv':{},'raw':{},'diagnostics':{},'closure':{},'err':{}}
    tag=f'Vov{a.vov:.2f}_th{a.threshold:02d}'
    def save(h,ff=None):
        rfile.cd(); h.Write()
        if ff: ff.Write()
    try:
        # First pass: exact raw-hist validation and LO fits for all four cases.
        # Keep only selected energies; second pass rereads the tree, avoiding memory across bars.
        selections={}
        for b in range(16):
            print(f'LO fits: DUT bar {b:02d}',flush=True)
            hs={s:require(f.Get(f'h1_energy_bar{b:02d}{s}_{tag}'),f'h1_energy_bar{b:02d}{s}_{tag}','TH1') for s in ('L','R','L-R')}
            tree=require(f.Get(f'data_bar{b:02d}L-R_{tag}'),f'data_bar{b:02d}L-R_{tag}','TTree')
            energies=dict(zip(('L','R'),read_events(tree)))
            avg=(energies['L'].astype(np.float32)+energies['R'].astype(np.float32))*np.float32(.5)
            for s in ('L','R','L-R'):
                h=hs[s]; ax=h.GetXaxis()
                if h.GetNbinsX()!=512 or abs(ax.GetXmin())>1e-9 or abs(ax.GetXmax()-1024)>1e-9 or ax.GetXbins().GetSize()!=0: raise ValueError('Expected 512 uniform bins 0--1024: '+h.GetName())
                rebuilt=from_events(h,f'check_raw_b{b:02d}_{s}',avg if s=='L-R' else energies[s]); orig=contents(h); rec=contents(rebuilt)
                delta=float(np.abs(orig-rec).sum()); raw_checks.append(dict(bar=b,side=s,tree_entries=len(avg),hist_entries=h.GetEntries(),l1_bin_difference=delta,**diagnose(rebuilt)))
                if delta>0.01 or abs(h.GetEntries()-len(avg))>0.01:
                    write_csv(a.out/'raw_checks.csv',raw_checks)
                    raise RuntimeError(f'Raw histogram and tree differ: bar {b} {s} (L1={delta}); no constants exported')
                save(clone(h,f'raw_stored_b{b:02d}_{s}'))
            bounds=mip_range(hs['L-R'],emin[b],f'mip_b{b:02d}') if a.profile=='historical' or a.selection=='mip' else None
            selections[b]=bounds
            pair=(energies['L']>=0)&(energies['L']<1024)&(energies['R']>=0)&(energies['R']<1024)
            mip=(avg>=bounds[0])&(avg<bounds[1]) if bounds else np.ones(len(avg),dtype=bool)
            for method,mode in results:
                info=results[method,mode]; recipe='controlled' if a.profile=='controlled' else 'legacy_hist' if method=='histogram' else 'legacy_evt'
                mask=pair&mip if a.profile=='controlled' else mip if method=='event_by_event' else np.ones(len(avg),dtype=bool)
                for s in ('L','R'):
                    k=b,s; x=energies[s][mask]; prefix=f'{method}_{mode}_b{b:02d}{s}'
                    raw=from_events(hs[s],prefix+'_raw_selected',x); save(raw)
                    # For historic histogram recipe use actual stored raw histogram.
                    hsource=hs[s] if recipe=='legacy_hist' else raw
                    factor=info['lo'][k]
                    if method=='histogram': h=remap(hsource,factor,prefix+'_LO',legacy=recipe=='legacy_hist')
                    else:
                        xx=(x*factor).astype(np.float32) if recipe=='legacy_evt' else x*factor
                        h=from_events(hs[s],prefix+'_LO',xx)
                    save(h)
                    hh,ff,d=fit(h,emin[b],prefix+'_fitLO',recipe,a.rebin,a.fit_max); save(hh,ff)
                    info['mpv'][k]=d['mpv']; info['diagnostics'][k]={**d,**diagnose(h),'selected_events':int(mask.sum()),'raw_pairs_in_range':int(pair.sum()),'mip_min':bounds[0] if bounds else '', 'mip_max':bounds[1] if bounds else ''}
        write_csv(a.out/'raw_checks.csv',raw_checks)
        write_csv(a.out/'selection.csv',[dict(method=m,mode=n,bar=b,side=s,**info['diagnostics'][b,s]) for (m,n),info in results.items() for b,s in CHANNELS])
        for (method,mode),info in results.items():
            info['tof']=normalize(info['mpv'],mode); info['combined']={k:info['lo'][k]*info['tof'][k] for k in CHANNELS}
        # Second pass: apply factors event-by-event and refit the combined spectrum.
        # In the historical profile, histogram-derived factors are applied to all original events,
        # event-derived factors to its MIP-selected events. This is not an independent sample.
        for b in range(16):
            print(f'Closure: DUT bar {b:02d}',flush=True)
            tree=f.Get(f'data_bar{b:02d}L-R_{tag}'); energies=dict(zip(('L','R'),read_events(tree)))
            avg=(energies['L'].astype(np.float32)+energies['R'].astype(np.float32))*np.float32(.5)
            pair=(energies['L']>=0)&(energies['L']<1024)&(energies['R']>=0)&(energies['R']<1024)
            bounds=selections[b]; mip=(avg>=bounds[0])&(avg<bounds[1]) if bounds else np.ones(len(avg),dtype=bool)
            for (method,mode),info in results.items():
                recipe='controlled' if a.profile=='controlled' else 'legacy_hist' if method=='histogram' else 'legacy_evt'
                mask=pair&mip if a.profile=='controlled' else mip if method=='event_by_event' else np.ones(len(avg),dtype=bool)
                for s in ('L','R'):
                    k=b,s; x=energies[s][mask]; template=f.Get(f'h1_energy_bar{b:02d}{s}_{tag}'); prefix=f'{method}_{mode}_b{b:02d}{s}'
                    for stage,factor in [('raw',1.),('TOFHIR_only',info['tof'][k]),('combined',info['combined'][k])]:
                        xx=x*factor
                        if recipe=='legacy_evt': xx=xx.astype(np.float32)
                        h=from_events(template,prefix+'_'+stage+'_evt',xx); save(h)
                        hh,ff,d=fit(h,emin[b],prefix+'_fit_'+stage,recipe,a.rebin,a.fit_max); save(hh,ff)
                        if stage=='combined': info['closure'][k]=d['mpv']; info['err'][k]=d['mpv_err']
                        allrows.append(dict(method=method,mode=mode,bar=b,side=s,stage=stage,LO=info['lo'][k],TOFHIR=info['tof'][k],combined=info['combined'][k],**d,**diagnose(h),selected_events=int(mask.sum())))
                    allrows.append(dict(method=method,mode=mode,bar=b,side=s,stage='LO',LO=info['lo'][k],TOFHIR=info['tof'][k],combined=info['combined'][k],**{k2:v for k2,v in info['diagnostics'][k].items() if k2 not in ('raw_pairs_in_range','mip_min','mip_max')}))
        # CSV schemas are identical; full selection information was saved after pass one.
        write_csv(a.out/'fits.csv',allrows)
        # Export only after every fit has passed.
        for (method,mode),info in results.items():
            out=a.out/method/mode; out.mkdir(parents=True)
            export_factors(out,a.vov,a.threshold,info['lo'],info['tof'],info['combined'])
            for s in ('L','R'):
                for quantity in ('lo','tof','combined','mpv','closure'):
                    summaries.append(dict(comparison=method,mode=mode,side=s,quantity=quantity,**stats(info[quantity][b,s] for b in range(16))))
        header=f'{a.label} | V_{{ov}} = {a.vov:.2f} V | i_{{th{a.threshold_type}}} = {a.threshold} DAC'
        plotdir=a.out/'plots'; plotdir.mkdir()
        for mode in MODES:
            h=results['histogram',mode]; e=results['event_by_event',mode]
            for quantity,label in [('tof','TOFHIR'),('combined','Combined')]:
                vals={k:percent(e[quantity][k],h[quantity][k]) for k in CHANNELS}
                for b,s in CHANNELS: diffrows.append(dict(comparison='event_minus_hist',mode=mode,quantity=quantity,bar=b,side=s,base=h[quantity][b,s],test=e[quantity][b,s],delta=e[quantity][b,s]-h[quantity][b,s],percent=vals[b,s]))
                for s in ('L','R'): summaries.append(dict(comparison='event_minus_hist_percent',mode=mode,side=s,quantity=quantity,**stats(vals[b,s] for b in range(16))))
                plot(plotdir,f'{label}_method_relativeDifference_{mode}',[series_side(s,vals,s,20 if s=='L' else 21) for s in ('L','R')],'(Event - hist) / hist [%]',header,0.)
                plot(plotdir,f'{label}_method_comparison_{mode}',[series_side(f'{s} {method}',info[quantity],s,20 if method=='hist' else 24) for s in ('L','R') for method,info in [('hist',h),('event',e)]],label+' calibration factor',header,1.)
        for method in ('histogram','event_by_event'):
            g=results[method,'global']; side=results[method,'separated_side']
            for quantity,label in [('lo','LO'),('tof','TOFHIR'),('combined','Combined')]:
                vals={k:percent(side[quantity][k],g[quantity][k]) for k in CHANNELS}
                for b,s in CHANNELS: diffrows.append(dict(comparison='side_minus_global',mode=method,quantity=quantity,bar=b,side=s,base=g[quantity][b,s],test=side[quantity][b,s],delta=side[quantity][b,s]-g[quantity][b,s],percent=vals[b,s]))
                for s in ('L','R'): summaries.append(dict(comparison='side_minus_global_percent',mode=method,side=s,quantity=quantity,**stats(vals[b,s] for b in range(16))))
                plot(plotdir,f'{label}_global_vs_side_relativeDifference_{method}',[series_side(s,vals,s,20 if s=='L' else 21) for s in ('L','R')],'(Side - global) / global [%]',header,0.)
            allv=[info['closure'][k]+sign*info['err'][k] for info in (g,side) for k in CHANNELS for sign in (-1,1)]
            span=max(max(allv)-min(allv),10.); yrange=(min(allv)-.20*span,max(allv)+.70*span)
            for mode,info in [('global',g),('separated_side',side)]:
                plot(plotdir,f'MPV_{mode}_calibration_LR_{method}',[series_side(s,info['closure'],s,20 if s=='L' else 21,info['err']) for s in ('L','R')],'Combined-calibrated Landau MPV [a.u.]',header,yrange=yrange)
                ratios={b:info['closure'][b,'L']/info['closure'][b,'R'] for b in range(16)}
                plot(plotdir,f'MPV_ratio_{mode}_{method}',[('L/R',ratios,R.kBlack,20,None)],'MPV_{L}/MPV_{R}',header,1.)
        write_csv(a.out/'differences.csv',diffrows); write_csv(a.out/'summary.csv',summaries)
        if a.historical_dir:
            hist=read_txt(a.historical_dir/'Global_Calib_factors_Simona.txt'); evt=read_txt(a.historical_dir/'Global_Calib_factors_Carlo.txt'); thist=read_txt(a.historical_dir/'TOFHIR_intercalibration_factors_SIMONA.txt'); tev={k:evt[k]/(hist[k]/thist[k]) for k in CHANNELS}
            oldrows=[]
            for method,oldc,oldt in [('histogram',hist,thist),('event_by_event',evt,tev)]:
                info=results[method,'global']
                for quantity,old in [('combined',oldc),('tof',oldt)]:
                    for b,s in CHANNELS:
                        k=b,s; new=info[quantity][k]
                        oldrows.append(dict(method=method,quantity=quantity,bar=b,side=s,old=old[k],new=new,percent=percent(new,old[k])))
            write_csv(a.out/'historical_comparison.csv',oldrows)
    except Exception as exc:
        (a.out/'FAILED.txt').write_text(repr(exc)+'\n')
        if raw_checks: write_csv(a.out/'raw_checks.csv',raw_checks)
        partial=[dict(method=m,mode=n,bar=b,side=s,**d) for (m,n),info in results.items() for (b,s),d in info['diagnostics'].items()]
        if partial: write_csv(a.out/'selection_partial.csv',partial)
        if allrows: write_csv(a.out/'fits_partial.csv',allrows)
        raise
    finally:
        rfile.Close(); f.Close()
    (a.out/'SUCCESS').write_text('All raw checks and fit acceptance checks passed. Inspect fit diagnostics before physics use.\n')
    print('Completed:',a.out,flush=True)

if __name__=='__main__': main()
