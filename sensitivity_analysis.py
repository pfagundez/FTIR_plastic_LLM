#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sensitivity_analysis.py
=======================
Quantitative sensitivity of the FTIR-Plastics audit findings to the chosen
analytical thresholds and classification criteria.

It re-runs the audit while perturbing, one factor at a time:
  (A) a global multiplicative scale k on ALL absolute band-depth thresholds,
  (B) each individual diagnostic threshold by +/-50%,
  (C) the band-depth window half-widths w and W,
  (D) the low-signal recovery gate H,
  (E) the carbonyl guard on the PS rule,
  (F) the rounding precision of the duplicate hash.

It also summarises the global-scale sweep (A) as min-max ranges of each count
over k = 0.8-1.2 (global +/-20 %) and over the full sweep k = 0.5-1.5.

For each perturbation it reports the three headline counts:
  PS->PP mislabels, PVC->PS mislabels, and unclassifiable (weak) spectra,
and, for (F), the number of exact-duplicate copies.

Usage:  python3 -I sensitivity_analysis.py /path/to/plastics_raw [--out OUTDIR]
Deps:   NumPy (+ matplotlib for the figure; skipped if unavailable).
"""
import sys, os, glob, csv, argparse, hashlib
from collections import Counter
import numpy as np

MATS = ['HDPE', 'LDPE', 'PET', 'PP', 'PS', 'PVC']
F2C  = {'HDPE':'PE','LDPE':'PE','PET':'PET','PP':'PP','PS':'PS','PVC':'PVC'}

# Diagnostic band centres and their default half-windows w (W is global).
BANDS = {  # name: (centre, w)
    'CO':(1715,10),'co2':(1240,8),'ring':(1017,6),'rk':(720,8),
    'me':(1376,6),'me2':(997,6),'ph':(696,6),'ph756':(756,6),
    'ph1492':(1492,6),'ph1601':(1601,6),'cCl':(615,10),'ch':(2915,10)}

# Default thresholds (the values used in the audit).
P0 = dict(
    CO=0.025, co2=0.01, ring=0.02, rk=0.03,        # PET
    me=0.03, me2=0.01,                              # PP
    ph=0.03, ph_rel=0.18,                           # PS phenyl
    c756=0.015, c1492=0.012, c1601=0.008,           # PS companions (abs)
    c756_rel=0.12, c1492_rel=0.10,                  # PS companions (rel)
    COguard=0.025,                                  # PS carbonyl guard
    cCl=0.008, ch_pvc=0.05,                         # PVC
    ch=0.03, rk_pe=0.03, CO_pe=0.02,                # PE
    Hgate=0.03)
# Which thresholds are absolute band depths (scaled by the global factor k).
ABS_KEYS = ['CO','co2','ring','rk','me','me2','ph','c756','c1492','c1601',
            'COguard','cCl','ch','rk_pe','CO_pe','Hgate']

# Ranges of the global scale k summarised in sensitivity_summary.csv.
K_BAND_20 = (0.8, 1.2)   # "global +/-20 %" range
K_FULL    = (0.5, 1.5)   # full sweep of the global scale


def load(fp):
    wn, T = [], []
    for line in open(fp, encoding='utf-8', errors='ignore'):
        p = line.strip().split(',')
        if len(p) >= 2:
            try: wn.append(float(p[0])); T.append(float(p[1]))
            except ValueError: pass
    wn = np.array(wn); T = np.array(T); o = np.argsort(wn)
    return wn[o], T[o], 2.0 - np.log10(np.clip(T[o], 1e-3, None))


def dpt(wn, A, c, w, W):
    m = (wn >= c-w) & (wn <= c+w)
    if m.sum() == 0: return 0.0
    loc = (wn >= c-W) & (wn <= c+W)
    return float(A[m].max() - np.median(A[loc]))


def depths_for(wn, A, wscale=1.0, W=28.0):
    """Band-depth vector + fingerprint max H, for given window settings."""
    d = {name: dpt(wn, A, c, max(2.0, w*wscale), W) for name,(c,w) in BANDS.items()}
    d['H'] = float(A[(wn>=600)&(wn<=1800)].max())
    return d


def classify(d, folder, p):
    """Two-stage classifier on a precomputed depth dict d and threshold set p."""
    H = d['H']; r = (lambda v: v/H) if H > 1e-6 else (lambda v: 0.0)
    # Stage 1 - strict, folder-blind
    s = 'weak'
    if d['CO']>p['CO'] and d['co2']>p['co2'] and d['ring']>p['ring'] and d['rk']>p['rk']:
        s = 'PET'
    elif d['me']>p['me'] and d['me2']>p['me2']:
        s = 'PP'
    else:
        phenyl = d['ph']>p['ph'] or (H>0.03 and r(d['ph'])>p['ph_rel'])
        comp   = (d['ph756']>p['c756'] or d['ph1492']>p['c1492'] or d['ph1601']>p['c1601']
                  or (H>0.03 and (r(d['ph756'])>p['c756_rel'] or r(d['ph1492'])>p['c1492_rel'])))
        if phenyl and comp and d['CO']<p['COguard']:
            s = 'PS'
        elif d['cCl']>p['cCl'] and d['ch']<p['ch_pvc']:
            s = 'PVC'
        elif d['ch']>p['ch'] and d['rk']>p['rk_pe'] and d['CO']<p['CO_pe']:
            s = 'PE'
    if s != 'weak':
        return s
    # Stage 2 - folder-restricted relative recovery
    cls = F2C[folder]
    if H < p['Hgate']:
        return 'weak'
    if cls=='PP'  and (d['me']>2*p['me'] or r(d['me'])>0.30): return 'PP'
    if cls=='PS'  and d['ph']>p['ph'] and r(d['ph'])>0.15 and d['CO']<p['COguard']: return 'PS'
    if cls=='PVC' and (d['cCl']>0.75*p['cCl'] or r(d['cCl'])>0.05) and d['ch']<p['ch_pvc'] and r(d['cCl'])>0.03: return 'PVC'
    if cls=='PET' and d['CO']>0.6*p['CO'] and d['co2']>0.5*p['co2'] and r(d['ring'])>0.08: return 'PET'
    if cls=='PE'  and r(d['ch'])>0.25 and r(d['rk'])>0.10 and d['CO']<p['CO_pe']: return 'PE'
    return 'weak'


def counts(depth_list, folders, p):
    ps_pp = pvc_ps = weak = other = 0
    for d, fo in zip(depth_list, folders):
        det = classify(d, fo, p)
        dec = F2C[fo]
        if det == 'weak':
            weak += 1
        elif det != dec:
            if dec=='PS' and det=='PP': ps_pp += 1
            elif dec=='PVC' and det=='PS': pvc_ps += 1
            else: other += 1
    return ps_pp, pvc_ps, weak, other


def scaled(p, k):
    q = dict(p)
    for key in ABS_KEYS: q[key] = p[key]*k
    return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base', nargs='?', default='plastics_raw')
    ap.add_argument('--out', default='.')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # ---- load once, cache default-window depths + raw spectra for hashing ---- #
    folders, depth0, specs = [], [], []
    for folder in MATS:
        for fp in sorted(glob.glob(os.path.join(args.base, folder, '*.csv'))):
            wn, T, A = load(fp)
            if len(wn) < 500: continue
            folders.append(folder)
            depth0.append(depths_for(wn, A))
            specs.append((wn, T))
    n = len(folders)
    base = counts(depth0, folders, P0)
    print("Baseline (n=%d): PS->PP=%d  PVC->PS=%d  total=%d  weak=%d  other=%d"
          % (n, base[0], base[1], base[0]+base[1], base[2], base[3]))

    rows = []  # (analysis, setting, ps_pp, pvc_ps, total, weak)

    # (A) global scale k on all absolute thresholds -------------------------- #
    for k in [0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4,1.5]:
        c = counts(depth0, folders, scaled(P0, k))
        rows.append(('A_global_scale', 'k=%.1f'%k, c[0], c[1], c[0]+c[1], c[2]))

    # (B) one-at-a-time +/-50% on each key threshold ------------------------- #
    for key in ['CO','me','me2','ph','c756','c1492','cCl','COguard','Hgate']:
        for f,tag in [(0.5,'-50%'),(1.5,'+50%')]:
            q = dict(P0); q[key] = P0[key]*f
            c = counts(depth0, folders, q)
            rows.append(('B_single_%s'%key, tag, c[0], c[1], c[0]+c[1], c[2]))

    # (C) band-depth window widths ------------------------------------------- #
    win_cache = {}
    for wscale, W in [(0.67,28),(1.0,28),(1.5,28),(1.0,20),(1.0,40)]:
        dl = [depths_for(wn, A, wscale, W) for (wn,T) in specs
              for A in [2.0-np.log10(np.clip(T,1e-3,None))]]
        c = counts(dl, folders, P0)
        rows.append(('C_window', 'w*%.2f_W%d'%(wscale,W), c[0], c[1], c[0]+c[1], c[2]))

    # (D) signal gate H ------------------------------------------------------ #
    for hg in [0.01,0.02,0.03,0.05,0.08]:
        q = dict(P0); q['Hgate'] = hg
        c = counts(depth0, folders, q)
        rows.append(('D_Hgate', 'H=%.2f'%hg, c[0], c[1], c[0]+c[1], c[2]))

    # (E) carbonyl guard ----------------------------------------------------- #
    for g in [0.015,0.020,0.025,0.030,0.040]:
        q = dict(P0); q['COguard'] = g
        c = counts(depth0, folders, q)
        rows.append(('E_COguard', 'CO<%.3f'%g, c[0], c[1], c[0]+c[1], c[2]))

    # (F) duplicate-hash precision ------------------------------------------- #
    dup_rows = []
    for dec in [3,4,5]:
        seen = {}; copies = 0
        for (wn,T) in specs:
            h = hashlib.md5(np.round(np.column_stack([wn,T]),dec).tobytes()).hexdigest()
            if h in seen: copies += 1
            seen[h] = seen.get(h,0)+1
        groups = sum(1 for v in seen.values() if v>1)
        dup_rows.append(('F_dup_precision','round=%d'%dec,groups,copies,n-copies))

    # ---- write tables ------------------------------------------------------ #
    tp = os.path.join(args.out,'sensitivity_thresholds.csv')
    with open(tp,'w',newline='') as f:
        w=csv.writer(f); w.writerow(['analysis','setting','PS->PP','PVC->PS','total_mislabelled','unclassifiable'])
        for r in rows: w.writerow(r)
    dp = os.path.join(args.out,'sensitivity_duplicates.csv')
    with open(dp,'w',newline='') as f:
        w=csv.writer(f); w.writerow(['analysis','setting','duplicate_groups','duplicate_copies','unique'])
        for r in dup_rows: w.writerow(r)

    # ---- console summary --------------------------------------------------- #
    def block(tag):
        print('\n'+tag); print('  %-14s %7s %7s %7s %7s'%('setting','PS>PP','PVC>PS','total','weak'))
        for r in rows:
            if r[0]==tag: print('  %-14s %7d %7d %7d %7d'%(r[1],r[2],r[3],r[4],r[5]))
    for t in ['A_global_scale','C_window','D_Hgate','E_COguard']: block(t)
    print('\nB_single (one-at-a-time +/-50%)')
    print('  %-14s %7s %7s %7s %7s'%('threshold','PS>PP','PVC>PS','total','weak'))
    for r in rows:
        if r[0].startswith('B_single'):
            print('  %-10s %-3s %7d %7d %7d %7d'%(r[0].replace('B_single_',''),r[1],r[2],r[3],r[4],r[5]))
    print('\nF_dup_precision'); print('  %-10s %7s %7s %7s'%('round','groups','copies','unique'))
    for r in dup_rows: print('  %-10s %7d %7d %7d'%(r[1],r[2],r[3],r[4]))

    # ---- global-scale ranges ---------------------------------------------- #
    def _in(k, lo, hi): return lo - 1e-9 <= k <= hi + 1e-9
    summ = []
    for label, (lo, hi) in [('global +/-20 % (k 0.8-1.2)', K_BAND_20),
                            ('full sweep (k 0.5-1.5)', K_FULL)]:
        sel = [r for r in rows if r[0]=='A_global_scale'
               and _in(float(r[1].split('=')[1]), lo, hi)]
        mm = lambda i: (min(r[i] for r in sel), max(r[i] for r in sel))
        summ.append((label, len(sel), *mm(2), *mm(3), *mm(4), *mm(5)))
    sp = os.path.join(args.out, 'sensitivity_summary.csv')
    with open(sp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['range','n_k_values','PS->PP_min','PS->PP_max','PVC->PS_min','PVC->PS_max',
                    'total_min','total_max','unclassifiable_min','unclassifiable_max'])
        for r in summ: w.writerow(r)
    print('\nGlobal-scale ranges (from the A_global_scale rows):')
    for r in summ:
        print('  %-28s n=%2d  PS->PP %d-%d | PVC->PS %d-%d | total %d-%d | unclassifiable %d-%d'
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9]))

    # ---- figure (global-scale stability) ----------------------------------- #
    try:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        A = [r for r in rows if r[0]=='A_global_scale']
        ks=[float(r[1].split('=')[1]) for r in A]
        plt.figure(figsize=(7,4.3))
        plt.plot(ks,[r[2] for r in A],'o-',label='PS->PP',lw=2)
        plt.plot(ks,[r[3] for r in A],'s-',label='PVC->PS',lw=2)
        plt.plot(ks,[r[4] for r in A],'^-',label='total mislabelled',lw=2)
        plt.axvspan(K_BAND_20[0],K_BAND_20[1],color='0.9',zorder=0,label='+/-20% band')
        plt.xlabel('global threshold scale  k  (x default)'); plt.ylabel('spectra flagged')
        plt.title('Mislabel counts vs. absolute-threshold scaling')
        plt.legend(); plt.grid(alpha=.3); plt.tight_layout()
        figp=os.path.join(args.out,'sensitivity_global_scale.png')
        plt.savefig(figp,dpi=300); print('\nFigure: '+figp)
    except Exception as e:
        print('\n(figure skipped: %s)'%e)

    print('\nTables: %s , %s , %s'%(tp,dp,sp))


if __name__ == '__main__':
    main()
