#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
audit_ftir_plastics.py
======================

Complete, self-contained audit of the public FTIR-Plastics dataset
(Villegas-Camacho et al., *Data in Brief* 55 (2024) 110612; FTIR-Plastics-C4,
3000 spectra at 4 cm-1). Given one subfolder per declared class, each holding the
original JASCO %T CSV files, this script identifies, in a single pass:

  1. DUPLICATE spectra     - byte-identical spectral content (exact duplicates),
                             grouped so that one representative is kept and the
                             rest are reported as copies.
  2. MISLABELLED spectra   - spectra whose diagnostic FTIR bands correspond to a
                             polymer other than the one named by their folder.
  3. UNCLASSIFIABLE spectra - spectra too weak/noisy to assign to any class under
                             a transparent presence/absence rule ("weak").

Everything rests on one interpretable quantity, the local band depth
D(c) = max A[c +/- w] - median A[c +/- W], applied to the unique diagnostic
bands of each polymer. There is no trained model and nothing to overfit: the
thresholds are fixed, physical band-intensity cutoffs.

Outputs (written next to this script, or to --out):
  audit_all_spectra.csv     one row per spectrum: folder, file, status, detected class
  audit_mislabelled.csv     the mislabelled spectra only
  audit_unclassifiable.csv  the weak / low-signal spectra only
  audit_duplicates.csv      duplicate groups (representative + copies)
  audit_summary.txt         human-readable counts

Usage:
    python3 -I audit_ftir_plastics.py /path/to/plastics_raw [--out OUTDIR]

Layout expected:
    plastics_raw/HDPE/*.csv  plastics_raw/LDPE/*.csv  plastics_raw/PET/*.csv
    plastics_raw/PP/*.csv    plastics_raw/PS/*.csv     plastics_raw/PVC/*.csv

Dependencies: Python 3 + NumPy only (json, csv, hashlib, glob are stdlib).
"""

import sys, os, glob, csv, json, hashlib, argparse
from collections import Counter, defaultdict
import numpy as np

# --------------------------------------------------------------------------- #
# Configuration                                                               #
# --------------------------------------------------------------------------- #
MATS = ['HDPE', 'LDPE', 'PET', 'PP', 'PS', 'PVC']            # folder names
# Folder label -> chemical class. HDPE and LDPE are both polyethylene (PE):
# they are indistinguishable by mid-IR diagnostic bands.
F2C = {'HDPE': 'PE', 'LDPE': 'PE', 'PET': 'PET',
       'PP': 'PP', 'PS': 'PS', 'PVC': 'PVC'}

# Common wavenumber grid for the processed spectra (400-4000 cm-1, 4 cm-1 step).
GRID = np.arange(400, 4000 + 1, 4.0)
FINGERPRINT = (GRID >= 600) & (GRID <= 1800)


# --------------------------------------------------------------------------- #
# I/O and spectral primitives                                                 #
# --------------------------------------------------------------------------- #
def load(fp):
    """Read a JASCO 'wavenumber, %transmittance' CSV.

    Returns (wavenumber[asc], absorbance). Lines without two parseable floats
    are skipped, so file headers/footers are ignored automatically.
    Absorbance: A = 2 - log10(T) for T in percent, clipped at T >= 1e-3.
    """
    wn, T = [], []
    for line in open(fp, encoding='utf-8', errors='ignore'):
        p = line.strip().split(',')
        if len(p) >= 2:
            try:
                wn.append(float(p[0])); T.append(float(p[1]))
            except ValueError:
                pass
    wn = np.array(wn); T = np.array(T)
    order = np.argsort(wn)
    wn, T = wn[order], T[order]
    A = 2.0 - np.log10(np.clip(T, 1e-3, None))
    return wn, T, A


def spectral_hash(wn, T):
    """MD5 over the rounded (wavenumber, %T) pairs.

    Two files are exact duplicates iff their spectral content is identical,
    regardless of differing header metadata (sample name, date, ...).
    Rounding to 4 decimals matches the precision stored by the instrument.
    """
    key = np.round(np.column_stack([wn, T]), 4).tobytes()
    return hashlib.md5(key).hexdigest()


def dpt(wn, A, c, w=6, W=28):
    """Local band depth D(c) = peak height (c +/- w) minus local median baseline
    (c +/- W). The median baseline is insensitive to the band itself, so D(c)
    reports the band's prominence, not its absolute absorbance."""
    m = (wn >= c - w) & (wn <= c + w)
    if m.sum() == 0:
        return 0.0
    loc = (wn >= c - W) & (wn <= c + W)
    return float(A[m].max() - np.median(A[loc]))


# --------------------------------------------------------------------------- #
# Two-stage classifier                                                        #
# --------------------------------------------------------------------------- #
def strict(wn, A):
    """Stage 1 - absolute, folder-blind presence/absence rule on unique
    diagnostic bands. Returns a material or 'weak'. Never looks at the folder,
    so it can contradict the declared label (that is the audit)."""
    H  = A[(wn >= 600) & (wn <= 1800)].max()
    rp = (lambda v: v / H) if H > 1e-6 else (lambda v: 0.0)

    CO    = dpt(wn, A, 1715, 10)   # PET / carbonyl ester C=O
    co2   = dpt(wn, A, 1240, 8)    # PET ester C-O
    ring  = dpt(wn, A, 1017)       # PET aromatic ring
    rk    = dpt(wn, A, 720, 8)     # PET / PE 720
    me    = dpt(wn, A, 1376)       # PP methyl sym. deformation
    me2   = dpt(wn, A, 997)        # PP helix band
    ph    = dpt(wn, A, 696)        # PS phenyl (monosubstituted benzene)
    ph756 = dpt(wn, A, 756)        # PS companion
    ph1492= dpt(wn, A, 1492)       # PS companion
    ph1601= dpt(wn, A, 1601)       # PS aromatic ring (weak, optional)
    cCl   = dpt(wn, A, 615, 10)    # PVC C-Cl stretch
    ch    = dpt(wn, A, 2915, 10)   # PE / aliphatic C-H stretch

    # PET: full fingerprint (carbonyl AND ester AND ring AND 720).
    if CO > 0.025 and co2 > 0.01 and ring > 0.02 and rk > 0.03:
        return 'PET'
    # PP: methyl 1376 + helix 997.
    if me > 0.03 and me2 > 0.01:
        return 'PP'
    # PS: strong phenyl 696 confirmed by companions 756/1492 (NOT the weak 1601),
    #     with a carbonyl guard so styrene-acrylics stay separate.
    phenyl = ph > 0.03 or (H > 0.03 and rp(ph) > 0.18)
    comp   = (ph756 > 0.015 or ph1492 > 0.012 or ph1601 > 0.008
              or (H > 0.03 and (rp(ph756) > 0.12 or rp(ph1492) > 0.10)))
    if phenyl and comp and CO < 0.025:
        return 'PS'
    # PVC: C-Cl present and no strong C-H stretch.
    if cCl > 0.008 and ch < 0.05:
        return 'PVC'
    # PE: strong C-H stretch + 720, no carbonyl.
    if ch > 0.03 and rk > 0.03 and CO < 0.02:
        return 'PE'
    return 'weak'


def recover(cls, wn, A):
    """Stage 2 - folder-restricted relative rule. Only runs when Stage 1 returns
    'weak', only against the spectrum's OWN declared class, and only if the
    spectrum carries real signal (H > 0.03). Uses relative band depths so a
    faint-but-genuine spectrum is rescued without being allowed to pose as a
    different class."""
    H = A[(wn >= 600) & (wn <= 1800)].max()
    if H < 0.03:
        return False
    r = lambda v: v / H
    CO   = dpt(wn, A, 1715, 10); me  = dpt(wn, A, 1376); ph  = dpt(wn, A, 696)
    cCl  = dpt(wn, A, 615, 10);  ch  = dpt(wn, A, 2915, 10); rk = dpt(wn, A, 720, 8)
    co2  = dpt(wn, A, 1240, 8);  ring = dpt(wn, A, 1017)
    if cls == 'PP':  return me > 0.06 or r(me) > 0.30
    if cls == 'PS':  return ph > 0.03 and r(ph) > 0.15 and CO < 0.025
    if cls == 'PVC': return (cCl > 0.006 or r(cCl) > 0.05) and ch < 0.05 and r(cCl) > 0.03
    if cls == 'PET': return CO > 0.015 and co2 > 0.005 and r(ring) > 0.08
    if cls == 'PE':  return r(ch) > 0.25 and r(rk) > 0.10 and CO < 0.02
    return False


def classify(folder, wn, A):
    """Final label: strict verdict if it fired, else the declared class if the
    relative recovery accepts it, else 'weak' (unclassifiable / low signal)."""
    s = strict(wn, A)
    if s != 'weak':
        return s
    return F2C[folder] if recover(F2C[folder], wn, A) else 'weak'


# --------------------------------------------------------------------------- #
# Main audit                                                                  #
# --------------------------------------------------------------------------- #
def file_number(path):
    digits = ''.join(c for c in os.path.basename(path) if c.isdigit())
    return int(digits) if digits else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('base', nargs='?', default='plastics_raw',
                    help="folder holding the six class subfolders (default: plastics_raw)")
    ap.add_argument('--out', default='.', help="output directory (default: current)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    records = []          # one dict per spectrum
    hashes  = defaultdict(list)   # spectral hash -> [record index, ...]

    for folder in MATS:
        files = sorted(glob.glob(os.path.join(args.base, folder, '*.csv')),
                       key=file_number)
        for fp in files:
            wn, T, A = load(fp)
            if len(wn) < 500:          # not a real spectrum
                continue
            declared = F2C[folder]
            detected = classify(folder, wn, A)
            if detected == 'weak':
                status = 'unclassifiable'
            elif detected != declared:
                status = 'mislabelled'
            else:
                status = 'consistent'
            rec = dict(folder=folder, file=os.path.basename(fp),
                       number=file_number(fp), declared=declared,
                       detected=detected, status=status,
                       hash=spectral_hash(wn, T))
            hashes[rec['hash']].append(len(records))
            records.append(rec)

    n = len(records)

    # ---- duplicates: mark every member of a group of size > 1 --------------- #
    dup_groups = [idxs for idxs in hashes.values() if len(idxs) > 1]
    dup_member = set()
    for idxs in dup_groups:
        for j in idxs[1:]:            # keep idxs[0] as representative
            records[j]['is_duplicate_copy'] = True
            dup_member.add(j)
    for i, r in enumerate(records):
        r.setdefault('is_duplicate_copy', False)

    # ---- write per-spectrum table ------------------------------------------ #
    allp = os.path.join(args.out, 'audit_all_spectra.csv')
    with open(allp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['folder', 'file', 'number', 'declared_class',
                    'detected_class', 'status', 'is_duplicate_copy', 'spectral_md5'])
        for r in records:
            w.writerow([r['folder'], r['file'], r['number'], r['declared'],
                        r['detected'], r['status'], int(r['is_duplicate_copy']),
                        r['hash']])

    # ---- mislabelled -------------------------------------------------------- #
    misp = os.path.join(args.out, 'audit_mislabelled.csv')
    mis = [r for r in records if r['status'] == 'mislabelled']
    with open(misp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['folder', 'file', 'declared_class', 'detected_class'])
        for r in mis:
            w.writerow([r['folder'], r['file'], r['declared'], r['detected']])

    # ---- unclassifiable ----------------------------------------------------- #
    unp = os.path.join(args.out, 'audit_unclassifiable.csv')
    un = [r for r in records if r['status'] == 'unclassifiable']
    with open(unp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['folder', 'file', 'declared_class'])
        for r in un:
            w.writerow([r['folder'], r['file'], r['declared']])

    # ---- duplicates --------------------------------------------------------- #
    dupp = os.path.join(args.out, 'audit_duplicates.csv')
    with open(dupp, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['group', 'role', 'folder', 'file', 'spectral_md5'])
        for g, idxs in enumerate(sorted(dup_groups,
                                        key=lambda ix: -len(ix)), start=1):
            for k, j in enumerate(idxs):
                role = 'representative' if k == 0 else 'copy'
                r = records[j]
                w.writerow([g, role, r['folder'], r['file'], r['hash']])

    # ---- summary ------------------------------------------------------------ #
    by_status = Counter(r['status'] for r in records)
    mis_pairs = Counter((r['declared'], r['detected']) for r in mis)
    un_byfolder = Counter(r['folder'] for r in un)
    n_dup_copies = len(dup_member)
    n_unique = n - n_dup_copies

    lines = []
    lines.append("FTIR-Plastics audit summary")
    lines.append("=" * 40)
    lines.append("Total spectra analysed : %d" % n)
    lines.append("")
    lines.append("Exact duplicates")
    lines.append("  duplicate groups      : %d" % len(dup_groups))
    lines.append("  duplicate copies      : %d" % n_dup_copies)
    lines.append("  unique spectra        : %d" % n_unique)
    lines.append("")
    lines.append("Classification status")
    lines.append("  consistent            : %d" % by_status['consistent'])
    lines.append("  mislabelled           : %d" % by_status['mislabelled'])
    lines.append("  unclassifiable (weak) : %d" % by_status['unclassifiable'])
    lines.append("")
    lines.append("Mislabelled breakdown (declared -> detected)")
    for (a, b), c in sorted(mis_pairs.items(), key=lambda kv: -kv[1]):
        lines.append("  %-4s -> %-4s : %d" % (a, b, c))
    lines.append("")
    lines.append("Unclassifiable by folder")
    for folder in MATS:
        lines.append("  %-4s : %d" % (folder, un_byfolder.get(folder, 0)))
    summary = "\n".join(lines)

    with open(os.path.join(args.out, 'audit_summary.txt'), 'w') as f:
        f.write(summary + "\n")
    print(summary)
    print("\nWritten to %s:" % os.path.abspath(args.out))
    for p in (allp, misp, unp, dupp, 'audit_summary.txt'):
        print("  " + os.path.basename(p))


if __name__ == '__main__':
    main()
