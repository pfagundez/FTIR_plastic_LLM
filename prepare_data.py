#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prepare_data.py
===============
Unpack the FTIR-Plastics zip archives into the folder layout expected by
audit_ftir_plastics.py and sensitivity_analysis.py:

    plastics_raw/
    |-- FTIR-PLASTIC.zip   (the Zenodo download, as is)
    |     or the six per-class archives HDPE_c4.zip ... PVC_c4.zip
    |
    |-- HDPE/HDPE1.csv ... HDPE500.csv
    |-- LDPE/...
    |-- PET/...
    |-- PP/...
    |-- PS/...
    `-- PVC/...

Two kinds of archive in ZIPDIR are understood:
  * per-class archives, e.g. "PP_c4.zip": the class (HDPE, LDPE, PET, PP, PS
    or PVC) is read from the file name;
  * the full dataset archive "FTIR-PLASTIC.zip" downloaded from Zenodo, which
    contains the per-class archives of both resolutions (c4 and c8). They are
    read directly from inside it; there is no need to unzip it first.

Only archives whose name contains the --config tag are used (default c4, the
resolution the audit uses). Only .csv entries are extracted; any internal
folder structure is flattened. Existing CSV files are left untouched unless
--force is given.

Usage:  python -I prepare_data.py [ZIPDIR] [--dest DEST] [--config c4] [--force]

  ZIPDIR    folder holding the .zip archive(s) (default: plastics_raw)
  --dest    where to create the class subfolders (default: same as ZIPDIR)
  --config  resolution tag the archive names must contain (default: c4;
            use c8 for the 8 cm-1 data)
  --force   overwrite CSV files that already exist

Deps:   standard library only.
"""
import io, os, re, sys, glob, zipfile, argparse
from collections import defaultdict

MATS = ['HDPE', 'LDPE', 'PET', 'PP', 'PS', 'PVC']
EXPECTED_PER_CLASS = 500


def class_of(zip_name):
    """Return the polymer class named in the archive file name, or None."""
    stem = os.path.splitext(os.path.basename(zip_name.replace('\\', '/')))[0].upper()
    tokens = [t for t in re.split(r'[^A-Z0-9]+', stem) if t]
    # also split letter/digit boundaries, so "PP4" or "PVCc4" still match
    tokens += [t for tok in tokens for t in re.findall(r'[A-Z]+', tok)]
    found = [m for m in MATS if m in tokens]
    return found[0] if len(found) == 1 else None


def matches_config(name, tag):
    return tag is None or tag in os.path.basename(name.replace('\\', '/')).lower()


def find_sources(zipdir, tag):
    """Collect per-class archives, both loose in zipdir and nested inside a
    dataset archive. Returns {class: [(label, opener), ...]}, where opener()
    gives an open zipfile.ZipFile for that class."""
    by_class = defaultdict(list)
    for z in sorted(glob.glob(os.path.join(zipdir, '*.zip'))):
        base = os.path.basename(z)
        c = class_of(base)
        if c is not None:                                  # per-class archive
            if matches_config(base, tag):
                by_class[c].append((base, lambda z=z: zipfile.ZipFile(z)))
            continue
        try:                                               # dataset archive?
            with zipfile.ZipFile(z) as outer:
                inner = [i.filename for i in outer.infolist()
                         if i.filename.lower().endswith('.zip')
                         and not os.path.basename(i.filename).startswith('._')]
        except zipfile.BadZipFile:
            print("  skipped (not a valid zip): %s" % base)
            continue
        used = 0
        for name in inner:
            c = class_of(name)
            if c is None or not matches_config(name, tag):
                continue
            def opener(z=z, name=name):
                with zipfile.ZipFile(z) as outer:
                    return zipfile.ZipFile(io.BytesIO(outer.read(name)))
            by_class[c].append(('%s > %s' % (base, os.path.basename(name)), opener))
            used += 1
        if not used:
            print("  skipped (class not recognised in name): %s" % base)
    return by_class


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('zipdir', nargs='?', default='plastics_raw',
                    help="folder holding the .zip archive(s) (default: plastics_raw)")
    ap.add_argument('--dest', default=None,
                    help="output base folder (default: same as ZIPDIR)")
    ap.add_argument('--config', default='c4',
                    help="resolution tag archive names must contain (default: c4)")
    ap.add_argument('--force', action='store_true',
                    help="overwrite CSV files that already exist")
    args = ap.parse_args()
    dest = args.dest or args.zipdir
    tag = args.config.lower() if args.config else None

    if not glob.glob(os.path.join(args.zipdir, '*.zip')):
        sys.exit("No .zip archives found in '%s'." % os.path.abspath(args.zipdir))

    by_class = find_sources(args.zipdir, tag)
    if not by_class:
        sys.exit("No per-class archives matching '%s' found in '%s'."
                 % (args.config, os.path.abspath(args.zipdir)))

    clashes = {c: s for c, s in by_class.items() if len(s) > 1}
    if clashes:
        for c, s in clashes.items():
            print("  %s has several archives: %s" % (c, ', '.join(lab for lab, _ in s)))
        sys.exit("Keep only one archive per class in '%s' (e.g. remove either "
                 "FTIR-PLASTIC.zip or the loose per-class archives)." % args.zipdir)

    total = 0
    for c in MATS:
        if c not in by_class:
            print("  %-5s  MISSING (no archive found)" % c)
            continue
        label, opener = by_class[c][0]
        outdir = os.path.join(dest, c)
        os.makedirs(outdir, exist_ok=True)
        written = kept = 0
        with opener() as zf:
            for info in zf.infolist():
                if info.is_dir():
                    continue
                name = os.path.basename(info.filename.replace('\\', '/'))
                if not name.lower().endswith('.csv') or name.startswith('._'):
                    continue  # also skips macOS resource-fork files
                target = os.path.join(outdir, name)
                if os.path.exists(target) and not args.force:
                    kept += 1
                    continue
                with zf.open(info) as src, open(target, 'wb') as dst:
                    dst.write(src.read())
                written += 1
        n = len(glob.glob(os.path.join(outdir, '*.csv')))
        total += n
        flag = '' if n == EXPECTED_PER_CLASS else '   <-- expected %d' % EXPECTED_PER_CLASS
        print("  %-5s  %-30s -> %s  (%d extracted, %d already present, %d csv)%s"
              % (c, label, outdir, written, kept, n, flag))

    print("\nTotal CSV files ready: %d" % total)
    print("Run the audit with:\n  python -I audit_ftir_plastics.py \"%s\" --out audit_out" % dest)


if __name__ == '__main__':
    main()
