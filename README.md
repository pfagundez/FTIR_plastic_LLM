# FTIR-Plastics audit — executable scripts

Audit of the public **FTIR-Plastics** dataset (Villegas-Camacho *et al.*, *Data in
Brief* 55 (2024) 110612; configuration **FTIR-Plastics-C4**, 3000 spectra at
4 cm⁻¹) for **duplicate**, **mislabelled** and **unclassifiable** spectra.

The dataset labels were assigned by Society of the Plastics Industry (SPI)
recycling code, not by spectroscopic verification, and the 500 spectra per class
come from five sections of a small number of physical pieces plus data
augmentation. These scripts re-examine every spectrum against its own diagnostic
infrared bands.

---

## Contents

| File | Purpose |
|---|---|
| `audit_ftir_plastics.py` | Main audit: finds duplicates, mislabelled and unclassifiable spectra in one pass. |
| `sensitivity_analysis.py` | Sensitivity of the findings to the thresholds and classification criteria. |
| `prepare_data.py` | Unpacks the downloaded `FTIR-PLASTIC.zip` (or its per-class `.zip` archives) into the folder layout the scripts expect. |
| `requirements.txt` | Python dependencies (pip), minimum versions. |
| `requirements-lock.txt` | Exact versions used to obtain the published results. |
| `environment.yml` | Same dependencies, for conda. |
| `setup_env.bat` / `setup_env.sh` | One-step creation of a local virtual environment (Windows / Linux–macOS). |

Both scripts are self-contained command-line programs.

---

## Requirements

- Python ≥ 3.8 (<https://www.python.org/downloads/>; on Windows tick
  *"Add python.exe to PATH"* during installation)
- **NumPy** — required by both scripts
- **matplotlib** — optional, only for the figure of `sensitivity_analysis.py`
  (the script skips the figure if matplotlib is missing)

`json`, `csv`, `hashlib`, `glob` and `argparse` are part of the standard library.

### Tested versions

The results in this README were obtained with **Python 3.13.17**,
**NumPy 2.5.5** and **matplotlib 3.11.2** on Windows 11. The complete list of
exact package versions is in `requirements-lock.txt`.

---

## Installation

All commands are run from the folder that contains the scripts.

### Option A — automatic (recommended)

Windows (Command Prompt or PowerShell):

```bat
setup_env.bat
.venv\Scripts\activate
```

Linux / macOS:

```bash
sh setup_env.sh
source .venv/bin/activate
```

This creates a private virtual environment in `.venv/` and installs the
dependencies from `requirements.txt`; nothing is installed system-wide.

### Option B — manual (venv + pip)

```bash
python -m venv .venv
# Windows:      .venv\Scripts\activate
# Linux/macOS:  source .venv/bin/activate
python -m pip install -r requirements.txt
```

To reproduce the exact environment of the published results instead, install
the pinned versions (requires Python 3.13):

```bash
python -m pip install -r requirements-lock.txt
```

### Option C — conda

```bash
conda env create -f environment.yml
conda activate ftir-audit
```

Check the installation with:

```bash
python -I audit_ftir_plastics.py --help
```

> Activate the environment (`.venv\Scripts\activate` or
> `source .venv/bin/activate`) in every new terminal before running the scripts.
> On Windows PowerShell, if activation is blocked, run once
> `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, or call the interpreter
> directly: `.venv\Scripts\python.exe -I audit_ftir_plastics.py ...`.

---

## Input data layout

The scripts read one subfolder per declared class, each holding the original
JASCO `%T` CSV files. Getting the data takes three steps.

### 1. Download the dataset

The spectra are in **version v1** of the Zenodo record (DOI
10.5281/zenodo.10736650, licence CC BY 4.0):
<https://zenodo.org/records/10736650>

> The latest version of the record (v2, <https://zenodo.org/records/11176740>)
> only holds the calibration certificate and a description file — **not** the
> spectra. Use v1.

The record holds a single archive, `FTIR-PLASTIC.zip` (≈ 265 MB, md5
`0dfb93a43e9858aba927cb90e1b6abe2`), which contains one zip per polymer and
resolution:

```
FTIR-PLASTIC/
├── FTIR-PLASTIC-c4/          <- 4 cm⁻¹ resolution (used by these scripts)
│   ├── FTIR_PLASTIC_c4.csv   (all spectra in one table — not needed)
│   ├── HDPE_c4.zip
│   ├── LDPE_c4.zip
│   ├── PET_c4.zip
│   ├── PP_c4.zip
│   ├── PS_c4.zip
│   └── PVC_c4.zip
└── FTIR-PLASTIC-c8/          <- 8 cm⁻¹ resolution (not used)
```

Download **either** of these:

- **A — the six per-polymer zips** (`HDPE_c4.zip` … `PVC_c4.zip`). Use the
  *Download* button next to `FTIR-PLASTIC.zip` on the record page and download
  them from the `FTIR-PLASTIC-c4/` folder.
- **B — the whole archive**, `FTIR-PLASTIC.zip`
  (direct link: <https://zenodo.org/api/records/10736650/files/FTIR-PLASTIC.zip/content>).

### 2. Put the zips in `plastics_raw/`

Create a folder named `plastics_raw` **next to the scripts** and put the
downloaded file(s) in it, **without unzipping them**:

```
FTIR_LLM_audit_scripts/                FTIR_LLM_audit_scripts/
├── audit_ftir_plastics.py             ├── audit_ftir_plastics.py
├── prepare_data.py                    ├── prepare_data.py
├── ...                                ├── ...
└── plastics_raw/        (option A)    └── plastics_raw/        (option B)
    ├── HDPE_c4.zip                        └── FTIR-PLASTIC.zip
    ├── LDPE_c4.zip
    ├── PET_c4.zip
    ├── PP_c4.zip
    ├── PS_c4.zip
    └── PVC_c4.zip
```

Use one option or the other, not both in the same folder.
(`plastics_raw` can live elsewhere; then pass its path to every script.)

### 3. Unpack them with `prepare_data.py`

From the scripts folder, with the environment activated:

```bash
python -I prepare_data.py plastics_raw
```

The script extracts the CSV files of each polymer into its own subfolder.
With option B it reads the six `c4` zips straight from inside
`FTIR-PLASTIC.zip`, so nothing needs to be unzipped by hand.

- `zipdir` (positional) — folder holding the `.zip` archive(s). Default: `plastics_raw`.
- `--dest` — where to create the class subfolders. Default: same as `zipdir`.
- `--config` — resolution tag the archive names must contain. Default: `c4`
  (the resolution the audit uses); `c8` selects the 8 cm⁻¹ data.
- `--force` — overwrite CSV files that already exist (by default they are kept,
  so re-running is safe).

The class is taken from the archive name (`HDPE`, `LDPE`, `PET`, `PP`, `PS`,
`PVC`), and the script reports how many CSV files each class ends up with
(500 expected). The result is:

```
plastics_raw/
├── HDPE/   (500 .csv)
├── LDPE/   (500 .csv)
├── PET/    (500 .csv)
├── PP/     (500 .csv)
├── PS/     (500 .csv)
└── PVC/    (500 .csv)
```

Each CSV holds `wavenumber, transmittance(%)` value pairs (plus a header and
footer, which the loader ignores automatically). HDPE and LDPE are both treated
as polyethylene (**PE**): they are indistinguishable by mid-IR diagnostic bands.

---

## Running the audit

With the environment activated:

```bash
python -I audit_ftir_plastics.py /path/to/plastics_raw --out audit_out
```

(On Windows use a Windows path, e.g. `C:\data\plastics_raw`; quote it if it
contains spaces.)

- `base` (positional) — the folder holding the six class subfolders. Default: `plastics_raw`.
- `--out` — output directory. Default: current directory.

The `-I` flag runs Python in isolated mode (recommended when a folder of data
files sits next to the script).

### Output files

| File | One row per | Columns |
|---|---|---|
| `audit_all_spectra.csv` | every spectrum | folder, file, number, declared_class, detected_class, status, is_duplicate_copy, spectral_md5 |
| `audit_mislabelled.csv` | mislabelled spectrum | folder, file, declared_class, detected_class |
| `audit_unclassifiable.csv` | weak / low-signal spectrum | folder, file, declared_class |
| `audit_duplicates.csv` | member of a duplicate group | group, role (representative/copy), folder, file, spectral_md5 |
| `audit_summary.txt` | — | human-readable counts |

`status` is one of `consistent`, `mislabelled` or `unclassifiable`.

---

## Expected results (FTIR-Plastics-C4)

Running on the full dataset reproduces:

```
Total spectra analysed : 3000

Exact duplicates
  duplicate groups      : 266
  duplicate copies      : 348
  unique spectra        : 2652

Classification status
  consistent            : 2549
  mislabelled           : 221
  unclassifiable (weak) : 230

Mislabelled breakdown (declared -> detected)
  PS   -> PP   : 145
  PVC  -> PS   : 76
```

---

## Method in brief

Every decision rests on one interpretable quantity, the **local band depth**

```
D(c) = max A[c ± w] − median A[c ± W]          (w = 6–10, W = 28 cm⁻¹)
```

computed on the unique diagnostic bands of each polymer, where absorbance is
`A = 2 − log₁₀(T)` for `T` in percent.

- **Duplicate detection** — MD5 over the rounded `(wavenumber, %T)` pairs. Two
  files are exact duplicates when their spectral content is identical, regardless
  of differing header metadata. This gives the same 348 copies as a raw byte-level
  comparison.
- **Classification** — a two-stage, transparent presence/absence rule:
  1. *Strict* (absolute, folder-blind): assign a polymer only on its **full**
     diagnostic fingerprint
     (PET 1715 + 1240 + 1017 + 720; PP 1376 + 997; PS phenyl 696 + companions
     756/1492 with a carbonyl guard C=O < 0.025; PVC ν(C–Cl) 615; PE 2915 + 720),
     else `weak`.
  2. *Recovery* (relative, folder-restricted): a `weak` spectrum is rescued only
     against its own declared class and only if it carries real signal
     (H > 0.03), using relative band depths.
- **Mislabelled** = detected class ≠ declared folder.
  **Unclassifiable** = `weak` after both stages.

There is no trained model and nothing to overfit: the thresholds are fixed,
physical band-intensity cutoffs. The band assignments are standard mid-IR
group frequencies (e.g. Socrates, *Infrared and Raman Characteristic Group
Frequencies*, 3rd ed., Wiley, 2001; Primpke *et al.*, *Anal. Bioanal. Chem.* 410
(2018) 5131–5141, DOI 10.1007/s00216-018-1156-x).

---

## Threshold sensitivity

```bash
python -I sensitivity_analysis.py /path/to/plastics_raw --out sens_out
```

Same arguments as the main audit (`base` positional, `--out` output directory).
Re-runs the audited classifier and reports the headline counts
(PS→PP, PVC→PS, total mislabelled, unclassifiable) under these perturbations,
one factor at a time:

- **A** — global scaling of all absolute thresholds, k = 0.5 … 1.5
- **B** — one threshold at a time, ±50 %
- **C** — narrower/wider band windows (w, W)
- **D** — signal gate H = 0.01 … 0.08
- **E** — PS carbonyl guard, C=O < 0.015 … 0.040
- **F** — rounding precision of the duplicate hash (3, 4, 5 decimals)

It first prints the baseline, which must match the audit
(145 / 76 / 221 / 230).

| Output file | Content |
|---|---|
| `sensitivity_thresholds.csv` | analysis, setting, PS->PP, PVC->PS, total_mislabelled, unclassifiable (A–E) |
| `sensitivity_duplicates.csv` | analysis, setting, duplicate_groups, duplicate_copies, unique (F) |
| `sensitivity_summary.csv` | min–max of each count over the global scale k = 0.8–1.2 (±20 %) and k = 0.5–1.5 (full sweep) |
| `sensitivity_global_scale.png` | mislabel counts vs global scale k (only if matplotlib is installed) |

---

## Troubleshooting

- **`python` not found / opens the Microsoft Store (Windows)** — Python is not
  installed or not on PATH. Install it from python.org with *"Add to PATH"*
  ticked, or use the launcher `py -3` instead of `python`.
- **`ModuleNotFoundError: No module named 'numpy'`** — the virtual environment
  is not active; activate it (see *Installation*).
- **Counts are zero or much lower than expected** — check that `base` points to
  the folder that *contains* `HDPE/`, `LDPE/`, … and not to one of them.
  Files with fewer than 500 data points are skipped.

---

## Dataset citation

O. Villegas-Camacho, R. Alejo-Eleuterio, I. Francisco-Valencia, E.
Granda-Gutiérrez, S. Martínez-Gallegos, J. Illescas, *FTIR-Plastics: A Fourier
Transform Infrared Spectroscopy dataset for the six most prevalent industrial
plastic polymers*, Data in Brief 55 (2024) 110612.
DOI: 10.1016/j.dib.2024.110612. Data: DOI 10.5281/zenodo.10736649.
