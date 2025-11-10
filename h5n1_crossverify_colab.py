#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
H5N1 Host Species Cross‑Verification (Google Colab ready)
--------------------------------------------------------
Scans a nested folder tree under /content/drive/MyDrive/H5N1,
extracts host species from metadata files (CSV/TSV/XLSX/XLS/JSON),
and compares with a baseline species list (CSV) to find new species.

Outputs (written into the H5N1 folder):
  - species_master.csv      : all unique species found in metadata
  - new_species.csv         : present in metadata but NOT in baseline
  - missing_species.csv     : present in baseline but NOT found in metadata
  - extraction_log.csv      : per-file summary (sheets read, counts, notes)

USAGE in Colab:
---------------
from google.colab import drive
drive.mount('/content/drive')

# Option 1: Just run with defaults (ROOT_DIR = /content/drive/MyDrive/H5N1)
!python h5n1_crossverify_colab.py

# Option 2: Provide a specific baseline path (CSV with a 'Species' column)
!python h5n1_crossverify_colab.py --baseline "/content/drive/MyDrive/H5N1/H5N1_Figure1A_all_tips_grouped.csv"

# Option 3: Paste a baseline species list (Genus species per line) into a text file and use --pasted
!python h5n1_crossverify_colab.py --pasted "/content/drive/MyDrive/H5N1/baseline_pasted.txt"
"""
import argparse
from pathlib import Path
import pandas as pd
import json
import re
import os
import sys

# ---------- Configuration (defaults for Colab) ----------
DEFAULT_ROOT = Path("/content/drive/MyDrive/H5N1").resolve()

# Candidate baseline names to auto-detect if --baseline / --pasted not given
BASELINE_CANDIDATES = [
    "H5N1_Figure1A_all_tips_grouped.csv",
    "H5N1_Figure1A_all_tips.csv",
    "Figure1A_tips.csv",
    "baseline_species.csv",
]

# -------- Species Parsing Helpers --------
SPECIES_COL_CANDIDATES = [
    # Common metadata column names that might contain scientific names
    "species", "host_species", "host species", "scientific_name", "scientific name",
    "host_scientific_name", "host scientific name", "species_name", "species name",
    "host", "host_name", "host name",
    # Exact‑cased variants we often see
    "Host", "Species", "Scientific Name", "Host Species", "Host_Species", "Host.Name",
]

BINOMIAL_RX = re.compile(r"\b([A-Z][a-z]+) ([a-z]+(?: [a-z]+)?)\b")

def normalize_species_name(s: str) -> str:
    """Normalize free‑text to 'Genus species [subspecies]'."""
    if not isinstance(s, str):
        return ""
    s = s.strip()
    if not s:
        return ""

    # Clean typical glitches
    s = s.replace("\u00ad", "")                 # soft hyphen
    s = re.sub(r"[|_]", " ", s)                # underscores/pipes to spaces
    s = re.sub(r"\s{2,}", " ", s)              # collapse spaces
    s = re.sub(r"^[^A-Za-z]+|[^A-Za-z]+$", "", s)  # strip non‑letters at ends

    # If "Genus species, common name", keep the binomial part
    if "," in s and " " in s.split(",")[0]:
        s = s.split(",")[0].strip()

    m = BINOMIAL_RX.search(s)
    if m:
        genus = m.group(1).capitalize()
        rest = m.group(2).lower().strip()
        return f"{genus} {rest}"
    return ""

def extract_species_from_df(df: pd.DataFrame) -> list:
    """Extract plausible scientific names from a DataFrame."""
    hits = []

    # 1) Column‑driven
    for col in df.columns:
        col_clean = str(col).strip()
        if col_clean.lower() in SPECIES_COL_CANDIDATES:
            for val in df[col].dropna().astype(str):
                ns = normalize_species_name(val)
                if ns:
                    hits.append(ns)

    # 2) Regex sweep if not enough found
    if not hits or len(set(hits)) < 5:
        for col in df.columns:
            for val in df[col].dropna().astype(str):
                for m in BINOMIAL_RX.findall(val):
                    ns = normalize_species_name(" ".join(m))
                    if ns:
                        hits.append(ns)

    return sorted(set(hits))

def read_any_table(path: Path):
    """Read CSV/TSV/TXT/XLSX/XLS/JSON into list of DataFrames (multi‑sheet safe)."""
    dfs = []
    try:
        suf = path.suffix.lower()
        if suf in {".csv", ".tsv", ".txt"}:
            sep = "," if suf == ".csv" else "\t"
            dfs.append(pd.read_csv(path, sep=sep, dtype=str, engine="python", on_bad_lines="skip"))
        elif suf in {".xlsx", ".xls"}:
            xls = pd.ExcelFile(path)
            for sheet in xls.sheet_names:
                try:
                    dfs.append(pd.read_excel(xls, sheet_name=sheet, dtype=str))
                except Exception as e:
                    print(f"[!] Failed reading sheet {sheet} in {path.name}: {e}", file=sys.stderr)
        elif suf == ".json":
            with open(path, "r", encoding="utf-8") as f:
                data = json.load(f)
            df = pd.json_normalize(data)
            dfs.append(df.astype(str))
    except Exception as e:
        print(f"[!] Failed to read {path}: {e}", file=sys.stderr)
    return dfs

def crawl_and_extract(root: Path):
    """Walk ROOT and aggregate species from all metadata files."""
    exts = {".csv", ".tsv", ".txt", ".xlsx", ".xls", ".json"}
    all_species = set()
    log_rows = []

    for dirpath, _, filenames in os.walk(root):
        for fn in filenames:
            p = Path(dirpath) / fn
            if p.suffix.lower() not in exts:
                continue

            dfs = read_any_table(p)
            if not dfs:
                log_rows.append({"file": str(p), "n_sheets": 0, "n_species": 0, "note": "read_failed"})
                continue

            total_found = 0
            for i, df in enumerate(dfs):
                try:
                    found = extract_species_from_df(df)
                    total_found += len(found)
                    all_species.update(found)
                except Exception as e:
                    log_rows.append({"file": str(p), "sheet": i, "n_species": 0, "note": f"extract_failed: {e}"})
            log_rows.append({"file": str(p), "n_sheets": len(dfs), "n_species": total_found, "note": ""})

    master_df = pd.DataFrame(sorted(all_species), columns=["Species"])
    log_df = pd.DataFrame(log_rows)
    return master_df, log_df

def auto_find_baseline(root: Path) -> Path | None:
    for name in BASELINE_CANDIDATES:
        p = (root / name).resolve()
        if p.exists():
            return p
    return None

def load_baseline(path: Path) -> pd.DataFrame:
    base = pd.read_csv(path)
    # normalize column name to "Species"
    if "Species" not in base.columns:
        base.columns = [str(c).strip() for c in base.columns]
        base = base.rename(columns={base.columns[0]: "Species"})
    base["Species"] = base["Species"].astype(str).apply(normalize_species_name)
    base = base[base["Species"] != ""].drop_duplicates().sort_values("Species").reset_index(drop=True)
    return base

def load_pasted_baseline(path: Path) -> pd.DataFrame:
    txt = Path(path).read_text(encoding="utf-8")
    items = [normalize_species_name(x) for x in txt.strip().splitlines()]
    items = [x for x in items if x]
    return pd.DataFrame(sorted(set(items)), columns=["Species"])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(DEFAULT_ROOT), help="Root folder to scan (default: /content/drive/MyDrive/H5N1)")
    ap.add_argument("--baseline", help="Path to baseline CSV with a 'Species' column")
    ap.add_argument("--pasted", help="Path to a text file with one 'Genus species' per line (used if --baseline is not given)")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    if not root.exists():
        print(f"[ERROR] Root path not found: {root}", file=sys.stderr)
        sys.exit(2)

    # 1) Crawl & extract
    master_df, log_df = crawl_and_extract(root)
    out_master = root / "species_master.csv"
    out_log    = root / "extraction_log.csv"
    master_df.to_csv(out_master, index=False)
    log_df.to_csv(out_log, index=False)
    print(f"✅ Extracted {len(master_df)} unique species from metadata → {out_master}")
    print(f"📝 Extraction log → {out_log}")

    # 2) Load baseline
    baseline_df = None
    if args.baseline:
        bp = Path(args.baseline).resolve()
        if not bp.exists():
            print(f"[ERROR] Baseline CSV not found: {bp}", file=sys.stderr)
            sys.exit(3)
        baseline_df = load_baseline(bp)
        print(f"📚 Baseline loaded from --baseline: {bp}  (n={len(baseline_df)})")
    elif args.pasted:
        pp = Path(args.pasted).resolve()
        if not pp.exists():
            print(f"[ERROR] Pasted baseline file not found: {pp}", file=sys.stderr)
            sys.exit(3)
        baseline_df = load_pasted_baseline(pp)
        print(f"📚 Baseline loaded from --pasted: {pp}  (n={len(baseline_df)})")
    else:
        auto = auto_find_baseline(root)
        if auto is None:
            print("[WARN] No baseline provided and none auto‑detected in H5N1 folder.", file=sys.stderr)
            print("       Provide one via --baseline or --pasted to compute NEW/MISSING sets.", file=sys.stderr)
            sys.exit(0)
        baseline_df = load_baseline(auto)
        print(f"📚 Baseline auto‑detected: {auto}  (n={len(baseline_df)})")

    # 3) Compare
    meta_set = set(master_df["Species"])
    base_set = set(baseline_df["Species"])

    new_species = sorted(meta_set - base_set)
    missing_species = sorted(base_set - meta_set)

    out_new = root / "new_species.csv"
    out_miss = root / "missing_species.csv"
    pd.DataFrame({"Species": new_species}).to_csv(out_new, index=False)
    pd.DataFrame({"Species": missing_species}).to_csv(out_miss, index=False)

    print(f"➕ New species (metadata NOT in baseline): {len(new_species)} → {out_new}")
    print(f"➖ Missing species (baseline NOT in metadata): {len(missing_species)} → {out_miss}")
    if new_species[:10]:
        print("   sample new:", ", ".join(new_species[:10]))
    if missing_species[:10]:
        print("   sample missing:", ", ".join(missing_species[:10]))

if __name__ == "__main__":
    main()
