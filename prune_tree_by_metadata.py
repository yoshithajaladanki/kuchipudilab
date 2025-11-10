
#!/usr/bin/env python3
"""
Prune a phylogenetic tree using a metadata file.

Features
--------
- Works with Newick (.nwk/.newick/.tree) trees via Biopython.
- Flexible metadata: CSV/TSV/whitespace-delimited auto-detected.
- You choose the metadata column and either:
    * values to keep / drop (comma-separated), or
    * an arbitrary pandas query string (e.g., "host == 'Deer' and coverage >= 70").
- You choose the ID column that maps metadata rows to tip names.
- Optional normalization of tip names (regex replace) to match metadata IDs.
- Writes the pruned tree, a kept-tip list, and a dropped-tip list.

Examples
--------
1) Keep only deer samples:
    python prune_tree_by_metadata.py         --tree input.nwk         --meta metadata.tsv         --id-col Sequence_Id         --keep-col host --keep-values Deer         --out-tree pruned_deer.nwk

2) Drop low coverage samples (coverage < 70):
    python prune_tree_by_metadata.py         --tree input.nwk         --meta metadata.tsv         --id-col Sequence_Id         --query "coverage < 70"         --mode exclude         --out-tree pruned_cov70.nwk

3) If your tree tips look like "hCoV-19|106733938|2021-11-06", normalize to keep the middle token:
    python prune_tree_by_metadata.py         --tree input.nwk         --meta metadata.tsv         --id-col Sequence_Id         --tip-normalize-regex "^(?:[^|]*\|)?([^|]+).*" --tip-normalize-group 1         --keep-col host --keep-values Deer         --out-tree pruned_deer.nwk

Notes
-----
- Requires: pandas, biopython (Bio.Phylo). Install via pip if needed:
    pip install pandas biopython
- Only Newick is supported here. For UShER MAT (*.pb), use 'matUtils extract --samples ...' first.
"""

import argparse
import csv
import os
import re
import sys
from typing import Set, Tuple, List

import pandas as pd

try:
    from Bio import Phylo
except ImportError as e:
    sys.stderr.write("[error] Biopython is required (pip install biopython).\n")
    raise


def detect_delimiter(path: str) -> str:
    """Heuristically detect delimiter (tab, comma, or whitespace)."""
    with open(path, 'r', encoding='utf-8', errors='ignore') as fh:
        sample = ''.join([next(fh) for _ in range(20)])
    sniffer = csv.Sniffer()
    try:
        dialect = sniffer.sniff(sample, delimiters="\t,;")
        return dialect.delimiter
    except Exception:
        # fallback: whitespace
        return None  # None lets pandas try delim inference incl. whitespace


def load_metadata(path: str, delimiter: str | None) -> pd.DataFrame:
    if delimiter is None:
        try:
            df = pd.read_csv(path, sep=None, engine='python')
        except Exception:
            # last resort: treat any whitespace as delim
            df = pd.read_csv(path, delim_whitespace=True)
    else:
        df = pd.read_csv(path, sep=delimiter)
    # normalize columns: strip spaces, unify common problematic chars
    df.columns = [str(c).strip().replace(" ", "_") for c in df.columns]
    return df


def collect_tip_names(tree) -> List[str]:
    return [term.name for term in tree.get_terminals() if term.name]


def normalize_tip(name: str, pattern: str | None, group: int) -> str:
    if not pattern:
        return name
    m = re.match(pattern, name)
    return m.group(group) if m else name


def resolve_keep_set(
    df: pd.DataFrame,
    id_col: str,
    keep_col: str | None,
    keep_values: List[str] | None,
    query: str | None,
    mode: str,
) -> Set[str]:
    if id_col not in df.columns:
        raise SystemExit(f"[error] ID column '{id_col}' not found in metadata. Available: {list(df.columns)}")

    df_local = df.copy()

    if query:
        try:
            sel = df_local.query(query, engine='python')
        except Exception as e:
            raise SystemExit(f"[error] Failed to evaluate --query: {e}")
    else:
        if keep_col is None or keep_values is None:
            raise SystemExit("[error] Provide either --query OR both --keep-col and --keep-values.")
        if keep_col not in df_local.columns:
            raise SystemExit(f"[error] keep column '{keep_col}' not found. Available: {list(df_local.columns)}")
        sel = df_local[df_local[keep_col].astype(str).isin([str(v) for v in keep_values])]

    ids = set(sel[id_col].astype(str))

    # If mode is 'include', ids are the kept set. If 'exclude', kept = all_ids - ids
    if mode == 'include':
        keep_ids = ids
    elif mode == 'exclude':
        all_ids = set(df_local[id_col].astype(str))
        keep_ids = all_ids - ids
    else:
        raise SystemExit("[error] --mode must be 'include' or 'exclude'.")

    return keep_ids


def prune_tree(
    tree_path: str,
    metadata_path: str,
    out_tree_path: str,
    id_col: str,
    keep_col: str | None,
    keep_values: List[str] | None,
    query: str | None,
    mode: str,
    tip_normalize_regex: str | None,
    tip_normalize_group: int,
    out_kept: str | None,
    out_dropped: str | None,
) -> Tuple[int, int]:
    # Load metadata
    delim = detect_delimiter(metadata_path)
    df = load_metadata(metadata_path, delim)

    # Determine which IDs to keep
    keep_ids = resolve_keep_set(df, id_col, keep_col, keep_values, query, mode)

    # Load tree
    tree = Phylo.read(tree_path, 'newick')

    # Map tip names to normalized IDs
    tip_names = collect_tip_names(tree)
    name_to_norm = {name: normalize_tip(name, tip_normalize_regex, tip_normalize_group) for name in tip_names}

    # Build sets
    tips_to_keep = {name for name, norm in name_to_norm.items() if norm in keep_ids}
    tips_to_drop = set(tip_names) - tips_to_keep

    # Write kept/dropped lists if requested
    if out_kept:
        with open(out_kept, 'w', encoding='utf-8') as fh:
            for t in sorted(tips_to_keep):
                fh.write(f"{t}\n")
    if out_dropped:
        with open(out_dropped, 'w', encoding='utf-8') as fh:
            for t in sorted(tips_to_drop):
                fh.write(f"{t}\n")

    # Prune
    # Biopython doesn't have a bulk prune, so remove tips one by one.
    for tip in list(tips_to_drop):
        try:
            tree.prune(target=tip)
        except Exception:
            # Some tips might already be gone due to internal consolidations; skip
            pass

    # Write pruned tree
    Phylo.write(tree, out_tree_path, 'newick')

    return len(tips_to_keep), len(tips_to_drop)


def main():
    ap = argparse.ArgumentParser(description="Prune a Newick tree using metadata filters.")
    ap.add_argument('--tree', required=True, help='Input tree in Newick format')
    ap.add_argument('--meta', required=True, help='Metadata file (CSV/TSV/whitespace-delimited)')
    ap.add_argument('--id-col', required=True, help='Column in metadata that matches tip IDs')

    # Either query OR (keep-col + keep-values)
    ap.add_argument('--query', default=None, help='Pandas query string, e.g., "host == \'Deer\' and coverage >= 70"')
    ap.add_argument('--keep-col', default=None, help='Metadata column to match values from')
    ap.add_argument('--keep-values', default=None, help='Comma-separated values to include (or exclude if --mode exclude)')

    ap.add_argument('--mode', choices=['include', 'exclude'], default='include',
                    help="'include' keeps matching rows; 'exclude' drops matching rows (default: include)")

    # Tip-name normalization to align with metadata IDs
    ap.add_argument('--tip-normalize-regex', default=None,
                    help='Regex applied to each tip name. Use groups to extract the ID.')
    ap.add_argument('--tip-normalize-group', type=int, default=0,
                    help='Which regex group to return as normalized ID (default: 0 for entire match)')

    ap.add_argument('--out-tree', required=True, help='Path to write pruned Newick tree')
    ap.add_argument('--out-kept', default=None, help='Optional path to write kept tip names (one per line)')
    ap.add_argument('--out-dropped', default=None, help='Optional path to write dropped tip names (one per line)')

    args = ap.parse_args()

    keep_vals = None
    if args.keep_values:
        keep_vals = [v.strip() for v in args.keep_values.split(',') if v.strip()]

    kept, dropped = prune_tree(
        tree_path=args.tree,
        metadata_path=args.meta,
        out_tree_path=args.out_tree,
        id_col=args.id_col,
        keep_col=args.keep_col,
        keep_values=keep_vals,
        query=args.query,
        mode=args.mode,
        tip_normalize_regex=args.tip_normalize_regex,
        tip_normalize_group=args.tip_normalize_group,
        out_kept=args.out_kept,
        out_dropped=args.out_dropped,
    )
    sys.stderr.write(f"[done] Kept {kept} tips; dropped {dropped}. Wrote: {args.out_tree}\n")


if __name__ == '__main__':
    main()
