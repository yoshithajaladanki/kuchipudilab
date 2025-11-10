#!/usr/bin/env python3

import csv
import re
import sys
import time
import argparse
from dataclasses import dataclass
from typing import List, Optional, Tuple

try:
    from Bio import Entrez
except Exception as e:
    print("ERROR: Biopython is required. Install with: python3 -m pip install --user biopython")
    sys.exit(1)

# ---------------------------
# Configurable defaults
# ---------------------------

DEFAULT_MARKERS = ["16S", "12S", "COI", "COX1", "CO1", "CytB"]
# Length windows are intentionally broad to avoid over-filtering across taxa
LENGTH_WINDOWS = {
    "16S":  (500, 2500),   # mito 16S ~1.5kb, but varies across vertebrates/invertebrates
    "12S":  (300, 1500),   # mito 12S commonly ~950bp
    "COI":  (400, 2000),   # barcode ~650bp; full gene ~1500bp
    "COX1": (400, 2000),
    "CO1":  (400, 2000),
    "CytB": (400, 1500),   # ~1100bp typical
    "_ANY": (200, 5000),   # fallback window
}

PAUSE_SEC = 0.34  # be polite to NCBI (<=3 req/sec)

@dataclass
class Hit:
    ncbi_id: str
    accver: str
    title: str
    length: int
    marker: str
    score: int

def norm_space(s: str) -> str:
    return re.sub(r"\s+", " ", s.strip())

def read_species_from_csv(csv_path: str) -> List[str]:
    names = []
    with open(csv_path, newline="", encoding="utf-8") as f:
        r = csv.reader(f)
        for row in r:
            if not row or len(row) < 2:
                continue
            sci = norm_space(row[1])
            if sci and sci.lower() not in {"scientific name","scientific_name","species","taxon"}:
                names.append(sci)
    # deduplicate but preserve order
    seen = set()
    deduped = []
    for n in names:
        if n not in seen:
            deduped.append(n); seen.add(n)
    return deduped

def esearch_ids(term: str, retmax: int = 10) -> List[str]:
    h = Entrez.esearch(db="nucleotide", term=term, retmode="xml", retmax=retmax)
    data = Entrez.read(h); h.close()
    return data.get("IdList", [])

def esummary(ids: List[str]):
    if not ids:
        return []
    h = Entrez.esummary(db="nucleotide", id=",".join(ids), retmode="xml")
    data = Entrez.read(h); h.close()
    return data

def choose_best(ids: List[str], marker: str) -> Optional[Hit]:
    if not ids:
        return None
    summaries = esummary(ids)
    best: Optional[Hit] = None
    lo, hi = LENGTH_WINDOWS.get(marker, LENGTH_WINDOWS["_ANY"])
    for s in summaries:
        acc  = s.get("AccessionVersion","")
        titl = s.get("Title","")
        try:
            length = int(s.get("Length", 0))
        except Exception:
            length = 0

        # scoring
        score = 0
        tlow = titl.lower()
        # prefer explicit gene mentions
        if marker.lower() in tlow:
            score += 3
        elif marker.lower() == "coi" and ("cox1" in tlow or "co1" in tlow):
            score += 2
        elif marker.lower() in ["cox1","co1"] and ("coi" in tlow):
            score += 2
        if "16 s" in tlow or "16s" in tlow:
            if marker == "16S": score += 2
        if "12 s" in tlow or "12s" in tlow:
            if marker == "12S": score += 2
        # prefer plausible lengths
        if lo <= length <= hi:
            score += 2
        # avoid metagenome/environmental
        if any(x in tlow for x in ["metagenome","metatranscriptome","uncultured","environmental"]):
            score -= 2

        hit = Hit(ncbi_id=s["Id"], accver=acc, title=titl, length=length, marker=marker, score=score)
        if best is None or hit.score > best.score or (hit.score == best.score and hit.length > best.length):
            best = hit
    return best

def try_one_marker(species: str, marker: str) -> Optional[Hit]:
    # Strategy 1: Title-targeted search
    q1 = f"\"{species}\"[Organism] AND ({marker}[Title])"
    ids = esearch_ids(q1, retmax=15)
    time.sleep(PAUSE_SEC)
    best = choose_best(ids, marker)
    if best: return best

    # Strategy 2: broader field + exclude environmental
    if marker.upper() in ["16S","12S"]:
        broad = f"\"{species}\"[Organism] AND ({marker}[All Fields]) NOT environmental[All Fields]"
    elif marker.upper() in ["COI","COX1","CO1","CYTB"]:
        broad = f"\"{species}\"[Organism] AND (cytochrome[Title] OR {marker}[All Fields]) NOT environmental[All Fields]"
    else:
        broad = f"\"{species}\"[Organism] AND ({marker}[All Fields])"
    ids = esearch_ids(broad, retmax=15)
    time.sleep(PAUSE_SEC)
    best = choose_best(ids, marker)
    if best: return best

    # Strategy 3: any mitochondrial gene if marker is protein-coding
    if marker.upper() in ["COI","COX1","CO1","CYTB"]:
        any_mito = f"\"{species}\"[Organism] AND (mitochondr*[Title]) NOT environmental[All Fields]"
        ids = esearch_ids(any_mito, retmax=15)
        time.sleep(PAUSE_SEC)
        best = choose_best(ids, marker)
        if best: return best

    return None

def fetch_fasta(ncbi_id: str) -> str:
    h = Entrez.efetch(db="nucleotide", id=ncbi_id, rettype="fasta", retmode="text")
    txt = h.read(); h.close()
    return txt.strip()

def main():
    ap = argparse.ArgumentParser(description="Fetch marker gene FASTA per species and build a combined FASTA + log.")
    ap.add_argument("-i","--input_csv", default="full_list.csv", help="CSV with two columns: common_name,scientific_name (no header).")
    ap.add_argument("-o","--out_fasta", default="phylo_sequences.fasta", help="Output multi-FASTA path.")
    ap.add_argument("-l","--log_csv", default="fetch_log.csv", help="Output log CSV.")
    ap.add_argument("-m","--markers", default=",".join(DEFAULT_MARKERS),
                    help=f"Comma list of markers to try in order (default: {','.join(DEFAULT_MARKERS)}).")
    ap.add_argument("--email", required=True, help="Your email for NCBI Entrez (required).")
    ap.add_argument("--pause", type=float, default=PAUSE_SEC, help="Pause seconds between NCBI calls (default 0.34).")
    args = ap.parse_args()

    Entrez.email = args.email
    Entrez.tool  = "species_marker_fetcher"
    global PAUSE_SEC
    PAUSE_SEC = max(0.34, float(args.pause))

    species_list = read_species_from_csv(args.input_csv)
    print(f"[INFO] Loaded {len(species_list)} species from {args.input_csv}")

    markers = [m.strip() for m in args.markers.split(",") if m.strip()]
    print(f"[INFO] Marker priority: {markers}")

    found_count = 0
    with open(args.out_fasta, "w", encoding="utf-8") as fout, \
         open(args.log_csv, "w", newline="", encoding="utf-8") as flog:

        lw = csv.writer(flog)
        lw.writerow(["species","status","marker","accession","length","title","note"])

        for i, sp in enumerate(species_list, 1):
            print(f"[{i}/{len(species_list)}] {sp} ...")
            best_hit: Optional[Hit] = None
            tried = []

            for mk in markers:
                tried.append(mk)
                try:
                    hit = try_one_marker(sp, mk)
                    if hit:
                        best_hit = hit
                        break
                except Exception as e:
                    lw.writerow([sp, "error", mk, "", "", "", f"search_failed: {e}"])
                    print(f"   !! search error for {sp} {mk}: {e}")
                    time.sleep(PAUSE_SEC)

            if not best_hit:
                lw.writerow([sp, "not_found", "", "", "", "", f"tried={';'.join(tried)}"])
                print(f"   -> NOT FOUND (tried {tried})")
                continue

            # Fetch FASTA
            try:
                fasta = fetch_fasta(best_hit.ncbi_id)
                # relabel header
                # incoming header begins with >ACCESSION stuff; prepend species and marker
                fasta = re.sub(r"^>(\S+)", f">{sp.replace(' ', '_')}|{best_hit.accver}|{best_hit.marker}", fasta, flags=re.M)
                fout.write(fasta + "\n")
                lw.writerow([sp, "ok", best_hit.marker, best_hit.accver, best_hit.length, best_hit.title, ""])
                found_count += 1
                print(f"   -> OK {best_hit.marker} {best_hit.accver} len={best_hit.length}")
            except Exception as e:
                lw.writerow([sp, "error_fetch", best_hit.marker, best_hit.accver, best_hit.length, best_hit.title, str(e)])
                print(f"   !! fetch error for {sp}: {e}")
            time.sleep(PAUSE_SEC)

    print(f"[DONE] Fetched {found_count} / {len(species_list)} sequences.")
    print(f"[OUT] FASTA: {args.out_fasta}")
    print(f"[OUT] LOG  : {args.log_csv}")

if __name__ == "__main__":
    main()
