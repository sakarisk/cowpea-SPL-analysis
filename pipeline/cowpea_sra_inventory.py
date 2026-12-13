#!/usr/bin/env python3
"""
Inventory public cowpea (Vigna unguiculata) RNA-seq runs in NCBI SRA and
apply transparent inclusion filters, producing a flow table suitable for a
methods section / supplementary figure.

Requires: python >=3.8, requests, pandas
Needs network access to eutils.ncbi.nlm.nih.gov (run on a login node or
workstation with internet, not on an isolated compute node).

Usage:
    python cowpea_sra_inventory.py --email you@example.com [--api-key KEY]
        [--min-spots 5000000] [--outdir sra_inventory]

Outputs (in --outdir):
    runinfo_raw.csv          every run returned by the query
    runinfo_filtered.csv     runs passing all filters
    runinfo_excluded.csv     runs failing a filter, with the reason
    filter_flow.tsv          counts of runs / BioProjects after each step
    per_bioproject.tsv       runs, bases and median spots per BioProject (filtered set)
"""
import argparse
import io
import os
import sys
import time

import pandas as pd
import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DEFAULT_QUERY = (
    '"Vigna unguiculata"[Organism] AND "rna seq"[Strategy] '
    'AND "transcriptomic"[Source]'
)


def esearch(query, email, api_key):
    params = {
        "db": "sra", "term": query, "usehistory": "y",
        "retmax": 0, "retmode": "json", "email": email,
    }
    if api_key:
        params["api_key"] = api_key
    r = requests.get(f"{EUTILS}/esearch.fcgi", params=params, timeout=60)
    r.raise_for_status()
    res = r.json()["esearchresult"]
    return int(res["count"]), res["webenv"], res["querykey"]


def fetch_runinfo(count, webenv, query_key, email, api_key, batch=500):
    frames = []
    delay = 0.12 if api_key else 0.4  # stay under NCBI rate limits
    for start in range(0, count, batch):
        params = {
            "db": "sra", "query_key": query_key, "WebEnv": webenv,
            "rettype": "runinfo", "retmode": "text",
            "retstart": start, "retmax": batch, "email": email,
        }
        if api_key:
            params["api_key"] = api_key
        for attempt in range(4):
            try:
                r = requests.get(f"{EUTILS}/efetch.fcgi", params=params, timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException as e:
                if attempt == 3:
                    raise
                print(f"  retry after error: {e}", file=sys.stderr)
                time.sleep(2 * (attempt + 1))
        df = pd.read_csv(io.StringIO(r.text), low_memory=False)
        frames.append(df)
        print(f"  fetched {min(start + batch, count)}/{count}", file=sys.stderr)
        time.sleep(delay)
    out = pd.concat(frames, ignore_index=True)
    # efetch repeats header lines between batches in some cases
    out = out[out["Run"].astype(str).str.match(r"^[SDE]RR\d+$", na=False)]
    return out.drop_duplicates(subset="Run").reset_index(drop=True)


def apply_filters(df, min_spots, allow_non_illumina, flag_subspecies):
    steps = []  # (label, dataframe kept)
    excluded = []

    def step(label, mask, current):
        kept = current[mask]
        dropped = current[~mask].copy()
        if len(dropped):
            dropped["exclusion_reason"] = label
            excluded.append(dropped)
        steps.append((label, kept))
        return kept

    cur = df
    steps.append(("1. all runs returned by SRA query", cur))

    cur = step("2. species is Vigna unguiculata",
               cur["ScientificName"].astype(str).str.strip().eq("Vigna unguiculata"), cur)
    cur = step("3. LibraryStrategy RNA-Seq",
               cur["LibraryStrategy"].astype(str).eq("RNA-Seq"), cur)
    cur = step("4. LibrarySource TRANSCRIPTOMIC",
               cur["LibrarySource"].astype(str).eq("TRANSCRIPTOMIC"), cur)
    if not allow_non_illumina:
        cur = step("5. Illumina platform",
                   cur["Platform"].astype(str).str.upper().eq("ILLUMINA"), cur)
    cur = step(f"6. >= {min_spots:,} spots per run",
               pd.to_numeric(cur["spots"], errors="coerce").fillna(0) >= min_spots, cur)

    if flag_subspecies:
        # SRA ScientificName does not separate subspecies; flag by name text.
        text = (cur["SampleName"].astype(str) + " " + cur["LibraryName"].astype(str)).str.lower()
        is_asp = text.str.contains("sesquipedalis|asparagus|yardlong|yard-long", regex=True)
        cur = step("7. not flagged as asparagus bean (sesquipedalis)", ~is_asp, cur)

    flow = pd.DataFrame(
        [(lab, len(d), d["BioProject"].nunique()) for lab, d in steps],
        columns=["step", "runs", "bioprojects"],
    )
    excl = pd.concat(excluded, ignore_index=True) if excluded else pd.DataFrame()
    return cur.reset_index(drop=True), excl, flow


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--email", required=True, help="required by NCBI E-utilities policy")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="optional NCBI API key (or set NCBI_API_KEY)")
    ap.add_argument("--query", default=DEFAULT_QUERY)
    ap.add_argument("--min-spots", type=int, default=5_000_000,
                    help="minimum reads (spots) per run; default 5M")
    ap.add_argument("--allow-non-illumina", action="store_true")
    ap.add_argument("--no-subspecies-flag", action="store_true",
                    help="keep runs that look like asparagus bean")
    ap.add_argument("--outdir", default="sra_inventory")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    print("Searching SRA ...", file=sys.stderr)
    count, webenv, qkey = esearch(args.query, args.email, args.api_key)
    print(f"SRA records matched: {count}", file=sys.stderr)
    if count == 0:
        sys.exit("No records matched; check the query or network access.")

    raw = fetch_runinfo(count, webenv, qkey, args.email, args.api_key)
    raw.to_csv(os.path.join(args.outdir, "runinfo_raw.csv"), index=False)

    kept, excluded, flow = apply_filters(
        raw, args.min_spots, args.allow_non_illumina, not args.no_subspecies_flag
    )
    kept.to_csv(os.path.join(args.outdir, "runinfo_filtered.csv"), index=False)
    if len(excluded):
        excluded.to_csv(os.path.join(args.outdir, "runinfo_excluded.csv"), index=False)
    flow.to_csv(os.path.join(args.outdir, "filter_flow.tsv"), sep="\t", index=False)

    per_bp = (
        kept.assign(spots=pd.to_numeric(kept["spots"], errors="coerce"),
                    bases=pd.to_numeric(kept["bases"], errors="coerce"))
        .groupby("BioProject")
        .agg(runs=("Run", "count"),
             biosamples=("BioSample", "nunique"),
             median_spots=("spots", "median"),
             total_Gbases=("bases", lambda s: round(s.sum() / 1e9, 2)),
             center=("CenterName", lambda s: s.mode().iat[0] if len(s.mode()) else ""))
        .sort_values("runs", ascending=False)
    )
    per_bp.to_csv(os.path.join(args.outdir, "per_bioproject.tsv"), sep="\t")

    print("\nFilter flow:")
    print(flow.to_string(index=False))
    print(f"\nFiltered set: {len(kept)} runs in {kept['BioProject'].nunique()} BioProjects")
    print(f"Outputs written to: {args.outdir}/")
    print("\nNote: tissue, genotype and treatment are NOT in RunInfo. Pull BioSample "
          "attributes (efetch -db biosample) or the source papers before assigning "
          "samples to biological conditions.")


if __name__ == "__main__":
    main()
