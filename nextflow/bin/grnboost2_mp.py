#!/usr/bin/env python
"""GRNBoost2 without a Dask scheduler: arboreto's per-target function run through
multiprocessing. Input: genes x samples CSV (first column = gene IDs), regulator list."""
import argparse, os, sys, time
import dask
dask.config.set({"dataframe.query-planning": False})
import numpy as np
import pandas as pd
from multiprocessing import Pool
from arboreto.core import SGBM_KWARGS, EARLY_STOP_WINDOW_LENGTH, to_tf_matrix, infer_partial_network

G = {}

def work(i):
    return infer_partial_network("GBM", SGBM_KWARGS, G["tfm"], G["tfn"], G["genes"][i], G["x"][:, i],
                                 include_meta=False,
                                 early_stop_window_length=EARLY_STOP_WINDOW_LENGTH, seed=G["seed"])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expr", required=True)
    ap.add_argument("--tfs", required=True)
    ap.add_argument("--loci", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=54321)
    ap.add_argument("--limit", type=int, default=0, help="smoke test: run only this many random targets")
    ap.add_argument("--top_edges", type=int, default=500000)
    a = ap.parse_args()

    df = pd.read_csv(a.expr, index_col=0)
    genes = [str(g) for g in df.index]
    gset = set(genes)
    tfs = [t.strip() for t in open(a.tfs) if t.strip() in gset]
    print(f"genes: {len(genes)}  samples: {df.shape[1]}  regulators present: {len(tfs)}", flush=True)
    if len(tfs) < 20:
        sys.exit("too few regulators found among the genes")
    x = df.values.T.astype(np.float64)                      # samples x genes
    tfm, tfn = to_tf_matrix(x, genes, set(tfs))
    G.update(genes=genes, x=x, tfm=tfm, tfn=tfn, seed=a.seed)

    idx = list(range(len(genes)))
    n_all = len(idx)
    if a.limit and a.limit < n_all:
        idx = sorted(np.random.RandomState(a.seed).choice(idx, a.limit, replace=False).tolist())
    print(f"targets to run: {len(idx)} of {n_all}; workers: {a.workers}", flush=True)

    t0 = time.time(); frames = []
    with Pool(a.workers) as pool:
        for k, fr in enumerate(pool.imap_unordered(work, idx, chunksize=8), 1):
            frames.append(fr)
            if k % 1000 == 0:
                print(f"  {k} targets, {(time.time() - t0) / 60:.1f} min", flush=True)
    el = time.time() - t0
    print(f"done: {len(idx)} targets in {el:.0f} s on {a.workers} workers", flush=True)
    if a.limit:
        print(f"PROJECTED FULL RUN ({n_all} targets): {el * n_all / len(idx) / 3600:.1f} hours on {a.workers} workers", flush=True)

    res = pd.concat(frames, ignore_index=True)
    res.columns = ["regulator", "target", "importance"]
    res = res.sort_values("importance", ascending=False).reset_index(drop=True)
    res["rank"] = np.arange(1, len(res) + 1)
    res.to_csv(a.out, sep="\t", index=False)
    print(f"edges: {len(res)} -> {a.out}", flush=True)

    if a.limit == 0:
        d = os.path.dirname(a.out)
        top = res.head(a.top_edges)
        top.to_csv(os.path.join(d, "grnboost2_top_edges.csv"), index=False)
        hub = (top.groupby("regulator")["importance"].agg(n_edges_in_top="size", sum_importance="sum")
                  .reset_index().sort_values(["n_edges_in_top", "sum_importance"], ascending=False))
        hub.to_csv(os.path.join(d, "grnboost2_hub_regulators.csv"), index=False)
        loci = [l.strip() for l in open(a.loci)] if a.loci and os.path.exists(a.loci) else []
        loci = [l for l in loci if l]
        if loci:
            res[res.regulator.isin(loci)].groupby("regulator").head(200).to_csv(
                os.path.join(d, "VuSPL_as_regulator_top_targets.csv"), index=False)
            res[res.target.isin(loci)].groupby("target").head(50).to_csv(
                os.path.join(d, "VuSPL_as_target_top_regulators.csv"), index=False)
        print("summary tables written", flush=True)

if __name__ == "__main__":
    main()
