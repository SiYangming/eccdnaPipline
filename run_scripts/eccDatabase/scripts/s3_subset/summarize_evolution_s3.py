#!/usr/bin/env python3
"""Recompute eccEvolution S3 summary tables from S3-filtered per-locus evolution tables.

Outputs into <s3-root>/out:
  summary_conservation.tsv
  orthogroup_ecc_recurrence.tsv
  te_composition.tsv
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import os
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


def load_13(path):
    spec = importlib.util.spec_from_file_location("merge13", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s3-root", required=True)
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--script13", required=True)
    args = ap.parse_args()

    outdir = os.path.join(args.s3_root, "out")
    smap = pd.read_csv(os.path.join(args.full_root, "config", "species_map.tsv"), sep="\t")
    sp_of_key = dict(zip(smap["genome_key"], smap["species_dir"]))
    keys = [k for k in smap["genome_key"] if os.path.exists(os.path.join(outdir, f"{k}_evolution.tsv.gz"))]
    print(f"[evo_sum] genome_keys={len(keys)}", flush=True)

    m13 = load_13(args.script13)
    res = [d for d in sorted(glob.glob(os.path.join(args.full_root, "work", "orthofinder", "Results_*")))
           if os.path.exists(os.path.join(d, "Orthogroups", "Orthogroups.tsv"))]
    if not res:
        raise SystemExit("no OrthoFinder Results_*")
    og_meta, gene2og, og_species, og_genes, total_genes = m13.read_orthogroups(
        os.path.join(res[-1], "Orthogroups", "Orthogroups.tsv"))

    summary_rows = []
    te_rows = []
    og_loci_ecc = defaultdict(int)
    og_gene_set = defaultdict(set)

    for k in keys:
        path = os.path.join(outdir, f"{k}_evolution.tsv.gz")
        sp = sp_of_key.get(k)
        n = 0
        cons = Counter()
        te = Counter()
        for chunk in pd.read_csv(path, sep="\t", chunksize=1_000_000,
                                 usecols=lambda c: c in ("conservation_class", "te_class",
                                                         "orthogroup", "nearest_gene", "uid"),
                                 dtype={"uid": str, "nearest_gene": str, "orthogroup": str,
                                        "conservation_class": str, "te_class": str},
                                 keep_default_na=False):
            n += len(chunk)
            cons.update(chunk["conservation_class"].value_counts().to_dict())
            te.update(chunk["te_class"].value_counts().to_dict())
            sub = chunk[chunk["orthogroup"] != "NA"]
            if len(sub):
                vc = sub.groupby("orthogroup").size()
                for og_id, c in vc.items():
                    og_loci_ecc[og_id] += int(c)
                for og_id, g in zip(sub["orthogroup"], sub["nearest_gene"]):
                    og_gene_set[og_id].add(f"{k}:{m13.base_id(g)}")
        summary_rows.append((k, n, cons.get("conserved", 0), cons.get("species_specific", 0),
                             cons.get("NA", 0),
                             cons.get("conserved", 0) / n if n else 0,
                             cons.get("species_specific", 0) / n if n else 0))
        for tcls, c in te.items():
            te_rows.append((k, tcls, int(c), int(c) / n if n else 0))
        print(f"[evo_sum] {k}: n={n:,} cons={cons.get('conserved',0):,} "
              f"sp_spec={cons.get('species_specific',0):,} te_classes={len(te)}", flush=True)

    pd.DataFrame(summary_rows, columns=["genome_key", "n_loci", "n_conserved",
                                        "n_species_specific", "n_NA",
                                        "frac_conserved", "frac_species_specific"]).to_csv(
        os.path.join(outdir, "summary_conservation.tsv"), sep="\t", index=False)
    pd.DataFrame(te_rows, columns=["genome_key", "te_class", "n_loci", "frac"]).to_csv(
        os.path.join(outdir, "te_composition.tsv"), sep="\t", index=False)

    total_ecc_genes = sum(len(s) for s in og_gene_set.values())
    rows = []
    for og_id, sps in og_species.items():
        rows.append((og_id, len(sps), int(og_loci_ecc.get(og_id, 0)),
                     int(og_genes.get(og_id, 0)), len(og_gene_set.get(og_id, ()))))
    df = pd.DataFrame(rows, columns=["orthogroup", "n_species_total", "n_ecc_loci",
                                     "n_genes_in_og", "n_ecc_genes"])
    df["has_ecc_gene"] = df["n_ecc_genes"] > 0
    a = df["n_ecc_genes"].to_numpy(dtype=float)
    og_size = df["n_genes_in_og"].to_numpy(dtype=float)
    b = np.clip(og_size - a, 0, None)
    c = np.clip(total_ecc_genes - a, 0, None)
    d = np.clip(total_genes - og_size - c, 0, None)
    N, K, n = a + b + c + d, a + c, a + b
    with np.errstate(divide="ignore", invalid="ignore"):
        odds = (a * d) / (b * c)
    odds = np.where(np.isfinite(odds), odds, np.where(a * d > 0, np.inf, 0.0))
    keep = (N > 0) & (K > 0) & (n > 0) & (a > 0)
    pvals = np.ones(len(df))
    pvals[keep] = hypergeom.sf(a[keep] - 1, N[keep], K[keep], n[keep])
    df["odds_ratio"] = odds
    df["p_value"] = pvals
    df["p_adj"] = np.clip(pvals * len(df), 0, 1)
    df.sort_values(["n_ecc_genes", "odds_ratio"], ascending=False).to_csv(
        os.path.join(outdir, "orthogroup_ecc_recurrence.tsv"), sep="\t", index=False)
    print(f"[evo_sum] wrote summary_conservation/te_composition/orthogroup_ecc_recurrence "
          f"(total_ecc_genes={total_ecc_genes})", flush=True)


if __name__ == "__main__":
    main()
