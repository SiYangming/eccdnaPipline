#!/usr/bin/env python3
"""Recompute eccEvolution conservation summary tables from S3-filtered locus scores.

Uses the existing genome-wide background (symlinked from full results) and the
functions in 14_conservation_track.py to keep the output schema identical.
"""
from __future__ import annotations

import argparse
import importlib.util
import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


def load14(path):
    spec = importlib.util.spec_from_file_location("cons14", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s3-root", required=True)
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--script14", required=True)
    args = ap.parse_args()
    m14 = load14(args.script14)
    root = args.s3_root
    full = args.full_root

    for tag, prefix in [("full_Ath", "Ath_allchr_phyloP"),
                        ("full_Oryza", "Oryza_allchr_phyloP")]:
        d = os.path.join(root, "out", "conservation", tag)
        fd = os.path.join(full, "out", "conservation", tag)
        obs_path = os.path.join(d, f"{prefix}_locus_scores.tsv.gz")
        print(f"[cons_s3] {tag}: reading {obs_path}", flush=True)
        obs = pd.read_csv(obs_path, sep="\t", dtype={"chrom": str, "uid": str},
                          keep_default_na=False)
        for c in ("length", "n_scored", "covered_frac", "mean_phylop",
                  "frac_gt_0", "frac_gt_1", "frac_lt_0"):
            if c in obs.columns:
                obs[c] = pd.to_numeric(obs[c], errors="coerce")
        print(f"[cons_s3] {tag}: rows={len(obs):,}", flush=True)
        src = m14.summarize(obs, "phylop", ["source_type", "length_bin"])
        src.to_csv(os.path.join(d, f"{prefix}_summary_by_source.tsv"), sep="\t", index=False)
        ann = m14.summarize(obs, "phylop", ["anno_class", "length_bin"])
        ann.to_csv(os.path.join(d, f"{prefix}_summary_by_annotation.tsv"), sep="\t", index=False)

        # per-chrom overall summary; reuse chrom_len from the full-run table
        full_overall = pd.read_csv(os.path.join(fd, f"{prefix}_summary_overall.tsv"),
                                   sep="\t", dtype={"chrom": str})
        rows = []
        for chrom, sub in obs.groupby("chrom", sort=False):
            frow = full_overall[full_overall["chrom"] == str(chrom)]
            rows.append({
                "chrom": chrom, "n_loci": len(sub),
                "chrom_len": int(frow["chrom_len"].iloc[0]) if len(frow) else int(sub["end"].max()) + 1,
                "n_scored_median": float(np.nanmedian(sub["n_scored"])),
                "covered_frac_median": float(np.nanmedian(sub["covered_frac"])),
                "mean_median": float(np.nanmedian(sub["mean_phylop"])),
                "frac_median": float(np.nanmedian(sub["frac_gt_0"])),
            })
        pd.DataFrame(rows).to_csv(os.path.join(d, f"{prefix}_summary_overall.tsv"), sep="\t", index=False)

        bg_path = os.path.join(d, f"{prefix}_background.tsv.gz")
        bg = pd.read_csv(bg_path, sep="\t", usecols=["frac_gt_0", "mean_phylop"])
        report = [
            f"track=S3-subset (filtered from {prefix}_locus_scores.tsv.gz)",
            "score_type=phylop",
            f"loci={len(obs):,}",
            f"median covered_frac={np.nanmedian(obs['covered_frac']):.4f}",
            f"median mean_phylop={np.nanmedian(obs['mean_phylop']):.4f}",
            f"median frac_gt_0={np.nanmedian(obs['frac_gt_0']):.4f}",
            f"background_n={len(bg):,}",
            f"background median mean_phylop={np.nanmedian(bg['mean_phylop']):.4f}",
            f"background median frac_gt_0={np.nanmedian(bg['frac_gt_0']):.4f}",
        ]
        b = bg["frac_gt_0"].dropna().to_numpy()
        bg_med = float(np.median(b)) if len(b) else np.nan
        for sname, sub in obs.groupby("source_type", sort=False):
            a = sub["frac_gt_0"].dropna().to_numpy()
            if len(a) > 10 and len(b) > 10:
                p = mannwhitneyu(a, b, alternative="two-sided").pvalue
                report.append(
                    f"{sname}: n={len(a):,} median={np.median(a):.4f} "
                    f"bg_median={bg_med:.4f} delta={np.median(a) - bg_med:+.4f} p={p:.3e}")
        with open(os.path.join(d, f"{prefix}_report.txt"), "w") as fh:
            fh.write("\n".join(report) + "\n")
        print(f"[cons_s3] {tag}: wrote summaries/report", flush=True)


if __name__ == "__main__":
    main()
