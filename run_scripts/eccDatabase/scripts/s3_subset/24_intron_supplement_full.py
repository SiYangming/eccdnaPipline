#!/usr/bin/env python3
"""24_intron_supplement_full.py -- updated full-data intron supplement.

Uses new full-locus raw63 HOMER annotations and per-score 250k/600k HOMER
background samples (same background samples as annotation-matched analysis).
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ANNO_RE = re.compile(r"^([A-Za-z_]+)")

DATASETS = [
    dict(score="phylop", species="Ath",
         obs="out/conservation/full_Ath/Ath_allchr_phyloP_locus_scores.tsv.gz",
         bg="work/conservation_matched_merged/Ath/bg_sample.tsv.gz",
         bg_raw63="work/conservation_matched_merged/Ath/bg.homer.raw63.txt",
         metrics=["frac_gt_0", "mean_phylop"]),
    dict(score="phylop", species="Oryza",
         obs="out/conservation/full_Oryza/Oryza_allchr_phyloP_locus_scores.tsv.gz",
         bg="work/conservation_matched_merged/Oryza/bg_sample.tsv.gz",
         bg_raw63="work/conservation_matched_merged/Oryza/bg.homer.raw63.txt",
         metrics=["frac_gt_0", "mean_phylop"]),
    dict(score="phastcons", species="Ath",
         obs="out/conservation/full_Ath_phastcons/Ath_allchr_phastCons_locus_scores.tsv.gz",
         bg="work/conservation_matched_merged/Ath_phastcons/bg_sample.tsv.gz",
         bg_raw63="work/conservation_matched_merged/Ath_phastcons/bg.homer.raw63.txt",
         metrics=["frac_ge_0.8", "mean_phastcons", "frac_ge_0.5"]),
    dict(score="phastcons", species="Oryza",
         obs="out/conservation/full_Oryza_phastcons/Oryza_allchr_phastCons_locus_scores.tsv.gz",
         bg="work/conservation_matched_merged/Oryza_pcgerp/bg_sample.tsv.gz",
         bg_raw63="work/conservation_matched_merged/Oryza_pcgerp/bg.homer.raw63.txt",
         metrics=["frac_ge_0.8", "mean_phastcons", "frac_ge_0.5"]),
    dict(score="gerp", species="Oryza",
         obs="out/conservation/full_Oryza_gerp/Oryza_allchr_gerp_locus_scores.tsv.gz",
         bg="work/conservation_matched_merged/Oryza_pcgerp/bg_sample_gerp.tsv.gz",
         bg_raw63="work/conservation_matched_merged/Oryza_pcgerp/bg.homer.raw63.txt",
         metrics=["frac_gt_0", "mean_gerp"]),
]


def homo_class(s: pd.Series) -> pd.Series:
    return (s.astype(str).str.extract(r"^([A-Za-z_]+)", expand=False)
            .fillna("NA"))


def read_homer_class(path: Path, key_col: str = "PeakID") -> pd.DataFrame:
    h = pd.read_csv(path, sep="\t", dtype=str, low_memory=False,
                    usecols=lambda c: c.startswith(key_col) or c == "Annotation")
    pid = [c for c in h.columns if c.startswith(key_col)][0]
    out = pd.DataFrame({key_col: h[pid],
                        "anno_class_raw63": homo_class(h["Annotation"])})
    # deduplicate by key if any
    return out.drop_duplicates(subset=[key_col])


def calc(x: pd.Series, y: pd.Series):
    x = x.dropna().to_numpy()
    y = y.dropna().to_numpy()
    if len(x) < 10 or len(y) < 10:
        return dict(n_obs=len(x), n_bg=len(y), med_obs=np.nan, med_bg=np.nan,
                    delta_med=np.nan, cliff=np.nan, p=np.nan)
    u = float(mannwhitneyu(x, y, alternative="two-sided",
                           method="asymptotic").statistic)
    p = float(mannwhitneyu(x, y, alternative="two-sided",
                           method="asymptotic").pvalue)
    cliff = 2.0 * u / (len(x) * len(y)) - 1.0
    return dict(n_obs=len(x), n_bg=len(y),
                med_obs=float(np.median(x)), med_bg=float(np.median(y)),
                delta_med=float(np.median(x) - np.median(y)),
                cliff=float(cliff), p=float(p))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccEvolution")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--species", default="all", choices=["all", "Ath", "Oryza"])
    ap.add_argument("--nsample", type=int, default=10000)
    args = ap.parse_args()
    root = Path(args.root)
    out = Path(args.outdir) if args.outdir else root / "out/conservation/intron_supplement"
    out.mkdir(parents=True, exist_ok=True)

    obs_cls = {}
    for sp in ("Ath", "Oryza"):
        if args.species != "all" and sp != args.species:
            continue
        op = root / f"work/intron_anno_new/{sp}_obs.homer.raw63.txt"
        if op.exists() and op.stat().st_size > 0:
            print(f"[24] reading {op}", flush=True)
            h = read_homer_class(op, "PeakID")
            h["PeakID"] = h["PeakID"].str.replace(r"^u", "", regex=True)
            obs_cls[sp] = h.drop_duplicates(subset=["PeakID"])

    bg_cache = {}
    rows = []
    prop_rows = []
    plot_parts = []
    for ds in DATASETS:
        sp, score = ds["species"], ds["score"]
        if args.species != "all" and sp != args.species:
            continue
        if sp not in obs_cls:
            print(f"[24] skip {score} {sp}: missing obs raw63 HOMER", flush=True)
            continue
        bpath = root / ds["bg_raw63"]
        if not bpath.exists():
            print(f"[24] skip {score} {sp}: missing bg raw63 HOMER {bpath}", flush=True)
            continue
        if str(bpath) not in bg_cache:
            print(f"[24] reading {bpath}", flush=True)
            bg_cache[str(bpath)] = read_homer_class(bpath, "PeakID").rename(
                columns={"PeakID": "bg_id"})
        bcls_df = bg_cache[str(bpath)]
        print(f"[24] processing {score} {sp}", flush=True)
        ocls = obs_cls[sp]["anno_class_raw63"].value_counts()
        bcls = bcls_df["anno_class_raw63"].value_counts()
        for cls in ["promoter", "TTS", "exon", "intron", "Intergenic", "NA"]:
            prop_rows.append(dict(score=score, species=sp, anno_class=cls,
                                  obs_n=int(ocls.get(cls, 0)),
                                  bg_n=int(bcls.get(cls, 0)),
                                  obs_pct=ocls.get(cls, 0) / max(ocls.sum(), 1),
                                  bg_pct=bcls.get(cls, 0) / max(bcls.sum(), 1)))
        usecols = ["uid"] + ds["metrics"]
        obs = pd.read_csv(root / ds["obs"], sep="\t",
                          usecols=lambda c: c in usecols, dtype={"uid": str})
        obs = obs.rename(columns={"uid": "PeakID"}).merge(
            obs_cls[sp], on="PeakID", how="left")
        obs["anno_class_raw63"] = obs["anno_class_raw63"].fillna("NA")
        obs_intron = obs[obs["anno_class_raw63"] == "intron"]
        print(f"  obs rows={len(obs):,} intron={len(obs_intron):,}", flush=True)
        bg = pd.read_csv(root / ds["bg"], sep="\t",
                         usecols=lambda c: c in ds["metrics"])
        bg["bg_id"] = [f"BG{i:08d}" for i in range(len(bg))]
        bg = bg.merge(bcls_df, on="bg_id", how="left")
        bg["anno_class_raw63"] = bg["anno_class_raw63"].fillna("NA")
        bg_intron = bg[bg["anno_class_raw63"] == "intron"]
        print(f"  bg rows={len(bg):,} intron={len(bg_intron):,}", flush=True)
        for m in ds["metrics"]:
            st = calc(obs_intron[m], bg_intron[m])
            st.update(dict(score=score, species=sp, metric=m,
                           n_obs_all=len(obs), n_bg_all=len(bg),
                           obs_intron_pct=len(obs_intron) / max(len(obs), 1),
                           bg_intron_pct=len(bg_intron) / max(len(bg), 1)))
            rows.append(st)
            if m in ds["metrics"][:2]:
                for grp, s in [("eccDNA", obs_intron[m]), ("background", bg_intron[m])]:
                    v = s.dropna()
                    if len(v) > args.nsample:
                        v = v.sample(args.nsample, random_state=42)
                    plot_parts.append(pd.DataFrame({
                        "score": score, "species": sp, "metric": m,
                        "group": grp, "value": v.to_numpy()}))
            print(f"  {m}: n_obs={st['n_obs']:,} n_bg={st['n_bg']:,} "
                  f"med {st['med_obs']:.4g} vs {st['med_bg']:.4g} "
                  f"cliff={st['cliff']:.4f} p={st['p']:.3g}", flush=True)

    if rows:
        pd.DataFrame(rows).to_csv(out / "intron_supplement_stats.tsv",
                                  sep="\t", index=False)
    if prop_rows:
        pd.DataFrame(prop_rows).to_csv(out / "intron_category_proportions.tsv",
                                       sep="\t", index=False)
    if plot_parts:
        pd.concat(plot_parts, ignore_index=True).to_csv(
            out / "intron_supplement_plot_data.tsv.gz", sep="\t",
            index=False, compression="gzip")
    print("[24] done ->", out, flush=True)


if __name__ == "__main__":
    main()
