#!/usr/bin/env python3
"""Build S3-filtered ATAC locus tables and stage files from full per-locus ATAC outputs.

Recomputes per-species q75 on S3 loci and reclassifies atac_open_state; writes
out/{gkey}_atac.tsv.gz, work/segments/{gkey}.tsv (minimal status column for
12_annotate_merge --summaries-only), and summary_species_atac.tsv /
summary_class_atac.tsv (mean_signal/overlap; enrichment fold/p intentionally left NA).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import math
import os
import sys

import numpy as np


def tss_bin(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return "NA"
    if x <= -100000: return "<=-100k"
    if x <= -10000: return "-100k..-10k"
    if x <= -1000: return "-10k..-1k"
    if x <= -500: return "-1k..-500"
    if x <= -200: return "-500..-200"
    if x <= -50: return "-200..-50"
    if x <= 0: return "-50..0"
    if x <= 50: return "0..50"
    if x <= 200: return "50..200"
    if x <= 500: return "200..500"
    if x <= 1000: return "500..1k"
    if x <= 10000: return "1k..10k"
    if x <= 100000: return "10k..100k"
    return ">100k"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--s3-loci", required=True)
    ap.add_argument("--refmap", required=True)
    args = ap.parse_args()

    targets = ["Arabidopsis_thaliana", "Solanum_lycopersicum",
               "Triticum_aestivum", "Oryza_sativa"]
    os.makedirs(os.path.join(args.out_root, "out"), exist_ok=True)
    os.makedirs(os.path.join(args.out_root, "work", "segments"), exist_ok=True)

    s3 = {k: set() for k in targets}
    with gzip.open(args.s3_loci, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            gk = p[ix["genome_key"]]
            if gk in s3:
                s3[gk].add(p[ix["uid"]])

    organelle = {}
    with open(args.refmap, newline="") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            organelle[p[ix["genome_key"]]] = {x.strip() for x in (p[ix["organelle_chroms"]] if "organelle_chroms" in ix else "").split(",") if x.strip()}

    sp_rows = []
    cls_rows_all = []
    for gkey in targets:
        uids = s3[gkey]
        print(f"[atac_s3] {gkey}: S3 uids={len(uids):,}", flush=True)
        sig_path = os.path.join(args.full_root, "work", "signals", f"{gkey}_loci.tsv")
        means = []
        with open(sig_path) as fh:
            next(fh, None)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[0] in uids and p[1] != "NA":
                    try:
                        v = float(p[1])
                    except ValueError:
                        continue
                    if math.isfinite(v):
                        means.append(v)
        q75 = float(np.percentile(np.asarray(means, dtype=np.float64), 75)) if means else math.nan
        print(f"[atac_s3] {gkey}: finite signals={len(means):,} q75={q75:.6f}", flush=True)

        src = os.path.join(args.full_root, "out", f"{gkey}_atac.tsv.gz")
        dst = os.path.join(args.out_root, "out", f"{gkey}_atac.tsv.gz")
        seg_dst = os.path.join(args.out_root, "work", "segments", f"{gkey}.tsv")
        n_rows = 0
        n_ov = 0
        n_sig = 0
        s_sig = 0.0
        seen = set()
        cls_stats = {}
        org_chroms = organelle.get(gkey, set())
        with gzip.open(src, "rt") as fa, gzip.open(dst, "wt") as fo, open(seg_dst, "w") as fseg:
            ha = fa.readline().rstrip("\n").split("\t")
            ia = {c: i for i, c in enumerate(ha)}
            needed = ["uid", "chrom", "ecc_class", "atac_peak_overlap",
                      "atac_signal_mean", "atac_open_state"]
            for c in needed:
                if c not in ia:
                    raise SystemExit(f"{gkey}: missing column {c}")
            iu, ichrom, ic, io, isig, ist = (ia[c] for c in needed)
            fo.write("\t".join(ha) + "\n")
            fseg.write("status\n")
            for line in fa:
                ar = line.rstrip("\n").split("\t")
                uid = ar[iu]
                if uid not in uids:
                    continue
                n_rows += 1
                m = ar[isig]
                if m == "NA":
                    state = "NA"
                else:
                    try:
                        fm = float(m)
                    except ValueError:
                        fm = math.nan
                    state = "open" if (math.isfinite(fm) and math.isfinite(q75) and fm >= q75) else "closed"
                ar[ist] = state
                fo.write("\t".join(ar) + "\n")
                fseg.write("organelle\n" if ar[ichrom] in org_chroms else "ok\n")
                cls = ar[ic]
                isov = ar[io] == "true"
                if isov:
                    n_ov += 1
                if m != "NA":
                    try:
                        fm = float(m)
                    except ValueError:
                        fm = math.nan
                    if math.isfinite(fm):
                        s_sig += fm
                        n_sig += 1
                if uid not in seen:
                    seen.add(uid)
                st = cls_stats.setdefault(cls, {"rows": 0, "uids": set(), "ov": 0,
                                                "sig_sum": 0.0, "sig_n": 0})
                st["rows"] += 1
                st["uids"].add(uid)
                if isov:
                    st["ov"] += 1
                if m != "NA":
                    try:
                        fm = float(m)
                    except ValueError:
                        fm = math.nan
                    if math.isfinite(fm):
                        st["sig_sum"] += fm
                        st["sig_n"] += 1
            print(f"[atac_s3] {gkey}: kept rows={n_rows:,} unique={len(seen):,} "
                  f"overlap={n_ov:,} finite_signal={n_sig:,}", flush=True)
            if n_rows != len(seen):
                print(f"[atac_s3] WARN {gkey}: duplicate uids in filtered rows", flush=True)
            sp_rows.append([
                gkey, n_rows, len(seen),
                f"{n_ov / n_rows:.4f}" if n_rows else "NA",
                f"{s_sig / n_sig:.4f}" if n_sig else "NA",
                "NA", "NA", len(cls_stats),
            ])
            for cls, st in sorted(cls_stats.items()):
                cls_rows_all.append([
                    gkey, cls, st["rows"], len(st["uids"]),
                    f"{st['ov'] / st['rows']:.4f}" if st["rows"] else "NA",
                    "NA", "NA",
                    f"{st['sig_sum'] / st['sig_n']:.4f}" if st["sig_n"] else "NA",
                ])

    with open(os.path.join(args.out_root, "out", "summary_species_atac.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "n_segments_rows", "n_loci", "loci_overlap_rate",
                    "mean_signal", "fold_bp_500", "p_bp_500", "n_class"])
        w.writerows(sp_rows)
    with open(os.path.join(args.out_root, "out", "summary_class_atac.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "ecc_class", "n_segments_rows", "n_loci",
                    "loci_overlap_rate", "fold_bp_500", "p_bp_500", "mean_signal"])
        w.writerows(cls_rows_all)
    print("[atac_s3] done", flush=True)


if __name__ == "__main__":
    main()
