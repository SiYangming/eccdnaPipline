#!/usr/bin/env python3
"""Create S3-filtered eccEvolution per-locus tables and conservation score tables."""
from __future__ import annotations

import argparse
import glob
import gzip
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--s3-loci", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_root, exist_ok=True)
    outdir = os.path.join(args.out_root, "out")
    os.makedirs(os.path.join(outdir, "conservation"), exist_ok=True)

    s3 = {}
    with gzip.open(args.s3_loci, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            gk = p[ix["genome_key"]]
            s3.setdefault(gk, set()).add(p[ix["uid"]])
    print(f"[evo_s3] loaded S3 uids for {len(s3)} genome_keys", flush=True)

    def filter_table(src, dst, uid_col="uid"):
        n = 0
        open_src = gzip.open if src.endswith(".gz") else open
        open_dst = gzip.open if dst.endswith(".gz") else open
        with open_src(src, "rt" if src.endswith(".gz") else "r") as fi, \
                open_dst(dst, "wt") as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            if uid_col not in ix:
                raise SystemExit(f"{src}: missing {uid_col}")
            iu = ix[uid_col]
            fo.write("\t".join(h) + "\n")
            # uid set is determined by genome_key from source filename externally
            uids = s3.get(current_gkey, set())
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if p[iu] in uids:
                    fo.write(line)
                    n += 1
        print(f"[evo_s3] {os.path.basename(src)} -> {n:,} rows", flush=True)

    # per-genome evolution + conservation(locus mapping) tables
    for src in sorted(glob.glob(os.path.join(args.full_root, "out", "*_evolution.tsv.gz"))):
        base = os.path.basename(src)
        dst = os.path.join(outdir, base)
        if os.path.exists(dst) and os.path.getsize(dst) > 1000:
            continue
        current_gkey = base[:-len("_evolution.tsv.gz")]
        filter_table(src, dst)

    for src in sorted(glob.glob(os.path.join(args.full_root, "out", "*_conservation.tsv"))):
        base = os.path.basename(src)
        current_gkey = base[:-len("_conservation.tsv")]
        if current_gkey not in s3:
            continue
        filter_table(src, os.path.join(outdir, base))

    # conservation full_Ath / full_Oryza locus_scores
    for tag, gk, prefix in [
        ("full_Ath", "Arabidopsis_thaliana", "Ath_allchr_phyloP"),
        ("full_Oryza", "Oryza_sativa", "Oryza_allchr_phyloP"),
    ]:
        src_dir = os.path.join(args.full_root, "out", "conservation", tag)
        dst_dir = os.path.join(outdir, "conservation", tag)
        os.makedirs(dst_dir, exist_ok=True)
        src = os.path.join(src_dir, f"{prefix}_locus_scores.tsv.gz")
        if os.path.exists(src):
            current_gkey = gk
            filter_table(src, os.path.join(dst_dir, f"{prefix}_locus_scores.tsv.gz"))
        # reuse background and annotation-matched background (same genome-wide background)
        for name in [f"{prefix}_background.tsv.gz", f"{prefix}_summary_background.tsv",
                     f"{prefix}_report.txt"]:
            s = os.path.join(src_dir, name)
            if os.path.exists(s):
                d = os.path.join(dst_dir, name)
                if not os.path.exists(d):
                    os.symlink(s, d)
        am_src = os.path.join(args.full_root, "out", "conservation", f"annotation_matched_{'Ath' if gk.startswith('Arabidopsis') else 'Oryza'}")
        am_dst = os.path.join(outdir, "conservation", f"annotation_matched_{'Ath' if gk.startswith('Arabidopsis') else 'Oryza'}")
        os.makedirs(am_dst, exist_ok=True)
        bg_h = os.path.join(am_src, "bg_homer_annotated.tsv.gz")
        if os.path.exists(bg_h):
            d = os.path.join(am_dst, "bg_homer_annotated.tsv.gz")
            if not os.path.exists(d):
                os.symlink(bg_h, d)

    print("[evo_s3] done", flush=True)


if __name__ == "__main__":
    main()
