#!/usr/bin/env python3
"""Rebuild S3 synteny edge tables preserving mapped/unmapped semantics.

Keeps every full-map row whose src_uid is in S3, then re-evaluates the
destination overlap against the S3 destination BED (<=10 kb support rule,
same as 07_map_ecc_to_pairs.py). Compared with naive both-endpoint filtering,
rows whose destination is not S3 stay as mapped-without-S3-target instead of
being dropped, so n_mapped / n_unmapped counts remain meaningful.
"""
from __future__ import annotations

import argparse
import gzip
import os

import numpy as np
import pandas as pd


def load_bed(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3],
                     names=["chrom", "start", "end", "uid"], dtype={"chrom": str})
    out = {}
    for c, g in df.groupby("chrom"):
        g = g.sort_values("start")
        out[c] = (g["start"].to_numpy(), g["end"].to_numpy(),
                  (g["end"] - g["start"]).to_numpy(), g["uid"].astype(str).to_numpy())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--s3-root", required=True)
    ap.add_argument("--s3-loci", required=True)
    args = ap.parse_args()
    s3 = {}
    with gzip.open(args.s3_loci, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            s3.setdefault(p[ix["genome_key"]], set()).add(p[ix["uid"]])
    src_dir = os.path.join(args.full_root, "out", "synteny")
    out_dir = os.path.join(args.s3_root, "out", "synteny")
    os.makedirs(out_dir, exist_ok=True)
    beds = {}
    for path in sorted(os.listdir(src_dir)):
        if not path.endswith("_to_.tsv.gz") and "_to_" not in path:
            continue
        if not path.endswith(".tsv.gz"):
            continue
        src, dst = path[:-len(".tsv.gz")].split("_to_", 1)
        us = s3.get(src, set())
        if dst not in beds:
            db = os.path.join(args.s3_root, "in", "ecc_loci", f"{dst}.bed")
            beds[dst] = load_bed(db) if os.path.exists(db) else {}
        bed = beds[dst]
        outp = os.path.join(out_dir, path)
        n_in = 0
        n_keep = 0
        n_sup = 0
        with gzip.open(os.path.join(src_dir, path), "rt") as fi, \
                gzip.open(outp, "wt") as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            fo.write("\t".join(h) + "\n")
            iu, ic, is_, ie = ix["src_uid"], ix["dst_chrom"], ix["dst_start"], ix["dst_end"]
            for line in fi:
                n_in += 1
                p = line.rstrip("\n").split("\t")
                if p[iu] not in us:
                    continue
                n_keep += 1
                chrom, s, e = p[ic], int(p[is_]), int(p[ie])
                hit, sup = "", 0
                arr = bed.get(chrom)
                if arr is not None:
                    ts, te, tlen, tuid = arr
                    j = int(np.searchsorted(ts, e, side="right") - 1)
                    while j >= 0 and te[j] > s:
                        if ts[j] < e and tlen[j] <= 10000:
                            hit, sup = tuid[j], 1
                            break
                        j -= 1
                p[ix["dst_uid"]] = hit
                p[ix["support"]] = str(sup)
                fo.write("\t".join(p) + "\n")
                n_sup += sup
        print(f"[syn_remap] {path}: kept {n_keep:,}/{n_in:,} supported={n_sup:,}", flush=True)


if __name__ == "__main__":
    main()
