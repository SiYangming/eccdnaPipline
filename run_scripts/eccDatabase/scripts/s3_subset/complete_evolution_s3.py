#!/usr/bin/env python3
"""Complete eccEvolution S3 auxiliary inputs so all downstream stages can be rerun.

Builds S3-filtered in/ecc_loci/{bed,tsv} and work/te_intersect/{gk}/hits.tsv.gz
from full outputs, and symlinks genome-wide inputs that are invariant to the S3
subset (chrom_sizes, te_age LTR calls, orthofinder, anno, te_intersect background
and RepeatMasker annotations).
"""
from __future__ import annotations

import argparse
import gzip
import os


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def symlink(src, dst):
    if os.path.lexists(dst):
        if os.path.islink(dst):
            return
        return
    os.symlink(src, dst)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--s3-root", required=True)
    ap.add_argument("--s3-loci", required=True)
    args = ap.parse_args()

    full, s3root = args.full_root, args.s3_root
    os.makedirs(os.path.join(s3root, "in", "ecc_loci"), exist_ok=True)
    os.makedirs(os.path.join(s3root, "work", "te_intersect"), exist_ok=True)
    for name in ("chrom_sizes", "te_age", "orthofinder", "anno", "genomes"):
        src = os.path.join(full, "work", name)
        if os.path.exists(src):
            symlink(src, os.path.join(s3root, "work", name))

    s3 = {}
    with gzip.open(args.s3_loci, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            s3.setdefault(p[ix["genome_key"]], set()).add(p[ix["uid"]])
    print(f"[evo_complete] S3 genome_keys={len(s3)} total={sum(len(v) for v in s3.values()):,}")

    for gk in sorted(s3):
        uids = s3[gk]
        # 1) ecc_loci bed
        fbed = os.path.join(full, "in", "ecc_loci", f"{gk}.bed")
        dbed = os.path.join(s3root, "in", "ecc_loci", f"{gk}.bed")
        if os.path.exists(fbed) and not os.path.exists(dbed):
            n = 0
            with open(fbed) as fi, open(dbed, "w") as fo:
                for line in fi:
                    p = line.rstrip("\n").split("\t")
                    if len(p) >= 4 and p[3] in uids:
                        fo.write(line)
                        n += 1
            print(f"[evo_complete] {gk} bed={n:,}")
        # 2) ecc_loci tsv
        ftsv = os.path.join(full, "in", "ecc_loci", f"{gk}.tsv")
        dtsv = os.path.join(s3root, "in", "ecc_loci", f"{gk}.tsv")
        if os.path.exists(ftsv) and not os.path.exists(dtsv):
            n = 0
            with open(ftsv) as fi, open(dtsv, "w") as fo:
                h = fi.readline().rstrip("\n").split("\t")
                ix = {c: i for i, c in enumerate(h)}
                iu = ix["uid"]
                fo.write("\t".join(h) + "\n")
                for line in fi:
                    p = line.rstrip("\n").split("\t")
                    if p[iu] in uids:
                        fo.write(line)
                        n += 1
            print(f"[evo_complete] {gk} tsv={n:,}")
        # 3) te_intersect (only for genome_keys with full hits)
        fdir = os.path.join(full, "work", "te_intersect", gk)
        fhits = os.path.join(fdir, "hits.tsv.gz")
        if not os.path.exists(fhits):
            continue
        ddir = os.path.join(s3root, "work", "te_intersect", gk)
        os.makedirs(ddir, exist_ok=True)
        bed = os.path.join(s3root, "in", "ecc_loci", f"{gk}.bed")
        # small/large split identical to 08_te_intersect.sh
        with open(bed) as fi, open(os.path.join(ddir, "small.bed"), "w") as fs, \
                open(os.path.join(ddir, "large.bed"), "w") as fl:
            for line in fi:
                p = line.rstrip("\n").split("\t")
                length = int(p[2]) - int(p[1])
                (fs if length <= 1000000 else fl).write(line)
        # reuse RM annotation and genome-wide shuffled background
        for name in ("rm.bed", "rm.bed.raw", "bg_hits.tsv.gz"):
            src = os.path.join(fdir, name)
            if os.path.exists(src):
                symlink(src, os.path.join(ddir, name))
        # filter per-locus hits to S3 uids (col4 = locus uid)
        dhits = os.path.join(ddir, "hits.tsv.gz")
        n = 0
        with gzip.open(fhits, "rt") as fi, gzip.open(dhits, "wt") as fo:
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 4 and p[3] in uids:
                    fo.write(line)
                    n += 1
        print(f"[evo_complete] {gk} te hits={n:,}")

    print("[evo_complete] done")


if __name__ == "__main__":
    main()
