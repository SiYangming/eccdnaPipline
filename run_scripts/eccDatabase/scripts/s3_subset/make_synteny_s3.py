#!/usr/bin/env python3
"""Filter eccEvolution synteny edge tables to S3 loci (both endpoints S3)."""
from __future__ import annotations

import argparse
import glob
import gzip
import os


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
    outdir = os.path.join(args.s3_root, "out", "synteny")
    os.makedirs(outdir, exist_ok=True)
    src_dir = os.path.join(args.full_root, "out", "synteny")
    for path in sorted(glob.glob(os.path.join(src_dir, "*_to_*.tsv.gz"))):
        base = os.path.basename(path)
        src, dst = base[:-len(".tsv.gz")].split("_to_", 1)
        us = s3.get(src, set())
        ud = s3.get(dst, set())
        outp = os.path.join(outdir, base)
        n = 0; keep = 0
        with gzip.open(path, "rt") as fi, gzip.open(outp, "wt") as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            fo.write("\t".join(h) + "\n")
            iu_s, iu_d = ix["src_uid"], ix["dst_uid"]
            for line in fi:
                n += 1
                p = line.rstrip("\n").split("\t")
                if p[iu_s] in us and p[iu_d] in ud:
                    fo.write(line)
                    keep += 1
        print(f"[syn_s3] {base}: kept {keep:,}/{n:,}", flush=True)


if __name__ == "__main__":
    main()
