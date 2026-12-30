#!/usr/bin/env python3
"""Sample an updated full-genome background and annotate it with HOMER.

Used to regenerate annotation-matched background for phastCons/GERP tracks with
the same 250k/600k HOMER background budget as the PhyloP annotation-matched run.
"""
from __future__ import annotations

import argparse
import gzip
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bg", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--genome-fa", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--homer", default="annotatePeaks.pl")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--chunks", type=int, default=8)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    print(f"[bg_homer] reading {args.bg}", flush=True)
    df = pd.read_csv(args.bg, sep="\t", dtype={"chrom": str, "strand": str})
    n = min(args.n, len(df))
    samp = df.sample(n=n, random_state=args.seed).reset_index(drop=True)
    samp_path = os.path.join(args.outdir, "bg_sample.tsv.gz")
    samp.to_csv(samp_path, sep="\t", index=False, compression="gzip")
    print(f"[bg_homer] sampled {n:,}/{len(df):,} -> {samp_path}", flush=True)

    samp["bg_id"] = [f"BG{i:08d}" for i in range(len(samp))]
    bed = pd.DataFrame({
        "chrom": samp["chrom"],
        "start": samp["start"].astype(int),
        "end": samp["end"].astype(int),
        "name": samp["bg_id"],
        "score": 0,
        "strand": samp["strand"].fillna("."),
    }).sort_values(["chrom", "start", "end"])
    bed_path = os.path.join(args.outdir, "bg.bed")
    bed.to_csv(bed_path, sep="\t", header=False, index=False)
    print(f"[bg_homer] wrote {bed_path} rows={len(bed):,}", flush=True)

    cdir = os.path.join(args.outdir, "chunks")
    os.makedirs(cdir, exist_ok=True)
    lines = bed.to_csv(sep="\t", header=False, index=False).splitlines(True)
    chunk_size = (len(lines) + args.chunks - 1) // args.chunks
    parts = []
    for i in range(args.chunks):
        seg = lines[i * chunk_size:(i + 1) * chunk_size]
        if not seg:
            continue
        b = os.path.join(cdir, f"part_{i:03d}.bed")
        h = os.path.join(cdir, f"part_{i:03d}.homer.txt")
        with open(b, "w") as fo:
            fo.writelines(seg)
        parts.append((b, h))

    def run_one(item):
        b, h = item
        cmd = [args.homer, b, args.genome_fa, "-gtf", args.gtf]
        with open(h, "w") as fo:
            subprocess.run(cmd, stdout=fo, stderr=subprocess.DEVNULL, check=True)
        return h

    print(f"[bg_homer] running HOMER on {len(parts)} chunks ...", flush=True)
    with ThreadPoolExecutor(max_workers=min(len(parts), 8)) as ex:
        outs = list(ex.map(run_one, parts))

    merged = os.path.join(args.outdir, "bg.homer.txt")
    with open(merged, "w") as fo:
        for j, h in enumerate(outs):
            with open(h) as fi:
                for k, line in enumerate(fi):
                    if j > 0 and k == 0:
                        continue
                    fo.write(line)
    n_lines = sum(1 for _ in open(merged))
    print(f"[bg_homer] merged {n_lines} lines -> {merged}", flush=True)


if __name__ == "__main__":
    main()
