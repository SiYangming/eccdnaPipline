#!/usr/bin/env python3
"""Fast chromosome-preserving background sampler (replacement for bedtools shuffle -chrom)."""
import argparse
import sys
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True)
    ap.add_argument("--sizes", required=True)
    ap.add_argument("--frac", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--min-n", type=int, default=1)
    a = ap.parse_args()
    chroms = []
    lengths = []
    with open(a.sizes) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 2:
                try:
                    L = int(p[1])
                except ValueError:
                    continue
                if L > 0:
                    chroms.append(p[0]); lengths.append(L)
    if not chroms:
        sys.exit("empty sizes")
    lengths = np.asarray(lengths, dtype=np.int64)
    cum = np.cumsum(lengths)
    total = int(cum[-1])
    rows = []
    with open(a.bed) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            rows.append(p)
    n = len(rows)
    m = max(a.min_n, int(n * a.frac))
    rng = np.random.default_rng(a.seed)
    idx = rng.choice(n, size=min(m, n), replace=False)
    for i in idx:
        chrom, start, end, uid = rows[i][0], int(rows[i][1]), int(rows[i][2]), rows[i][3]
        L = end - start
        for _ in range(100):
            j = int(rng.integers(0, total))
            ci = int(np.searchsorted(cum, j, side="right"))
            if ci >= len(chroms):
                ci = len(chroms) - 1
            size = int(lengths[ci])
            if L <= size:
                pos = int(rng.integers(0, size - L + 1))
                sys.stdout.write(f"{chroms[ci]}\t{pos}\t{pos+L}\t{uid}\t0\t.\n")
                break


if __name__ == "__main__":
    main()
