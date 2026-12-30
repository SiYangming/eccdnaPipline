#!/usr/bin/env python3
"""Run HOMER annotatePeaks.pl on chunked BED with raw63 GTF and merge output."""
from __future__ import annotations

import argparse
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genome-fa", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--homer", default="annotatePeaks.pl")
    ap.add_argument("--chunks", type=int, default=16)
    ap.add_argument("--strip-prefix", default="")
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()

    os.makedirs(args.workdir, exist_ok=True)
    with open(args.bed) as fh:
        lines = fh.readlines()
    cs = (len(lines) + args.chunks - 1) // args.chunks
    parts = []
    for i in range(args.chunks):
        seg = lines[i * cs:(i + 1) * cs]
        if not seg:
            continue
        b = os.path.join(args.workdir, f"chunk_{i:03d}.bed")
        h = os.path.join(args.workdir, f"chunk_{i:03d}.homer.txt")
        with open(b, "w") as fo:
            fo.writelines(seg)
        parts.append((b, h))

    def run_one(item):
        b, h = item
        cmd = [args.homer, b, args.genome_fa, "-gtf", args.gtf]
        with open(h, "w") as fo:
            subprocess.run(cmd, stdout=fo, stderr=subprocess.DEVNULL, check=True)
        return h

    print(f"[raw63] {args.bed}: {len(lines):,} rows, {len(parts)} chunks", flush=True)
    with ThreadPoolExecutor(max_workers=min(len(parts), 32)) as ex:
        outs = list(ex.map(run_one, parts))

    total = 0
    with open(args.out, "w") as fo:
        for j, h in enumerate(outs):
            with open(h) as fi:
                for k, line in enumerate(fi):
                    if j > 0 and k == 0:
                        continue
                    if k > 0 and args.strip_prefix:
                        # HOMER PeakID is first column
                        rest = line.split("\t", 1)
                        if len(rest) == 2:
                            pid = rest[0]
                            if pid.startswith(args.strip_prefix):
                                line = pid[len(args.strip_prefix):] + "\t" + rest[1]
                    fo.write(line)
                    if k > 0:
                        total += 1
    print(f"[raw63] merged rows={total:,} -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
