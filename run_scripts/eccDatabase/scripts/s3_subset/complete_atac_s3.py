#!/usr/bin/env python3
"""Build complete S3-filtered eccATAC inputs/working files from full outputs.

Creates S3 ecc_beds, ecc_breakpoints (+_meta), annotated table, segments,
signals, overlap tables; leaves genome-wide inputs (bigWigs, peaks, fasta,
chrom sizes) symlinked to full. Then stages 04/05/06/07/09/10/11/12/14/16/13/15
can be rerun with ECCATAC_ROOT=eccATAC_S3.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import subprocess

TARGETS = ["Arabidopsis_thaliana", "Solanum_lycopersicum",
           "Triticum_aestivum", "Oryza_sativa"]
META_RANK = {"single_source": 0, "multi_copy": 1, "multi_source": 2}
RANK_NAME = {0: "single_source", 1: "multi_copy", 2: "multi_source"}


def symlink(src, dst):
    if os.path.lexists(dst):
        return
    os.symlink(src, dst)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full-root", required=True)
    ap.add_argument("--s3-root", required=True)
    ap.add_argument("--s3-loci", required=True)
    args = ap.parse_args()
    full, s3root = args.full_root, args.s3_root

    s3 = {k: set() for k in TARGETS}
    with gzip.open(args.s3_loci, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            gk = p[ix["genome_key"]]
            if gk in s3:
                s3[gk].add(p[ix["uid"]])
    print(f"[atac_complete] S3 uids: " + ", ".join(f"{k}={len(v):,}" for k, v in s3.items()), flush=True)

    # replace in symlink with a real S3 input tree
    in_path = os.path.join(s3root, "in")
    if os.path.islink(in_path):
        os.unlink(in_path)
    for d in ("in/ecc_beds", "in/ecc_breakpoints/_meta", "in/annotated",
              "work/breakpoints", "work/windows", "work/points", "work/overlap",
              "work/subsample", "work/perm", "work/homer", "work/signals",
              "work/segments", "work/logs", "work/refs"):
        os.makedirs(os.path.join(s3root, d), exist_ok=True)
    # genome-wide invariant symlinks
    for name in ("atac",):
        src = os.path.join(full, "in", name)
        if os.path.exists(src):
            symlink(src, os.path.join(s3root, "in", name))
    for name in ("refs",):
        src = os.path.join(full, "work", name)
        if os.path.exists(src):
            dst = os.path.join(s3root, "work", name)
            if os.path.islink(dst):
                os.unlink(dst)
            if not os.path.exists(dst):
                symlink(src, dst)

    for gk in TARGETS:
        uids = s3[gk]
        # 1) ecc_beds (nuclear BED6 in full order)
        fbed = os.path.join(full, "in", "ecc_beds", f"{gk}.bed")
        dbed = os.path.join(s3root, "in", "ecc_beds", f"{gk}.bed")
        n = 0
        with open(fbed) as fi, open(dbed, "w") as fo:
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 4 and p[3] in uids:
                    fo.write(line)
                    n += 1
        print(f"[atac_complete] {gk} ecc_bed={n:,}", flush=True)

        # 2) meta filtered
        fmeta = os.path.join(full, "in", "ecc_breakpoints", "_meta", f"{gk}.tsv.gz")
        dmeta = os.path.join(s3root, "in", "ecc_breakpoints", "_meta", f"{gk}.tsv.gz")
        uid_rank = {}
        with gzip.open(fmeta, "rt") as fi, gzip.open(dmeta, "wt") as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            iu = ix["uid"]
            fo.write("\t".join(h) + "\n")
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if p[iu] in uids:
                    fo.write(line)
                    uid_rank[p[iu]] = META_RANK.get(p[ix["ecc_class"]], 0)

        # 3) rebuild breakpoints from S3 bed (same algorithm as 00_stage_from_merged.py)
        bp_raw = os.path.join(s3root, "work", f"{gk}.bp.raw")
        with open(bp_raw, "w") as bo, open(dbed) as fb:
            for line in fb:
                p = line.rstrip("\n").split("\t")
                chrom, start, end, uid = p[0], int(p[1]), int(p[2]), p[3]
                bo.write(f"{chrom}\t{start}\t{uid}\n")
                if end - 1 != start:
                    bo.write(f"{chrom}\t{end - 1}\t{uid}\n")
        bp_sorted = bp_raw + ".sorted"
        subprocess.check_call(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-o", bp_sorted, bp_raw])
        os.unlink(bp_raw)
        nbp = 0
        bp_ids = set()
        with open(bp_sorted) as fi, open(os.path.join(s3root, "in", "ecc_breakpoints", f"{gk}.bed"), "w") as fo:
            cur = None
            score = None
            cnt = 0

            def emit_bp():
                bp_id = hashlib.md5(f"{cur[0]}:{cur[1]}".encode()).hexdigest()[:16]
                fo.write(f"{cur[0]}\t{cur[1]}\t{cur[1]+1}\t{bp_id}\t0\t.\t{cnt}\t{RANK_NAME[score]}\n")
                bp_ids.add(bp_id)

            for line in fi:
                chrom, pos, uid = line.rstrip("\n").split("\t")
                pos = int(pos)
                r = uid_rank.get(uid, 0)
                if cur is None:
                    cur = (chrom, pos); score = r; cnt = 1; continue
                if chrom == cur[0] and pos == cur[1]:
                    cnt += 1
                    if r > score:
                        score = r
                else:
                    emit_bp(); nbp += 1
                    cur = (chrom, pos); score = r; cnt = 1
            if cur is not None:
                emit_bp(); nbp += 1
        os.unlink(bp_sorted)
        print(f"[atac_complete] {gk} breakpoints={nbp:,}", flush=True)

        # 4) segments filtered
        fseg = os.path.join(full, "work", "segments", f"{gk}.tsv")
        dseg = os.path.join(s3root, "work", "segments", f"{gk}.tsv")
        n = 0
        with open(fseg) as fi, open(dseg, "w") as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            iu = ix["uid"]
            fo.write("\t".join(h) + "\n")
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if p[iu] in uids:
                    fo.write(line)
                    n += 1
        print(f"[atac_complete] {gk} segments={n:,}", flush=True)

        # 5) annotated filtered
        fann = os.path.join(full, "in", "annotated", f"{gk}_annotated.tsv.gz")
        dann = os.path.join(s3root, "in", "annotated", f"{gk}_annotated.tsv.gz")
        n = 0
        with gzip.open(fann, "rt") as fi, gzip.open(dann, "wt", compresslevel=3) as fo:
            h = fi.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            iu = ix["uid"]
            fo.write("\t".join(h) + "\n")
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if p[iu] in uids:
                    fo.write(line)
                    n += 1
        print(f"[atac_complete] {gk} annotated={n:,}", flush=True)

        # 6) signals filtered (locus + breakpoint NDR)
        fsig = os.path.join(full, "work", "signals", f"{gk}_loci.tsv")
        dsig = os.path.join(s3root, "work", "signals", f"{gk}_loci.tsv")
        n = 0
        with open(fsig) as fi, open(dsig, "w") as fo:
            h = fi.readline()
            fo.write(h)
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if p[0] in uids:
                    fo.write(line)
                    n += 1
        fndr = os.path.join(full, "work", "signals", f"{gk}_bp_ndr.tsv")
        dndr = os.path.join(s3root, "work", "signals", f"{gk}_bp_ndr.tsv")
        nn = 0
        if os.path.exists(fndr):
            with open(fndr) as fi, open(dndr, "w") as fo:
                fo.write(fi.readline())
                for line in fi:
                    p = line.rstrip("\n").split("\t")
                    if p[0] in bp_ids:
                        fo.write(line)
                        nn += 1
        print(f"[atac_complete] {gk} signals={n:,} bp_ndr={nn:,}", flush=True)

        # 7) overlap per-locus tables filtered
        for name in (f"{gk}_loci.tsv", f"{gk}_samples_open.tsv"):
            src = os.path.join(full, "work", "overlap", name)
            dst = os.path.join(s3root, "work", "overlap", name)
            if not os.path.exists(src):
                continue
            n = 0
            with open(src) as fi, open(dst, "w") as fo:
                h = fi.readline().rstrip("\n").split("\t")
                ix = {c: i for i, c in enumerate(h)}
                iu = ix["uid"]
                fo.write("\t".join(h) + "\n")
                for line in fi:
                    p = line.rstrip("\n").split("\t")
                    if p[iu] in uids:
                        fo.write(line)
                        n += 1
            print(f"[atac_complete] {gk} {name}={n:,}", flush=True)

    print("[atac_complete] done", flush=True)


if __name__ == "__main__":
    main()
