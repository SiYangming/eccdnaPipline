#!/usr/bin/env python3
"""Build S3-subset merged/annotated tables from the eight-engine merge.

The confidence-tier table and the merged annotated table are row-aligned
(same order and same first six key columns). This script streams both and
writes S3-only tables plus an S3 uid map for downstream filtering.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
from collections import Counter


def open_in(p):
    return gzip.open(p, "rt")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tiers", required=True)
    ap.add_argument("--annotated", required=True)
    ap.add_argument("--refmap", required=True)
    ap.add_argument("--out-db", required=True)
    ap.add_argument("--out-anno", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_db, exist_ok=True)
    os.makedirs(args.out_anno, exist_ok=True)

    # map (species, haplotype) -> genome_key
    sp_map = {}
    with open(args.refmap, newline="") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            key = (p[ix["species"]].strip(), p[ix["haplotype"]].strip())
            sp_map[key] = p[ix["genome_key"]].strip()

    merged_out = os.path.join(args.out_db, "eccDNA_all_engines_dedup_S3.tsv.gz")
    loci_out = os.path.join(args.out_db, "S3_loci_with_uid.tsv.gz")
    anno_out = os.path.join(args.out_anno, "eccDNA_all_engines_dedup_annotated_S3.tsv.gz")
    cnt = Counter()
    total = 0
    s3_total = 0

    with open_in(args.tiers) as ft, open_in(args.annotated) as fa, \
            gzip.open(merged_out, "wt") as fm, gzip.open(loci_out, "wt") as fl, \
            gzip.open(anno_out, "wt") as fo:
        ht = ft.readline().rstrip("\n").split("\t")
        ha = fa.readline().rstrip("\n").split("\t")
        it = {c: i for i, c in enumerate(ht)}
        ia = {c: i for i, c in enumerate(ha)}
        if ht[:6] != ha[:6]:
            raise SystemExit(f"key column mismatch: {ht[:6]} vs {ha[:6]}")
        # merged table columns are the first 19 columns of annotated table
        fm.write("\t".join(ha[:19]) + "\n")
        fo.write("\t".join(ha) + "\n")
        fl.write("genome_key\tuid\tspecies\thaplotype\tchrom\tstart\tend\tstrand\tS1\tS2\tS3\n")

        is3 = it["S3"]
        for line_t, line_a in zip(ft, fa):
            total += 1
            t = line_t.rstrip("\n").split("\t")
            a = line_a.rstrip("\n").split("\t")
            if t[:6] != a[:6]:
                raise SystemExit(f"row {total}: key order mismatch {t[:6]} vs {a[:6]}")
            if t[is3] != "1":
                continue
            s3_total += 1
            species, hap, chrom, start, end, strand = t[:6]
            gkey = sp_map.get((species, hap))
            if gkey is None:
                raise SystemExit(f"row {total}: no genome_key for {species}/{hap}")
            uid = hashlib.md5(f"{chrom}:{start}-{end}:{strand}".encode()).hexdigest()[:16]
            fm.write("\t".join(a[:19]) + "\n")
            fo.write(line_a)
            fl.write("\t".join([gkey, uid, species, hap, chrom, start, end, strand,
                                t[it["S1"]], t[it["S2"]], t[is3]]) + "\n")
            cnt[gkey] += 1

    with open(os.path.join(args.out_db, "S3_species_counts.tsv"), "w") as fh:
        fh.write("genome_key\tn_S3\n")
        for k in sorted(cnt):
            fh.write(f"{k}\t{cnt[k]}\n")
        fh.write(f"TOTAL\t{s3_total}\n")
    print(f"[s3] total={total:,} S3={s3_total:,} genome_keys={len(cnt)}")
    print(f"[s3] wrote {merged_out}")
    print(f"[s3] wrote {anno_out}")
    print(f"[s3] wrote {loci_out}")


if __name__ == "__main__":
    main()
