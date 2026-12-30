#!/usr/bin/env python3
"""Rebuild S1-S4 confidence sets on the current 8-engine merged dedup table.

Definitions (nested S1 ⊆ S2 ⊆ S3, S4 = complement of S3):
  strong_support   : at least one supporting engine has support_max >= 5
                     (same read-support threshold recovered from old high_read_support)
  n_strong_engines : number of distinct engines with support_max >= 5 at the locus
  long_supported   : read_class contains "long" (long-only or long;short)
  S2 : n_engines >= 2 AND n_strong_engines >= 2
  S1 : S2 AND (n_engines >= 3 OR long_supported)          # strict core
  S3 : n_engines >= 2 OR n_samples >= 2 OR long_supported OR strong_support
  S4 : NOT S3

Outputs under out/merged/:
  eccDNA_confidence_sets_by_species.tsv
  eccDNA_confidence_sets_by_chromosome.tsv
  eccDNA_all_engines_dedup_confidence_tiers.tsv.gz
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import sys
from collections import defaultdict

SUPPORT_THRESHOLD = 5


def resolve_key(species: str, hap: str) -> str:
    hap = (hap or "NA").strip()
    if species == "Tragopogon porrifolius":
        return f"Tragopogon_porrifolius_{hap}" if hap in ("hap1", "hap2") else "Tragopogon_porrifolius_NA"
    if species == "Amaranthus palmeri":
        return f"Amaranthus_palmeri_{hap}" if hap in ("hap1", "hap2") else "Amaranthus_palmeri_NA"
    return species.replace(" ", "_")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.environ.get("ECCDATABASE_ROOT", "/home/siyangming/PlanteccDNADB/eccDatabase"))
    ap.add_argument("--dedup-dir", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--support-threshold", type=int, default=SUPPORT_THRESHOLD)
    ap.add_argument("--merged", default=None, help="merged table to tier (default dedup_dir/eccDNA_all_engines_dedup.tsv.gz)")
    ap.add_argument("--strand-mode", choices=["strict", "compat"], default="strict",
                    help="strict: strand exact in key; compat: '.' wildcard joins +/- loci")
    args = ap.parse_args()
    root = args.root
    dedup_dir = args.dedup_dir or os.path.join(root, "out", "dedup_cross_sample")
    out_dir = args.out_dir or os.path.join(root, "out", "merged")
    os.makedirs(out_dir, exist_ok=True)
    merged_path = args.merged or os.path.join(dedup_dir, "eccDNA_all_engines_dedup.tsv.gz")
    engine_files = sorted(
        os.path.join(dedup_dir, f) for f in os.listdir(dedup_dir)
        if f.endswith(".cross_sample_dedup.tsv.gz")
    )
    print(f"[conf] merged={merged_path} engines={len(engine_files)} mode={args.strand_mode}", flush=True)

    # Pass 0 (compat only): strand presence mask per 5-key from the 8 engine tables
    strand_mask: dict[tuple, int] = {}
    if args.strand_mode == "compat":
        for ef in engine_files:
            with gzip.open(ef, "rt") as fh:
                h = fh.readline().rstrip("\n").split("\t")
                ix = {c: i for i, c in enumerate(h)}
                if "strand" not in ix:
                    continue
                isp, iha, ich, ist, ien, isd = (ix["species"], ix["haplotype"], ix["chrom"],
                                                ix["start"], ix["end"], ix["strand"])
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < len(h):
                        continue
                    s = p[isd]
                    if s == "+" or s == "-":
                        k5 = (p[isp], p[iha], p[ich], p[ist], p[ien])
                        strand_mask[k5] = strand_mask.get(k5, 0) | (1 if s == "+" else 2)
        print(f"[conf] compat strand_mask keys={len(strand_mask):,}", flush=True)

    # Pass 1: support_max and per-engine strong support from the 8 engine dedup tables
    max_support: dict[tuple, int] = {}
    strong_count: dict[tuple, int] = defaultdict(int)
    for ef in engine_files:
        eng_rows = 0
        strong_keys = set()
        with gzip.open(ef, "rt") as fh:
            h = fh.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(h)}
            required = ["species", "haplotype", "chrom", "start", "end", "strand", "support_max"]
            if any(c not in ix for c in required):
                print(f"[conf] skip {os.path.basename(ef)}: missing columns", flush=True)
                continue
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < len(h):
                    continue
                k5 = (p[ix["species"]], p[ix["haplotype"]], p[ix["chrom"]], p[ix["start"]], p[ix["end"]])
                s = p[ix["strand"]]
                if args.strand_mode == "compat" and s == ".":
                    m = strand_mask.get(k5, 0)
                    if m == 3:
                        keys = (k5 + ("+",), k5 + ("-",))
                    elif m == 1:
                        keys = (k5 + ("+",),)
                    elif m == 2:
                        keys = (k5 + ("-",),)
                    else:
                        keys = (k5 + (".",),)
                else:
                    keys = (k5 + (s,),)
                try:
                    sup = int(float(p[ix["support_max"]] or 0))
                except ValueError:
                    sup = 0
                eng_rows += 1
                for key in keys:
                    if sup > max_support.get(key, 0):
                        max_support[key] = sup
                    if sup >= args.support_threshold:
                        strong_keys.add(key)
        for key in strong_keys:
            strong_count[key] += 1
        print(f"[conf] engine {os.path.basename(ef)}: rows={eng_rows:,} strong_keys={len(strong_keys):,}", flush=True)
        del strong_keys

    # Pass 2: stream merged table and assign tiers
    by_key = defaultdict(lambda: {"total": 0, "S1": 0, "S2": 0, "S3": 0, "S4": 0})
    by_chrom = defaultdict(lambda: {"total": 0, "S1": 0, "S2": 0, "S3": 0, "S4": 0})
    tier_path = os.path.join(out_dir, "eccDNA_all_engines_dedup_confidence_tiers.tsv.gz")
    tot = {"total": 0, "S1": 0, "S2": 0, "S3": 0, "S4": 0}
    matched_support = 0
    with gzip.open(merged_path, "rt") as fh, gzip.open(tier_path, "wt", compresslevel=3) as fo:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(h)}
        fo.write("species\thaplotype\tchrom\tstart\tend\tstrand\tn_engines\tn_samples\tread_class\t"
                 "max_support\tn_strong_engines\tstrong_support\tlong_supported\tS1\tS2\tS3\tconfidence_tier\n")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(h):
                continue
            species, hap, chrom, start, end = p[ix["species"]], p[ix["haplotype"]], p[ix["chrom"]], p[ix["start"]], p[ix["end"]]
            strand = p[ix["strand"]]
            key = (species, hap, chrom, start, end, strand)
            try:
                ne = int(float(p[ix["n_engines"]] or 0))
            except ValueError:
                ne = 0
            try:
                ns = int(float(p[ix["n_samples"]] or 0))
            except ValueError:
                ns = 0
            rc = p[ix["read_class"]].strip()
            long_sup = "long" in rc
            sup = max_support.get(key, 0)
            nstrong = strong_count.get(key, 0)
            strong_sup = sup >= args.support_threshold
            if sup > 0:
                matched_support += 1
            s2 = (ne >= 2 and nstrong >= 2)
            s1 = (s2 and (ne >= 3 or long_sup))
            s3 = (ne >= 2 or ns >= 2 or long_sup or strong_sup)
            s4 = not s3
            tier = "S1" if s1 else ("S2" if s2 else ("S3" if s3 else "S4"))
            gkey = resolve_key(species, hap)
            for d in (by_key[gkey], by_chrom[(gkey, chrom)]):
                d["total"] += 1
                d["S1"] += int(s1); d["S2"] += int(s2); d["S3"] += int(s3); d["S4"] += int(s4)
            tot["total"] += 1
            tot["S1"] += int(s1); tot["S2"] += int(s2); tot["S3"] += int(s3); tot["S4"] += int(s4)
            fo.write("\t".join([
                species, hap, chrom, start, end, strand, str(ne), str(ns), rc,
                str(sup), str(nstrong), "1" if strong_sup else "0", "1" if long_sup else "0",
                "1" if s1 else "0", "1" if s2 else "0", "1" if s3 else "0", tier,
            ]) + "\n")

    def pct(a, b):
        return f"{(100.0 * a / b) if b else 0.0:.6f}"

    with open(os.path.join(out_dir, "eccDNA_confidence_sets_by_species.tsv"), "w") as fo:
        fo.write("genome_key\tspecies\thaplotype\ttotal_loci\tS1_n\tS1_pct_of_species\tS1_pct_of_global_set\t"
                 "S2_n\tS2_pct_of_species\tS2_pct_of_global_set\tS3_n\tS3_pct_of_species\tS3_pct_of_global_set\t"
                 "S4_n\tS4_pct_of_species\tS4_pct_of_global_set\n")
        for gkey in sorted(by_key):
            d = by_key[gkey]
            # derive species/hap from the gkey itself via first row not stored; use mapping
            if gkey.endswith("_hap1") or gkey.endswith("_hap2"):
                sp = gkey.rsplit("_", 1)[0].replace("_", " "); hap = gkey.rsplit("_", 1)[1]
            else:
                sp = gkey.replace("_", " "); hap = "NA"
            fo.write("\t".join([
                gkey, sp, hap, str(d["total"]),
                str(d["S1"]), pct(d["S1"], d["total"]), pct(d["S1"], tot["S1"]),
                str(d["S2"]), pct(d["S2"], d["total"]), pct(d["S2"], tot["S2"]),
                str(d["S3"]), pct(d["S3"], d["total"]), pct(d["S3"], tot["S3"]),
                str(d["S4"]), pct(d["S4"], d["total"]), pct(d["S4"], tot["S4"]),
            ]) + "\n")
    with open(os.path.join(out_dir, "eccDNA_confidence_sets_by_chromosome.tsv"), "w") as fo:
        fo.write("genome_key\tspecies\thaplotype\tchrom\ttotal_loci\tS1_n\tS1_pct_of_chrom\tS1_pct_of_species_set\tS1_pct_of_global_set\t"
                 "S2_n\tS2_pct_of_chrom\tS2_pct_of_species_set\tS2_pct_of_global_set\t"
                 "S3_n\tS3_pct_of_chrom\tS3_pct_of_species_set\tS3_pct_of_global_set\t"
                 "S4_n\tS4_pct_of_chrom\tS4_pct_of_species_set\tS4_pct_of_global_set\n")
        for (gkey, chrom) in sorted(by_chrom):
            d = by_chrom[(gkey, chrom)]
            if gkey.endswith("_hap1") or gkey.endswith("_hap2"):
                sp = gkey.rsplit("_", 1)[0].replace("_", " "); hap = gkey.rsplit("_", 1)[1]
            else:
                sp = gkey.replace("_", " "); hap = "NA"
            sp_tot = by_key[gkey]["total"]
            row = [gkey, sp, hap, chrom, str(d["total"])]
            for t in ("S1", "S2", "S3", "S4"):
                row += [str(d[t]), pct(d[t], d["total"]), pct(d[t], sp_tot), pct(d[t], tot[t])]
            fo.write("\t".join(row) + "\n")

    print(f"[conf] total={tot['total']:,} S1={tot['S1']:,} S2={tot['S2']:,} S3={tot['S3']:,} S4={tot['S4']:,} "
          f"matched_support={matched_support:,}", flush=True)
    print(f"[conf] wrote {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
