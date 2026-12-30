#!/usr/bin/env python3
"""Stage eccATAC 4-species inputs from eccAnnotation merged annotated tables.

Outputs under ECCATAC_ROOT:
  in/ecc_beds/{gkey}.bed                       BED6 (nuclear loci)
  work/segments/{gkey}.tsv                     old-style 14 identity cols (all loci)
  in/annotated/{gkey}_annotated.tsv.gz         old-style identity + annotation cols (row-aligned)
  in/ecc_breakpoints/_meta/{gkey}.tsv.gz       uid,ecc_class,n_segments,contig_count,copy_number,engines,source_types
  in/ecc_breakpoints/{gkey}.bed                8-col dedup 1-bp breakpoints
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import subprocess
import sys
from collections import defaultdict

TARGET_KEYS = {"Arabidopsis_thaliana", "Oryza_sativa", "Solanum_lycopersicum", "Triticum_aestivum"}
MERGED = os.environ.get(
    "ECC_MERGED_ANNOT",
    "/home/siyangming/PlanteccDNADB/eccAnnotation/out/eccDNA_all_engines_dedup_annotated.tsv.gz")
MULTI = os.environ.get(
    "ECC_MULTI_ANNOT",
    "/home/siyangming/PlanteccDNADB/eccAnnotation/out/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz")
REFMAP = "/home/siyangming/PlanteccDNADB/eccAnnotation/config/reference_map.tsv"

OLD_ANNO_COLS = [
    "Annotation", "Detailed Annotation", "Distance to TSS", "Nearest PromoterID",
    "Gene Name", "Gene Alias", "Gene Description", "Gene Type",
    "repeat_hit", "anno_status", "repeat_classes", "n_repeat_classes",
]
SEG_COLS = [
    "genome_key", "engine", "sample", "haplotype", "parent_id", "segment_index",
    "n_segments", "chrom", "start", "end", "strand", "source_type", "uid", "status",
]
META_RANK = {"single_source": 0, "multi_copy": 1, "multi_source": 2}
RANK_NAME = {0: "single_source", 1: "multi_copy", 2: "multi_source"}


def resolve_key(species, hap):
    hap = (hap or "NA").strip()
    if species == "Tragopogon porrifolius":
        return f"Tragopogon_porrifolius_{hap}" if hap in ("hap1", "hap2") else None
    if species == "Amaranthus palmeri":
        return f"Amaranthus_palmeri_{hap}" if hap in ("hap1", "hap2") else "Amaranthus_palmeri_hap1"
    return species.replace(" ", "_")


def uid_of(chrom, start, end, strand):
    return hashlib.md5(f"{chrom}:{start}-{end}:{strand}".encode()).hexdigest()[:16]


def clean(v):
    v = "" if v is None else str(v).strip()
    return v if v else "NA"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.environ.get("ECCATAC_ROOT", "/home/siyangming/PlanteccDNADB/eccATAC"))
    ap.add_argument("--merged", default=MERGED)
    ap.add_argument("--multi", default=MULTI)
    ap.add_argument("--refmap", default=REFMAP)
    args = ap.parse_args()
    root = args.root
    for d in ("in/ecc_beds", "in/annotated", "in/ecc_breakpoints/_meta", "work/segments", "work/ecc_tmp"):
        os.makedirs(os.path.join(root, d), exist_ok=True)

    organelle = defaultdict(set)
    with open(args.refmap) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            row = dict(zip(h, line.rstrip("\n").split("\t")))
            if row["genome_key"] in TARGET_KEYS:
                organelle[row["genome_key"]] = {x.strip() for x in (row.get("organelle_chroms") or "").split(",") if x.strip()}

    bed_tmp = {k: open(os.path.join(root, "work/ecc_tmp", f"{k}.bed.raw"), "w") for k in TARGET_KEYS}
    seg_tmp = {k: open(os.path.join(root, "work/ecc_tmp", f"{k}.seg.raw"), "w") for k in TARGET_KEYS}
    ann_tmp = {k: open(os.path.join(root, "work/ecc_tmp", f"{k}.ann.raw"), "w") for k in TARGET_KEYS}
    meta_tmp = {k: open(os.path.join(root, "work/ecc_tmp", f"{k}.meta.raw"), "w") for k in TARGET_KEYS}
    for k in TARGET_KEYS:
        seg_tmp[k].write("\t".join(SEG_COLS) + "\n")
        ann_tmp[k].write("\t".join(SEG_COLS + OLD_ANNO_COLS) + "\n")
        meta_tmp[k].write("uid\tecc_class\tn_segments\tcontig_count\tcopy_number\tengines\tsource_types\n")
    counts = defaultdict(int)

    def emit(gkey, uid, chrom, start, end, strand, nseg, source_type, engine, sample, hap, status,
             ann_vals, cls):
        if gkey not in TARGET_KEYS:
            return
        is_org = status == "organelle" or chrom in organelle.get(gkey, set())
        st = "organelle" if is_org else "ok"
        seg_row = [gkey, engine, sample, hap, uid, "1", str(nseg), chrom, str(start), str(end),
                   strand, source_type, uid, st]
        seg_tmp[gkey].write("\t".join(seg_row) + "\n")
        ann_tmp[gkey].write("\t".join(seg_row + ann_vals) + "\n")
        meta_tmp[gkey].write("\t".join([uid, cls, str(nseg), "NA", "NA", engine, source_type]) + "\n")
        if not is_org:
            bed_tmp[gkey].write(f"{chrom}\t{start}\t{end}\t{uid}\t0\t{strand}\n")
            counts[gkey] += 1

    # dedup annotated
    with gzip.open(args.merged, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            species = clean(f[ix["species"]])
            hap = clean(f[ix["haplotype"]])
            gkey = resolve_key(species, hap)
            if gkey not in TARGET_KEYS:
                continue
            chrom = f[ix["chrom"]].strip()
            try:
                start = int(float(f[ix["start"]]))
                end = int(float(f[ix["end"]]))
            except ValueError:
                continue
            if end <= start:
                continue
            strand = f[ix["strand"]].strip()
            if strand not in ("+", "-"):
                strand = "."
            uid = uid_of(chrom, start, end, strand)
            engines = f[ix["engines"]].strip()
            n_engines = int(float(f[ix["n_engines"]] or "1"))
            engine = engines if n_engines <= 1 else "multi_engine"
            source_type = engines if n_engines <= 1 else "multi_engine"
            sample = (f[ix["samples"]].split(";")[0] if f[ix["samples"]].strip() else "merged")
            cls = "multi_source" if n_engines >= 2 else "single_source"
            ann_vals = [clean(f[ix.get(c, 0)]) if c in ix else "NA" for c in OLD_ANNO_COLS]
            # organelle source flag in new table
            if f[ix.get("annotation_source", 0)] == "organelle":
                st = "organelle"
            else:
                st = "ok"
            emit(gkey, uid, chrom, start, end, strand, 1, source_type, engine, sample, hap, st, ann_vals, cls)

    # multiseg annotated
    if os.path.exists(args.multi):
        with gzip.open(args.multi, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(header)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < len(header):
                    f += [""] * (len(header) - len(f))
                species = clean(f[ix["species"]])
                hap = clean(f[ix["haplotype"]])
                gkey = resolve_key(species, hap)
                if gkey not in TARGET_KEYS:
                    continue
                chrom = f[ix["chrom"]].strip()
                try:
                    start = int(float(f[ix["start"]]))
                    end = int(float(f[ix["end"]]))
                except ValueError:
                    continue
                if end <= start:
                    continue
                strand = f[ix["strand"]].strip()
                if strand not in ("+", "-"):
                    strand = "."
                uid = f[ix["segment_uid"]].strip() or uid_of(chrom, start, end, strand)
                nseg = int(float(f[ix["n_segments"]] or "1"))
                engine = f[ix["engine"]].strip()
                sample = f[ix["sample"]].strip()
                source_type = f[ix["event_type"]].strip() or "multi_segment"
                cls = "multi_copy" if f[ix["event_class"]].strip() == "multi_segment_same_chr" else "multi_source"
                st = "organelle" if f[ix.get("annotation_source", 0)] == "organelle" else "ok"
                ann_vals = [clean(f[ix.get(c, 0)]) if c in ix else "NA" for c in OLD_ANNO_COLS]
                emit(gkey, uid, chrom, start, end, strand, nseg, source_type, engine, sample, hap, st, ann_vals, cls)

    for fh in list(bed_tmp.values()) + list(seg_tmp.values()) + list(ann_tmp.values()) + list(meta_tmp.values()):
        fh.close()

    env = dict(os.environ)
    env["LC_ALL"] = "C"
    for k in sorted(TARGET_KEYS):
        bed_raw = os.path.join(root, "work/ecc_tmp", f"{k}.bed.raw")
        seg_raw = os.path.join(root, "work/ecc_tmp", f"{k}.seg.raw")
        ann_raw = os.path.join(root, "work/ecc_tmp", f"{k}.ann.raw")
        meta_raw = os.path.join(root, "work/ecc_tmp", f"{k}.meta.raw")
        bed_out = os.path.join(root, "in/ecc_beds", f"{k}.bed")
        with open(bed_out, "w") as fo:
            subprocess.check_call(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-k3,3n", bed_raw], stdout=fo, env=env)
        os.replace(seg_raw, os.path.join(root, "work/segments", f"{k}.tsv"))
        with gzip.open(os.path.join(root, "in/annotated", f"{k}_annotated.tsv.gz"), "wt", compresslevel=3) as fo, open(ann_raw, "rb") as fi:
            while True:
                chunk = fi.read(1 << 22)
                if not chunk:
                    break
                fo.write(chunk.decode())
        os.unlink(ann_raw)
        # meta gzip (keep insertion order)
        with gzip.open(os.path.join(root, "in/ecc_breakpoints/_meta", f"{k}.tsv.gz"), "wt", compresslevel=3) as fo, open(meta_raw, "rb") as fi:
            while True:
                chunk = fi.read(1 << 22)
                if not chunk:
                    break
                fo.write(chunk.decode())
        # breakpoints from sorted bed
        uid_rank = {}
        with gzip.open(os.path.join(root, "in/ecc_breakpoints/_meta", f"{k}.tsv.gz"), "rt") as mf:
            r = csv.DictReader(mf, delimiter="\t")
            for row in r:
                uid_rank[row["uid"]] = META_RANK.get(row["ecc_class"], 0)
        bp_raw = os.path.join(root, "work/ecc_tmp", f"{k}.bp.raw")
        with open(bp_raw, "w") as bo, open(bed_out) as fb:
            for line in fb:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                chrom, start, end, uid = p[0], int(p[1]), int(p[2]), p[3]
                bo.write(f"{chrom}\t{start}\t{uid}\n")
                if end - 1 != start:
                    bo.write(f"{chrom}\t{end - 1}\t{uid}\n")
        bp_sorted = bp_raw + ".sorted"
        subprocess.check_call(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-S", "8G", "-o", bp_sorted, bp_raw], env=env)
        nbp = 0
        with open(bp_sorted) as fi, open(os.path.join(root, "in/ecc_breakpoints", f"{k}.bed"), "w") as fo:
            cur = None; score = None; cnt = 0
            def emit_bp():
                bp_id = hashlib.md5(f"{cur[0]}:{cur[1]}".encode()).hexdigest()[:16]
                fo.write(f"{cur[0]}\t{cur[1]}\t{cur[1]+1}\t{bp_id}\t0\t.\t{cnt}\t{RANK_NAME[score]}\n")
            for line in fi:
                chrom, pos, uid = line.rstrip("\n").split("\t")
                pos = int(pos); r = uid_rank.get(uid, 0)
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
        os.unlink(bp_raw); os.unlink(bp_sorted); os.unlink(bed_raw)
        print(f"[00] {k}: bed={counts.get(k, 0):,} breakpoints={nbp:,}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
