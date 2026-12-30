#!/usr/bin/env python3
"""Stage eccEvolution loci directly from eccAnnotation merged annotated tables.

New universe: eccDNA_all_engines_dedup_annotated.tsv.gz + multiseg annotated.
Writes per genome_key:
  in/ecc_loci/{gkey}.bed   BED6 (chrom,start,end,uid,0,strand)
  in/ecc_loci/{gkey}.tsv   genome_key uid chrom start end strand n_segments source_type
                           Annotation Distance_to_TSS Nearest_PromoterID Gene_Name repeat_hit anno_status
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from lib_anno import resolve_genome_key, parse_organelle_chroms, load_reference_map
except Exception:
    def parse_organelle_chroms(spec):
        return {x.strip() for x in (spec or "").split(",") if x.strip()}

    def resolve_genome_key(species, haplotype, chrom=""):
        hap = (haplotype or "NA").strip()
        if species == "Tragopogon porrifolius":
            return f"Tragopogon_porrifolius_{hap}" if hap in ("hap1", "hap2") else None
        if species == "Amaranthus palmeri":
            return f"Amaranthus_palmeri_{hap}" if hap in ("hap1", "hap2") else "Amaranthus_palmeri_hap1"
        return species.replace(" ", "_")

MERGED = os.environ.get(
    "ECC_MERGED_ANNOT",
    "/home/siyangming/PlanteccDNADB/eccAnnotation/out/eccDNA_all_engines_dedup_annotated.tsv.gz")
MULTI = os.environ.get(
    "ECC_MULTI_ANNOT",
    "/home/siyangming/PlanteccDNADB/eccAnnotation/out/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz")


def uid_of(chrom, start, end, strand):
    return hashlib.md5(f"{chrom}:{start}-{end}:{strand}".encode()).hexdigest()[:16]


def clean(v):
    v = "" if v is None else str(v).strip()
    return v if v else "NA"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccEvolution")
    ap.add_argument("--map", required=True)
    ap.add_argument("--merged", default=MERGED)
    ap.add_argument("--multi", default=MULTI)
    ap.add_argument("--organelle-ref", default="/home/siyangming/PlanteccDNADB/eccAnnotation/config/reference_map.tsv")
    args = ap.parse_args()
    root = args.root
    out_dir = os.path.join(root, "in", "ecc_loci")
    os.makedirs(out_dir, exist_ok=True)

    # allowed genome keys + organelle chroms
    keys = set()
    with open(args.map) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                row = dict(zip(h, line.rstrip("\n").split("\t")))
                keys.add(row["genome_key"])
    organelle = defaultdict(set)
    try:
        with open(args.organelle_ref) as fh:
            h = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                row = dict(zip(h, line.rstrip("\n").split("\t")))
                organelle[row["genome_key"]] = parse_organelle_chroms(row.get("organelle_chroms", ""))
    except Exception:
        pass

    bed_fh = {k: open(os.path.join(out_dir, f"{k}.bed.tmp"), "w") for k in keys}
    tsv_fh = {k: open(os.path.join(out_dir, f"{k}.tsv.tmp"), "w") for k in keys}
    for k, fh in tsv_fh.items():
        fh.write("genome_key\tuid\tchrom\tstart\tend\tstrand\tn_segments\tsource_type\t"
                 "Annotation\tDistance_to_TSS\tNearest_PromoterID\tGene_Name\trepeat_hit\tanno_status\n")
    counts = defaultdict(int)

    def emit(gkey, uid, chrom, start, end, strand, nseg, source_type, ann, tss, pid, gene, rh, status):
        if gkey not in keys:
            return
        if chrom in organelle.get(gkey, set()):
            return
        bed_fh[gkey].write(f"{chrom}\t{start}\t{end}\t{uid}\t0\t{strand}\n")
        tsv_fh[gkey].write("\t".join([
            gkey, uid, chrom, str(start), str(end), strand, str(nseg), source_type,
            clean(ann), clean(tss), clean(pid), clean(gene), clean(rh), clean(status),
        ]) + "\n")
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
            gkey = resolve_genome_key(species, hap, f[ix["chrom"]])
            if gkey not in keys:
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
            source_type = engines if n_engines <= 1 else "multi_engine"
            emit(gkey, uid, chrom, start, end, strand, 1, source_type,
                 f[ix["Annotation"]], f[ix["Distance to TSS"]], f[ix["Nearest PromoterID"]],
                 f[ix["Gene Name"]], f[ix["repeat_hit"]], f[ix["anno_status"]])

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
                gkey = resolve_genome_key(species, hap, f[ix["chrom"]])
                if gkey not in keys:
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
                emit(gkey, uid, chrom, start, end, strand, int(float(f[ix["n_segments"]] or "1")),
                     f[ix["event_type"]] or "multi_segment",
                     f[ix["Annotation"]], f[ix["Distance to TSS"]], f[ix["Nearest PromoterID"]],
                     f[ix["Gene Name"]], f[ix["repeat_hit"]], f[ix["anno_status"]])

    for fh in list(bed_fh.values()) + list(tsv_fh.values()):
        fh.close()
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    for k in sorted(keys):
        bp = os.path.join(out_dir, f"{k}.bed")
        tp = os.path.join(out_dir, f"{k}.tsv")
        tmpb = bp + ".tmp"
        tmpt = tp + ".tmp"
        if os.path.exists(tmpb):
            with open(bp, "w") as fo:
                subprocess.check_call(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-k3,3n", tmpb], stdout=fo, env=env)
            os.unlink(tmpb)
        if os.path.exists(tmpt):
            os.replace(tmpt, tp)
        print(f"[00] {k}: loci={counts.get(k, 0):,}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
