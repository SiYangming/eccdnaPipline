#!/usr/bin/env python3
"""Prepare original Ensembl-63 GTF ("raw63") annotation layer.

For genome keys whose primary annotation is an original *.63.gtf(.gz):
  - collect all nuclear loci (dedup + multiseg) into a coordinate-sorted BED
  - decompress/copy the original raw63 GTF (keeping gene/transcript/exon/CDS/UTR)
  - symlink the prepared genome.fa
The raw63 layer is kept independent of the existing merged transcript-level
GTF used by 03_prepare_refs.py so it can be appended as raw63_* columns by 15.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    INPUT_DIR,
    WORK,
    load_reference_map,
    locus_uid,
    parse_organelle_chroms,
    resolve_genome_key,
    strip_version,
)

DEDUP_NAME = "eccDNA_all_engines_dedup.tsv.gz"
MULTI_NAME = "eccDNA_all_engines_multiseg_segments.tsv.gz"
RAW63_RE = re.compile(r"\.63\.gtf(?:\.gz)?$", re.I)
RAW_DIR = WORK / "raw63_annotation"


def norm_strand(s: str) -> str:
    return s if s in ("+", "-") else "."


def raw63_keys(refmap: dict) -> list[str]:
    out = []
    for gk, row in refmap.items():
        if str(row.get("run_homer", "")).strip() != "1":
            continue
        name = Path((row.get("gene_anno") or "").strip()).name
        if RAW63_RE.search(name):
            out.append(gk)
    return sorted(out)


def _iter_gz_rows(path: Path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            yield idx, line.rstrip("\n").split("\t")


def collect_beds(refmap: dict, keys: set[str]) -> dict:
    raw_bed_dir = RAW_DIR / "bed_raw"
    raw_bed_dir.mkdir(parents=True, exist_ok=True)
    organelle = {gk: parse_organelle_chroms(refmap[gk].get("organelle_chroms", "")) for gk in keys}
    fhs = {gk: open(raw_bed_dir / f"{gk}.tsv", "w") for gk in keys}
    stats = {gk: {"rows": 0, "organelle": 0, "utf8": 0} for gk in keys}
    try:
        for table, fname in (("dedup_locus", DEDUP_NAME), ("multiseg_segment", MULTI_NAME)):
            in_path = INPUT_DIR / fname
            if not in_path.exists():
                raise SystemExit(f"missing merged input: {in_path}")
            print(f"[13] collecting BED rows from {table}: {in_path}", flush=True)
            for row_no, (idx, f) in enumerate(_iter_gz_rows(in_path), start=1):
                if row_no % 2_000_000 == 0:
                    print(f"[13] {table} rows={row_no:,}", flush=True)
                if len(f) < len(idx):
                    f += [""] * (len(idx) - len(f))
                species = f[idx["species"]].strip()
                hap = f[idx["haplotype"]].strip() if "haplotype" in idx else "NA"
                chrom = f[idx["chrom"]].strip()
                try:
                    start = int(float(f[idx["start"]]))
                    end = int(float(f[idx["end"]]))
                except (ValueError, TypeError):
                    continue
                if end <= start or chrom in ("", "NA", "multi"):
                    continue
                gkey = resolve_genome_key(species, hap, chrom)
                if gkey not in fhs:
                    continue
                stats[gkey]["rows"] += 1
                if chrom in organelle.get(gkey, set()):
                    stats[gkey]["organelle"] += 1
                    continue
                strand = norm_strand(f[idx["strand"]].strip()) if "strand" in idx else "."
                uid = "r" + locus_uid(chrom, start, end, strand)
                fhs[gkey].write(f"{chrom}\t{start}\t{end}\t{strand}\t{uid}\n")
    finally:
        for fh in fhs.values():
            fh.close()

    beds_dir = RAW_DIR / "beds"
    beds_dir.mkdir(parents=True, exist_ok=True)
    tmp_dir = RAW_DIR / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    for gk in sorted(keys):
        raw = raw_bed_dir / f"{gk}.tsv"
        sorted_tsv = raw_bed_dir / f"{gk}.sorted.tsv"
        final_tsv = raw_bed_dir / f"{gk}.unique.tsv"
        print(f"[13] sorting BED {gk}", flush=True)
        with open(sorted_tsv, "w") as fout:
            subprocess.check_call(
                [
                    "sort", "-t", "\t", "-k1,1", "-k2,2n", "-k3,3n", "-k4,4", "-u",
                    "-S", "4G", "--parallel", "8", "-T", str(tmp_dir), str(raw),
                ],
                stdout=fout, env=env,
            )
        n = 0
        bed_raw = beds_dir / f"{gk}.bed.unsorted"
        with open(final_tsv, "w") as fout, open(bed_raw, "w") as fbed:
            for line in open(sorted_tsv):
                p = line.rstrip("\n").split("\t")
                if len(p) < 5:
                    continue
                chrom, start, end, strand, uid = p[:5]
                fout.write(line)
                fbed.write(f"{chrom}\t{start}\t{end}\t{uid}\t0\t{strand}\n")
                n += 1
        bed = beds_dir / f"{gk}.bed"
        os.replace(bed_raw, bed)
        stats[gk]["unique_bed_loci"] = n
        print(f"[13] {gk}: bed_loci={n:,} (input_rows={stats[gk]['rows']:,})", flush=True)
        for p in (raw, sorted_tsv, final_tsv):
            try:
                p.unlink()
            except FileNotFoundError:
                pass
    return stats


def _load_subset_helper():
    p = Path(__file__).resolve().parent / "03_prepare_refs.py"
    spec = importlib.util.spec_from_file_location("prepare_refs_mod", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.subset_gtf_for_bed


def prepare_refs(refmap: dict, keys: list[str], stats: dict, force: bool = False) -> None:
    refs_dir = RAW_DIR / "refs"
    refs_dir.mkdir(parents=True, exist_ok=True)
    subset_helper = None
    reports = []
    for gk in keys:
        row = refmap[gk]
        rd = refs_dir / gk
        rd.mkdir(parents=True, exist_ok=True)
        src_gtf = Path((row.get("gene_anno") or "").strip())
        if not src_gtf.exists():
            raise SystemExit(f"{gk}: missing raw63 GTF {src_gtf}")
        bed = RAW_DIR / "beds" / f"{gk}.bed"
        if not bed.exists():
            raise SystemExit(f"{gk}: missing raw63 BED {bed}")
        dst_gtf = rd / "genes.gtf"
        full_gtf = rd / "genes.full.gtf"
        chrom_fix = (row.get("chrom_fix") or "").strip()
        note = ""
        src_newer = dst_gtf.exists() and src_gtf.stat().st_mtime > dst_gtf.stat().st_mtime
        if force or not dst_gtf.exists() or src_newer:
            # write full original raw63 GTF (keeping every feature/attribute)
            opener = gzip.open if str(src_gtf).endswith(".gz") else open
            n_lines = 0
            n_tx = 0
            with opener(src_gtf, "rt") as fin, open(full_gtf, "w") as fout:
                for line in fin:
                    if not line.startswith("#"):
                        p = line.rstrip("\n").split("\t")
                        if len(p) >= 9:
                            if chrom_fix == "strip_version":
                                p[0] = strip_version(p[0])
                            line = "\t".join(p) + "\n"
                            n_lines += 1
                            if p[2] == "transcript" or re.search(r'transcript_id\s+"', p[8]):
                                if p[2] == "transcript":
                                    n_tx += 1
                    fout.write(line)
            if gk == "Helianthus_annuus":
                if subset_helper is None:
                    subset_helper = _load_subset_helper()
                n_sub = subset_helper(bed, full_gtf, dst_gtf, pad=100000)
                note = f"raw63_full_transcripts={n_tx}; helianthus_subset_transcripts={n_sub}"
                full_gtf.unlink()
            else:
                os.replace(full_gtf, dst_gtf)
                note = f"raw63_features={n_lines}; raw63_transcripts={n_tx}"
            print(f"[13] {gk}: prepared raw63 GTF -> {dst_gtf} ({note})", flush=True)
        else:
            note = "reuse_existing_raw63_gtf"
        fa_src = WORK / "refs" / gk / "genome.fa"
        if not fa_src.exists():
            raise SystemExit(f"{gk}: missing prepared genome.fa {fa_src}")
        fa_dst = rd / "genome.fa"
        if fa_dst.exists() or fa_dst.is_symlink():
            fa_dst.unlink()
        fa_dst.symlink_to(fa_src.resolve())
        stats[gk]["raw63_gtf"] = str(dst_gtf)
        stats[gk]["raw63_gtf_note"] = note
        reports.append({
            "genome_key": gk,
            "raw63_gtf_src": str(src_gtf),
            "raw63_gtf": str(dst_gtf),
            "genome_fa": str(fa_src),
            "bed": str(bed),
            "bed_loci": stats[gk].get("unique_bed_loci", 0),
            "input_rows": stats[gk].get("rows", 0),
            "organelle_rows": stats[gk].get("organelle", 0),
            "note": note,
        })
    out = RAW_DIR / "prepare_report.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(reports[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(reports)
    print(f"[13] wrote {out}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="*", default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    refmap = load_reference_map()
    all_keys = raw63_keys(refmap)
    if args.genome_key:
        keys = [k for k in args.genome_key if k in all_keys]
        bad = [k for k in args.genome_key if k not in all_keys]
        if bad:
            print(f"[13] skip non-raw63 genome keys: {bad}", flush=True)
    else:
        keys = all_keys
    if not keys:
        print("[13] no raw63 genome keys found", flush=True)
        return 0
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    stats = collect_beds(refmap, set(keys))
    prepare_refs(refmap, keys, stats, force=args.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
