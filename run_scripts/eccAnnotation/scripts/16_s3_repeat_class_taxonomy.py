#!/usr/bin/env python3
"""Build S3 repeat_class_taxonomy_summary.tsv from S3 annotated table.

The S3 annotated table stores RepeatMasker repeat names/motifs per locus in
`repeat_classes` (semicolon-separated). For the S3-only taxonomy summary we map
each motif/name to RepeatMasker `Note=` class/family using the original repeat
GFF for that genome, then aggregate:
  n_overlaps = number of locus-motif entries mapped to the class
  n_loci     = number of distinct S3 loci carrying >=1 motif of the class
Schema matches out/repeat_class_taxonomy_summary.tsv:
  genome_key, te_class, n_overlaps, n_loci
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import load_reference_map, open_maybe_gz, parse_organelle_chroms, resolve_genome_key

MOTIF_RE = re.compile(r"Motif=([^;\s]+)")
NAME_RE = re.compile(r"(?:class|family|rpt_family|Name)=([^;\s]+)", re.I)
NOTE_RE = re.compile(r"Note=([^;\s]*)")
SIMPLE_RE = re.compile(r"^\([ACGTNacgtn]+\)n?$")


def fallback_te(raw: str, canonical: set[str] | None = None) -> str:
    """Classify legacy/unknown repeat-class names absent from current GFF."""
    if canonical and raw in canonical:
        return raw
    if SIMPLE_RE.match(raw):
        return "Simple_repeat"
    low = raw.lower()
    if low.startswith("ltr-"):
        return "LTR/other"
    if low.startswith("dna-"):
        return "DNA/other"
    if low.startswith("line-"):
        return "LINE"
    if low.startswith("sine-"):
        return "SINE"
    if low.startswith("rc-"):
        return "RC/Helitron"
    if low.startswith("rnd-"):
        return "Unknown"
    return "Other"


def extract_class(attrs: str) -> str:
    m = MOTIF_RE.search(attrs)
    if m:
        name = m.group(1)
        return name.split("#", 1)[1] if "#" in name else name
    m2 = NAME_RE.search(attrs)
    if m2:
        return m2.group(1)
    return "unknown"


def extract_te_class(attrs: str) -> str:
    m = NOTE_RE.search(attrs)
    if m and m.group(1):
        return m.group(1)
    return extract_class(attrs)


def build_map(rm_gff: Path) -> tuple[dict[str, str], int]:
    mp: dict[str, str] = {}
    conflicts = 0
    with open_maybe_gz(rm_gff) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            attrs = p[8]
            te = extract_te_class(attrs)
            keys = {extract_class(attrs)}
            for regex in (MOTIF_RE, NAME_RE):
                for m in regex.finditer(attrs):
                    raw = m.group(1)
                    keys.add(raw)
                    if "#" in raw:
                        keys.add(raw.split("#", 1)[-1])
            for key in keys:
                old = mp.get(key)
                if old is not None and old != te:
                    conflicts += 1
                    continue
                mp[key] = te
    return mp, conflicts


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotated", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--canonical", default="")
    args = ap.parse_args()
    canonical: set[str] = set()
    if args.canonical:
        cp = Path(args.canonical)
        if cp.exists():
            with open(cp) as fh:
                header = fh.readline()
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) > 1 and p[1]:
                        canonical.add(p[1])
            print(f"[16] canonical taxonomy classes={len(canonical)} from {cp}", flush=True)
    refmap = load_reference_map()
    repeat_keys = {gk for gk, r in refmap.items() if str(r.get("run_repeat", "")).strip() == "1"}

    maps: dict[str, dict[str, str]] = {}
    class_vals: dict[str, set[str]] = {}
    for gk in sorted(repeat_keys):
        rm = (refmap[gk].get("repeat_gff") or "").strip()
        if not rm:
            continue
        rm_path = Path(rm)
        if not rm_path.exists():
            print(f"[16] WARN missing repeat GFF for {gk}: {rm}", flush=True)
            continue
        mp, conflicts = build_map(rm_path)
        maps[gk] = mp
        class_vals[gk] = set(mp.values())
        print(f"[16] {gk}: repeat GFF classes mapped={len(mp):,} conflicts={conflicts}", flush=True)

    n_overlaps = defaultdict(Counter)
    n_loci = defaultdict(Counter)
    unmapped = Counter()
    fallback = Counter()
    total_rows = 0
    hit_rows = 0

    with gzip.open(args.annotated, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        need = ["species", "chrom", "repeat_hit", "repeat_classes"]
        missing = [c for c in need if c not in idx]
        if missing:
            raise SystemExit(f"missing columns in annotated table: {missing}")
        for line in fh:
            total_rows += 1
            if total_rows % 2_000_000 == 0:
                print(f"[16] rows={total_rows:,} hit_rows={hit_rows:,}", flush=True)
            p = line.rstrip("\n").split("\t")
            if len(p) <= idx["repeat_classes"]:
                continue
            if p[idx["repeat_hit"]] != "1":
                continue
            classes = p[idx["repeat_classes"]].strip()
            if not classes or classes == "NA":
                continue
            hit_rows += 1
            sp = p[idx["species"]].strip()
            hap = p[idx["haplotype"]].strip() if "haplotype" in idx else "NA"
            chrom = p[idx["chrom"]].strip()
            gk = resolve_genome_key(sp, hap, chrom)
            if not gk or gk not in repeat_keys:
                continue
            mp = maps.get(gk)
            if mp is None:
                continue
            seen_loci = set()
            for raw in classes.split(";"):
                raw = raw.strip()
                if not raw:
                    continue
                te = mp.get(raw)
                if te is None:
                    te = mp.get(raw.split("#", 1)[-1])
                if te is None and raw in class_vals.get(gk, set()):
                    te = raw
                if te is None:
                    unmapped[gk] += 1
                    te = fallback_te(raw, canonical)
                    fallback[te] += 1
                n_overlaps[gk][te] += 1
                seen_loci.add(te)
            for te in seen_loci:
                n_loci[gk][te] += 1

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("genome_key\tte_class\tn_overlaps\tn_loci\n")
        for gk in sorted(n_overlaps):
            for te, n in sorted(n_overlaps[gk].items(), key=lambda x: -x[1]):
                fh.write(f"{gk}\t{te}\t{n}\t{n_loci[gk].get(te, 0)}\n")
    print(f"[16] scanned rows={total_rows:,} repeat_hit_rows={hit_rows:,}; wrote {out}", flush=True)
    if unmapped:
        print(f"[16] unmapped motif entries: {dict(unmapped)}", flush=True)
        print(f"[16] fallback classes: {dict(fallback)}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
