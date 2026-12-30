#!/usr/bin/env python3
"""Aggregate merged annotated tables into the L7 eccAnnotation stats tables.

Inputs:
  OUT/eccDNA_all_engines_dedup_annotated.tsv.gz
  OUT/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz
Outputs (same schema as legacy 09_aggregate_stats):
  annotation_stats_long.tsv, species_counts.tsv,
  group_length_stats.tsv, group_length_points.tsv,
  class_annotation_summary.tsv, gtf_feature_summary.tsv, gtf_biotype_summary.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import GTF_FEATURES, GTF_BIOTYPES, load_reference_map, parse_organelle_chroms, resolve_genome_key

TSS_BINS = [
    ("<=-100k", None, -100_000), ("-100k..-10k", -100_000, -10_000),
    ("-10k..-1k", -10_000, -1_000), ("-1k..-500", -1_000, -500),
    ("-500..-200", -500, -200), ("-200..-50", -200, -50),
    ("-50..0", -50, 0), ("0..50", 0, 50), ("50..200", 50, 200),
    ("200..500", 200, 500), ("500..1k", 500, 1_000),
    ("1k..10k", 1_000, 10_000), ("10k..100k", 10_000, 100_000),
    (">100k", 100_000, None),
]
LEN_BINS = [("<100", 0, 100), ("100-1k", 100, 1_000), ("1k-10k", 1_000, 10_000),
            ("10k-100k", 10_000, 100_000), ("100k-1M", 100_000, 1_000_000),
            (">1M", 1_000_000, None)]
ANNO_CLASSES = {"promoter-TSS", "exon", "intron", "TTS", "Intergenic"}
SAMPLE_N = 300


def tss_bin(v: float) -> str:
    for label, lo, hi in TSS_BINS:
        if lo is None:
            if v <= hi:
                return label
        elif hi is None:
            if v > lo:
                return label
        elif lo < v <= hi:
            return label
    return TSS_BINS[-1][0]


def len_bin(n: int) -> str:
    for label, lo, hi in LEN_BINS:
        if hi is None:
            if n >= lo:
                return label
        elif lo <= n < hi:
            return label
    return LEN_BINS[0][0]


def quantiles(vals):
    if not vals:
        return [float("nan")] * 5
    v = sorted(vals)
    n = len(v)

    def q(p):
        if n == 1:
            return float(v[0])
        pos = p * (n - 1)
        lo = int(pos)
        hi = min(lo + 1, n - 1)
        fr = pos - lo
        return v[lo] * (1 - fr) + v[hi] * fr

    return [q(x) for x in (0.05, 0.25, 0.5, 0.75, 0.95)]


def clean(v):
    return ("" if v is None else str(v)).strip()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    from lib_anno import OUT
    root = Path(args.out_root) if args.out_root else OUT
    out_dir = Path(args.out) if args.out else root / "anno_stats"
    out_dir.mkdir(parents=True, exist_ok=True)
    refmap = load_reference_map()
    org = {k: parse_organelle_chroms(r.get("organelle_chroms", "")) for k, r in refmap.items()}

    # accumulators
    long_ctr = defaultdict(lambda: defaultdict(Counter))  # gkey -> level -> (dim,cat)? use key "dim\x1fcat"
    counts = defaultdict(lambda: defaultdict(int))
    chroms = defaultdict(set)
    engines = defaultdict(set)
    lens = defaultdict(lambda: {"unique": [], "segment": []})
    rng = random.Random(42)
    samples = defaultdict(lambda: {"unique": [], "segment": []})
    seen_n = defaultdict(lambda: {"unique": 0, "segment": 0})
    uid_seen = defaultdict(set)  # too big if store all uids; use per-row unique because dedup/segments unique
    class_ctr = Counter()  # genome_key, ecc_class, anno_class -> n
    gtf_ctr = defaultdict(lambda: defaultdict(lambda: Counter()))
    bt_ctr = defaultdict(lambda: defaultdict(lambda: Counter()))

    def add_sample(g, level, length):
        seen_n[g][level] += 1
        lst = samples[g][level]
        if len(lst) < SAMPLE_N:
            lst.append(length)
        else:
            j = rng.randrange(seen_n[g][level])
            if j < SAMPLE_N:
                lst[j] = length

    def bump(gkey, level, dim, cat, n=1):
        long_ctr[gkey][level][f"{dim}\x1f{cat}"] += n

    def process_row(gkey, table, f, ix, header):
        if gkey not in refmap:
            return
        chrom = f[ix["chrom"]]
        strand = f[ix["strand"]].strip()
        if strand not in ("+", "-"):
            strand = "."
        try:
            start = int(float(f[ix["start"]]))
            end = int(float(f[ix["end"]]))
        except (ValueError, KeyError):
            return
        length = max(0, end - start)
        nseg = 1
        if table == "multi" and "n_segments" in ix:
            try:
                nseg = max(1, int(float(f[ix["n_segments"]])))
            except ValueError:
                nseg = 1
        nseg_cat = "1" if nseg <= 1 else ("2" if nseg == 2 else ">=3")
        lb = len_bin(length)
        src = f[ix.get("annotation_source", 0)] if "annotation_source" in ix else ""
        is_org = (src == "organelle") or (chrom in org.get(gkey, set()))
        anno_raw = clean(f[ix.get("Annotation", 0)]) if "Annotation" in ix else ""
        anno = anno_raw.split(" (", 1)[0] if anno_raw else ""
        if is_org:
            status_cat = "organelle"
        elif not anno or anno in ("NA", "."):
            status_cat = "pending"
        else:
            status_cat = "annotated"
        if not is_org and anno and anno not in ANNO_CLASSES:
            anno = "NA"
        hit = clean(f[ix.get("repeat_hit", 0)]) if "repeat_hit" in ix else "NA"
        if hit not in ("0", "1", "NA"):
            hit = "NA"
        gname = clean(f[ix.get("Gene Name", 0)]) if "Gene Name" in ix else "NA"
        gtf_main = clean(f[ix.get("GTF_feature_main", 0)]) if "GTF_feature_main" in ix else ""
        bt_main = clean(f[ix.get("GTF_biotype_main", 0)]) if "GTF_biotype_main" in ix else ""
        eng_str = f[ix.get("engines", 0)] if "engines" in ix else ""
        eng_list = [e.strip() for e in eng_str.split(";") if e.strip()]
        if table == "multi":
            eng_list = [clean(f[ix.get("engine", 0)])] if "engine" in ix else []
        for e in eng_list:
            engines[gkey].add(e)
        chroms[gkey].add(chrom)
        counts[gkey]["n_segment_rows"] += 1
        if table == "multi":
            counts[gkey]["n_unique_loci"] += 1
        elif table == "dedup":
            counts[gkey]["n_unique_loci"] += 1
        if table in ("dedup", "multi"):
            # per unique uid; assume rows are unique in each table
            pass
        levels = ["segment", "unique"] if table == "dedup" else ["segment", "unique"]
        for level in levels:
            bump(gkey, level, "status_class", status_cat)
            bump(gkey, level, "strand", strand)
            bump(gkey, level, "length_bin", lb)
            bump(gkey, level, "n_segments", nseg_cat)
            if gtf_main:
                bump(gkey, level, "gtf_feature_main", gtf_main)
            if bt_main:
                bump(gkey, level, "gtf_biotype_main", bt_main)
            if is_org:
                bump(gkey, level, "anno_class", "Organelle")
                bump(gkey, level, "length_bin_ok", lb)
            else:
                bump(gkey, level, "repeat_hit", hit)
                bump(gkey, level, "len_rm", f"{lb}|{hit}")
                if level == "segment":
                    for e in eng_list:
                        bump(gkey, level, "engine", e)
                if anno:
                    bump(gkey, level, "anno_class", anno)
                    if anno in ANNO_CLASSES:
                        bump(gkey, level, "length_bin_ok", lb)
                    bump(gkey, level, "gene_named", "yes" if gname and gname != "NA" else "no")
                    try:
                        bump(gkey, level, "tss_bin", tss_bin(float(f[ix["Distance to TSS"]])))
                    except (KeyError, ValueError, TypeError):
                        pass
                else:
                    bump(gkey, level, "anno_class", "pending")
            # length lists
            lens[gkey][level].append(length)
            add_sample(gkey, level, length)
        # counts by level (approximately unique for dedup/multiseg rows)
        counts[gkey][f"{status_cat}_seg"] += 1
        counts[gkey][f"{status_cat}_uniq"] += 1
        if not is_org:
            if hit == "1":
                counts[gkey]["n_repeat_hit_uniq"] += 1
            if gname and gname != "NA":
                counts[gkey]["n_gene_named_uniq"] += 1
            if anno and "Intergenic" not in anno:
                counts[gkey]["n_non_intergenic_uniq"] += 1
            if anno:
                counts[gkey]["n_homer_joined_uniq"] += 1
        if nseg >= 2:
            counts[gkey]["n_multiseg_uniq"] += 1
        # class_annotation_summary: derive ecc_class simplified
        if not is_org:
            n_eng = len(eng_list)
            if table == "multi":
                cls = "multi_copy" if f[ix.get("event_class", 0)] == "multi_segment_same_chr" else "multi_source"
            else:
                try:
                    ne = int(float(f[ix.get("n_engines", 0)] or "1"))
                except ValueError:
                    ne = n_eng or 1
                cls = "multi_source" if ne >= 2 else "single_source"
            if anno:
                class_ctr[(gkey, cls, anno)] += 1
        # GTF summaries
        if gtf_main:
            gtf_ctr[gkey]["unique"][gtf_main] += 1
        if bt_main:
            bt_ctr[gkey]["unique"][bt_main] += 1
        # GTF bp values
        for feat in GTF_FEATURES:
            col = f"GTF_ov_{feat}_bp"
            if col in ix:
                try:
                    bp = int(float(f[ix[col]]))
                except (ValueError, TypeError):
                    bp = 0
                if bp > 0:
                    c = gtf_ctr[gkey]["feature_bp"]
                    c[f"{feat}\x1f_n"] += 1
                    c[f"{feat}\x1f_bp"] += bp
        for bt in GTF_BIOTYPES:
            col = f"GTF_ov_bt_{bt}_bp"
            if col in ix:
                try:
                    bp = int(float(f[ix[col]]))
                except (ValueError, TypeError):
                    bp = 0
                if bp > 0:
                    c = bt_ctr[gkey]["biotype_bp"]
                    c[f"{bt}\x1f_n"] += 1
                    c[f"{bt}\x1f_bp"] += bp

    def stream_table(path: Path, table: str):
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(header)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < len(header):
                    f += [""] * (len(header) - len(f))
                species = clean(f[ix["species"]])
                hap = clean(f[ix["haplotype"]])
                gkey = resolve_genome_key(species, hap, f[ix["chrom"]])
                if gkey is None:
                    continue
                process_row(gkey, table, f, ix, header)

    print("[09m] processing dedup merged annotated ...", flush=True)
    stream_table(root / "eccDNA_all_engines_dedup_annotated.tsv.gz", "dedup")
    multi = root / "eccDNA_all_engines_multiseg_segments_annotated.tsv.gz"
    if multi.exists():
        print("[09m] processing multiseg annotated ...", flush=True)
        stream_table(multi, "multi")

    # write long
    with open(out_dir / "annotation_stats_long.tsv", "w") as fh:
        fh.write("genome_key\tlevel\tdimension\tcategory\tn\n")
        for gkey in sorted(long_ctr):
            for level in ("unique", "segment"):
                for k, n in sorted(long_ctr[gkey][level].items()):
                    dim, cat = k.split("\x1f", 1)
                    fh.write(f"{gkey}\t{level}\t{dim}\t{cat}\t{n}\n")

    # species_counts
    with open(out_dir / "species_counts.tsv", "w") as fh:
        cols = ["genome_key", "n_segment_rows", "n_unique_loci", "n_annotated_seg", "n_pending_seg",
                "n_organelle_seg", "n_annotated_uniq", "n_pending_uniq", "n_organelle_uniq",
                "n_gene_named_uniq", "n_repeat_hit_uniq", "n_multiseg_uniq",
                "len_q05_uniq", "len_q25_uniq", "len_med_uniq", "len_q75_uniq", "len_q95_uniq",
                "len_q05_seg", "len_q25_seg", "len_med_seg", "len_q75_seg", "len_q95_seg",
                "n_chroms", "n_engines"]
        fh.write("\t".join(cols) + "\n")
        for gkey in sorted(counts):
            c = counts[gkey]
            qu = quantiles(lens[gkey]["unique"])
            qs = quantiles(lens[gkey]["segment"])
            row = [gkey, c["n_segment_rows"], c["n_unique_loci"],
                   c.get("annotated_seg", 0), c.get("pending_seg", 0), c.get("organelle_seg", 0),
                   c.get("annotated_uniq", 0), c.get("pending_uniq", 0), c.get("organelle_uniq", 0),
                   c.get("n_gene_named_uniq", 0), c.get("n_repeat_hit_uniq", 0),
                   c.get("n_multiseg_uniq", 0)] + qu + qs + [len(chroms[gkey]), len(engines[gkey])]
            fh.write("\t".join(str(x) for x in row) + "\n")

    # group length stats & points
    groups = defaultdict(lambda: {"unique": [], "segment": []})
    for gkey, d in lens.items():
        grp = re.sub(r"_hap[12]$", "", gkey)
        for lv in ("unique", "segment"):
            groups[grp][lv].extend(d[lv])
    with open(out_dir / "group_length_stats.tsv", "w") as fh:
        fh.write("genome_group\tlevel\tn\tlen_q05\tlen_q25\tlen_med\tlen_q75\tlen_q95\n")
        for grp in sorted(groups):
            for lv in ("unique", "segment"):
                q = quantiles(groups[grp][lv])
                fh.write(f"{grp}\t{lv}\t{len(groups[grp][lv])}\t" + "\t".join(str(x) for x in q) + "\n")
    with open(out_dir / "group_length_points.tsv", "w") as fh:
        fh.write("genome_group\tlevel\tlen_bp\n")
        for grp in sorted(groups):
            for lv in ("unique", "segment"):
                for v in groups[grp][lv][:SAMPLE_N] if False else []:
                    pass
        for gkey in sorted(samples):
            grp = re.sub(r"_hap[12]$", "", gkey)
            for lv in ("unique", "segment"):
                for v in samples[gkey][lv]:
                    fh.write(f"{grp}\t{lv}\t{v}\n")

    # class annotation summary
    with open(out_dir / "class_annotation_summary.tsv", "w") as fh:
        fh.write("genome_key\tecc_class\tanno_class\tn_loci\n")
        for (gkey, cls, anno), n in sorted(class_ctr.items()):
            fh.write(f"{gkey}\t{cls}\t{anno}\t{n}\n")

    # gtf feature/biotype summary standalone (n_loci= n_unique_loci)
    with open(out_dir / "gtf_feature_summary.tsv", "w") as fh:
        fh.write("genome_key\tlevel\tfeature\tn_loci\tn_overlap\tfrac\ttotal_bp\n")
        for gkey in sorted(gtf_ctr):
            n = counts[gkey]["n_unique_loci"]
            c = gtf_ctr[gkey]["feature_bp"]
            cnts = gtf_ctr[gkey]["unique"]
            for feat in GTF_FEATURES:
                nov = c.get(f"{feat}\x1f_n", 0)
                bp = c.get(f"{feat}\x1f_bp", 0)
                fh.write(f"{gkey}\tunique\t{feat}\t{n}\t{nov}\t{nov/max(n,1):.6f}\t{bp}\n")
    with open(out_dir / "gtf_biotype_summary.tsv", "w") as fh:
        fh.write("genome_key\tlevel\tbiotype\tn_loci\tn_overlap\tfrac\ttotal_bp\n")
        for gkey in sorted(bt_ctr):
            n = counts[gkey]["n_unique_loci"]
            c = bt_ctr[gkey]["biotype_bp"]
            for bt in GTF_BIOTYPES:
                nov = c.get(f"{bt}\x1f_n", 0)
                bp = c.get(f"{bt}\x1f_bp", 0)
                fh.write(f"{gkey}\tunique\t{bt}\t{n}\t{nov}\t{nov/max(n,1):.6f}\t{bp}")

    print(f"[09m] wrote stats to {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
