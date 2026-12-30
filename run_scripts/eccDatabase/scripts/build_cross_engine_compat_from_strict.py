#!/usr/bin/env python3
"""From the strict strand-keyed merged table, derive the strand-compatible
merge ('.' = strand unknown, wildcard).

Rules (per group of same species+haplotype+chrom+start+end):
  - strand-aware records are '+' or '-'; unstranded engines are '.'.
  - if only '.' records exist          -> one locus, strand '.'
  - if only one of '+' / '-' exists    -> one locus that strand, '.' records join it
  - if both '+' and '-' exist          -> two loci ('+' and '-'); '.' records join BOTH
                                          (unstranded support is strand-neutral, duplicated)
Output columns/format identical to the strict table (19 cols).
"""
from __future__ import print_function

import argparse
import gzip
import os
import sys

ENGINES = ["CIRCexplorer2", "CircleFinder", "find_circ", "CircleSeeker",
           "FLEd", "Flye", "ecc_finder", "CircleMap"]
ENG_IDX = {e: i for i, e in enumerate(ENGINES)}
OUT_HEADER = [
    "species", "haplotype", "chrom", "start", "end", "strand",
    "n_engines", "engines", "n_samples", "samples",
    "n_samples_plus", "n_samples_minus", "n_samples_unstranded", "n_samples_mixed",
    "n_records", "read_type", "platform", "read_class", "engine_n_samples",
]


def list_field(text):
    if not text or text == "NA":
        return []
    return [x for x in text.split(";") if x]


def merge_tokens(a, b):
    vals = set(list_field(a)) | set(list_field(b))
    return ";".join(sorted(vals)) if vals else "NA"


def merge_engine_ns(a, b):
    d = {}
    for s in (a, b):
        if not s or s == "NA":
            continue
        for tok in s.split(";"):
            if not tok:
                continue
            e, n = tok.rsplit(":", 1)
            d[e] = d.get(e, 0) + int(n)
    return ";".join("%s:%d" % (e, d[e]) for e in ENGINES if e in d)


def combine(A, D, strand, stats):
    """A = strict row of this strand; D = strict '.' row (or None)."""
    if strand == ".":
        # dot-only group: A is the strict '.' row, nothing to combine
        samples = sorted(set(list_field(A[9])))
        eng_a = set(list_field(A[7]))
        row = [
            A[0], A[1], A[2], A[3], A[4], ".",
            A[6], A[7], str(len(samples)), ";".join(samples),
            "0", "0", str(len(samples)), "0",
            A[14], A[15], A[16], A[17], A[18],
        ]
        n_engines = int(A[6])
        stats["loci"] += 1
        stats["n_engines"][n_engines] = stats["n_engines"].get(n_engines, 0) + 1
        if n_engines >= 2:
            stats["ge2_engines"] += 1
        if len(samples) >= 2:
            stats["ge2_samples"] += 1
        stats["strand_unstranded"] += 1
        for e in eng_a:
            stats["engine_loci"][e] = stats["engine_loci"].get(e, 0) + 1
        return "\t".join(row) + "\n"

    a_samp = set(list_field(A[9]))
    d_samp = set(list_field(D[9])) if D else set()
    # invariant check: A's samples should all be classified to its own strand
    try:
        if int(A[10]) != (len(a_samp) if strand == "+" else 0) or \
           int(A[11]) != (len(a_samp) if strand == "-" else 0) or \
           int(A[12]) != 0 or int(A[13]) != 0:
            stats["invariant_violations"] += 1
    except ValueError:
        stats["invariant_violations"] += 1
    if D:
        try:
            if int(D[12]) != len(d_samp) or int(D[10]) != 0 or int(D[11]) != 0 or int(D[13]) != 0:
                stats["invariant_violations"] += 1
        except ValueError:
            stats["invariant_violations"] += 1

    both = a_samp & d_samp
    a_only = a_samp - both
    d_only = d_samp - both
    n_plus = len(a_only) if strand == "+" else 0
    n_minus = len(a_only) if strand == "-" else 0
    n_unstr = len(d_only)
    n_mixed = len(both)
    samples = sorted(a_samp | d_samp)

    eng_a = set(list_field(A[7]))
    eng_d = set(list_field(D[7])) if D else set()
    engines = ";".join([e for e in ENGINES if e in (eng_a | eng_d)])
    n_engines = int(A[6]) + (int(D[6]) if D else 0)

    row = [
        A[0], A[1], A[2], A[3], A[4], strand,
        str(n_engines), engines,
        str(len(samples)), ";".join(samples),
        str(n_plus), str(n_minus), str(n_unstr), str(n_mixed),
        str(int(A[14]) + (int(D[14]) if D else 0)),
        merge_tokens(A[15], D[15] if D else ""),
        merge_tokens(A[16], D[16] if D else ""),
        merge_tokens(A[17], D[17] if D else ""),
        merge_engine_ns(A[18], D[18] if D else ""),
    ]
    stats["loci"] += 1
    k = n_engines
    stats["n_engines"][k] = stats["n_engines"].get(k, 0) + 1
    if n_engines >= 2:
        stats["ge2_engines"] += 1
    if len(samples) >= 2:
        stats["ge2_samples"] += 1
    stats["strand_" + ("plus" if strand == "+" else "minus" if strand == "-" else "unstranded")] += 1
    for e in (eng_a | eng_d):
        stats["engine_loci"][e] = stats["engine_loci"].get(e, 0) + 1
    return "\t".join(row) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True, help="strict merged table (.tsv.gz)")
    ap.add_argument("--out", required=True, help="compat merged table (.tsv.gz)")
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    stats = {
        "loci": 0, "ge2_engines": 0, "ge2_samples": 0,
        "strand_plus": 0, "strand_minus": 0, "strand_unstranded": 0,
        "n_engines": {}, "engine_loci": {},
        "groups": 0, "groups_dot_only": 0, "groups_dot_plus": 0, "groups_dot_minus": 0,
        "groups_dot_both": 0, "groups_plus_only": 0, "groups_minus_only": 0,
        "groups_both_plus_minus": 0, "invariant_violations": 0,
    }

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with gzip.open(args.inp, "rt") as fin, gzip.open(args.out, "wt", compresslevel=6) as fout:
        header = fin.readline().rstrip("\n").split("\t")
        if header[:6] != OUT_HEADER[:6]:
            raise SystemExit("unexpected header: " + "\t".join(header[:6]))
        fout.write("\t".join(OUT_HEADER) + "\n")

        cur5 = None
        buckets = {}

        def flush():
            if cur5 is None:
                return
            stats["groups"] += 1
            plus = buckets.get("+")
            minus = buckets.get("-")
            dot = buckets.get(".")
            if plus and minus:
                stats["groups_both_plus_minus"] += 1
                if dot:
                    stats["groups_dot_both"] += 1
            elif plus:
                stats["groups_dot_plus" if dot else "groups_plus_only"] += 1
            elif minus:
                stats["groups_dot_minus" if dot else "groups_minus_only"] += 1
            else:
                stats["groups_dot_only"] += 1

            if plus or minus:
                if plus:
                    fout.write(combine(plus, dot, "+", stats))
                if minus:
                    fout.write(combine(minus, dot, "-", stats))
            else:
                fout.write(combine(dot, None, ".", stats))

        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(OUT_HEADER):
                continue
            k5 = (f[0], f[1], f[2], f[3], f[4])
            if k5 != cur5:
                flush()
                cur5 = k5
                buckets = {}
            buckets[f[5]] = f
        flush()

    with open(args.summary, "wt") as fo:
        fo.write("scope\tmetric\tvalue\n")
        for k in sorted(stats["n_engines"]):
            fo.write("ALL\tn_engines_%d\t%d\n" % (k, stats["n_engines"][k]))
        for k in sorted(stats["engine_loci"]):
            fo.write("%s\tmerged_loci_with_engine\t%d\n" % (k, stats["engine_loci"][k]))
        fo.write("ALL\tmerged_loci\t%d\n" % stats["loci"])
        fo.write("ALL\tloci_n_engines_ge2\t%d\n" % stats["ge2_engines"])
        fo.write("ALL\tloci_n_samples_ge2\t%d\n" % stats["ge2_samples"])
        fo.write("ALL\tstrand_plus\t%d\n" % stats["strand_plus"])
        fo.write("ALL\tstrand_minus\t%d\n" % stats["strand_minus"])
        fo.write("ALL\tstrand_unstranded\t%d\n" % stats["strand_unstranded"])
        fo.write("ALL\tgroups5_total\t%d\n" % stats["groups"])
        fo.write("ALL\tgroups_dot_only\t%d\n" % stats["groups_dot_only"])
        fo.write("ALL\tgroups_plus_only\t%d\n" % stats["groups_plus_only"])
        fo.write("ALL\tgroups_minus_only\t%d\n" % stats["groups_minus_only"])
        fo.write("ALL\tgroups_dot_plus\t%d\n" % stats["groups_dot_plus"])
        fo.write("ALL\tgroups_dot_minus\t%d\n" % stats["groups_dot_minus"])
        fo.write("ALL\tgroups_both_plus_minus\t%d\n" % stats["groups_both_plus_minus"])
        fo.write("ALL\tgroups_dot_both\t%d\n" % stats["groups_dot_both"])
        fo.write("ALL\tinvariant_violations\t%d\n" % stats["invariant_violations"])
    print("compat loci", stats["loci"], "->", args.out, flush=True)
    print("summary ->", args.summary, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
