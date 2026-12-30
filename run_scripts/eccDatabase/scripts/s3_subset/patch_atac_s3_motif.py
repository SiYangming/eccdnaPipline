#!/usr/bin/env python3
"""Patch motif_top column in S3 ATAC main tables with completed S3 HOMER results."""
from __future__ import annotations

import argparse
import csv
import gzip
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccATAC_S3")
    args = ap.parse_args()
    root = args.root
    for gk in ["Arabidopsis_thaliana", "Solanum_lycopersicum",
               "Triticum_aestivum", "Oryza_sativa"]:
        mpath = os.path.join(root, "work", "homer", f"{gk}_top_motif.tsv")
        motif = {}
        with open(mpath, newline="") as fh:
            r = csv.DictReader(fh, delimiter="\t")
            for row in r:
                if row.get("motif_top"):
                    motif[row["ecc_class"]] = row["motif_top"]
        tab = os.path.join(root, "out", f"{gk}_atac.tsv.gz")
        tmp = tab + ".tmp"
        n = 0
        with gzip.open(tab, "rt", newline="") as fi, gzip.open(tmp, "wt", newline="", compresslevel=6) as fo:
            r = csv.reader(fi, delimiter="\t")
            h = next(r)
            im = h.index("motif_top")
            ic = h.index("ecc_class")
            w = csv.writer(fo, delimiter="\t", lineterminator="\n")
            w.writerow(h)
            for row in r:
                row[im] = motif.get(row[ic]) or motif.get("all") or "NA"
                w.writerow(row)
                n += 1
        os.replace(tmp, tab)
        print(f"[motif_patch] {gk}: rows={n:,} motif={motif}", flush=True)


if __name__ == "__main__":
    main()
