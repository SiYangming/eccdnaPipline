#!/usr/bin/env python3
import csv, gzip, os
from collections import defaultdict

# build merged S3 Oryza blocks
by = defaultdict(list)
with gzip.open("/home/siyangming/PlanteccDNADB/eccDatabase/out_S3/eccDNA_all_engines_dedup_S3.tsv.gz", "rt") as f:
    r = csv.reader(f, delimiter="\t")
    h = next(r); j = {c: i for i, c in enumerate(h)}
    for p in r:
        if p[j["species"]] != "Oryza sativa":
            continue
        by[p[j["chrom"]]].append((int(p[j["start"]]), int(p[j["end"]])))
merged = {}
for ch, iv in by.items():
    iv.sort(); out = []
    for s, e in iv:
        if not out or s > out[-1][1]:
            out.append([s, e])
        elif e > out[-1][1]:
            out[-1][1] = e
    merged[ch] = out

for eng in ("CE2", "CF", "FC", "DB"):
    p = f"/tmp/eccdiff_{eng}_region_table.tsv"
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r); ix = {c: i for i, c in enumerate(h)}
        rows = list(r)
    hit = exact = 0
    for x in rows:
        ch = x[ix["chrom"]]; s = int(x[ix["start"]]); e = int(x[ix["end"]])
        blocks = merged.get(ch)
        if not blocks:
            continue
        lo, hi = 0, len(blocks)
        while lo < hi:
            mid = (lo + hi) // 2
            if blocks[mid][1] <= s:
                lo = mid + 1
            else:
                hi = mid
        if lo < len(blocks) and blocks[lo][0] < e:
            hit += 1
        if any(b[0] == s and b[1] == e for b in blocks):
            exact += 1
    print(f"{eng}\t{len(rows)}\t{hit}\t{exact}\t{hit/len(rows) if rows else 0:.6f}")
