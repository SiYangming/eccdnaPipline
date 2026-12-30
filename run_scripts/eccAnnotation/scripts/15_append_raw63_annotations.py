#!/usr/bin/env python3
"""Append raw63 GTF HOMER annotation columns onto eccAnnotation merged tables.

Preserves every existing column/annotation and adds 8 prefixed columns:
  raw63_Annotation, raw63_Detailed Annotation, raw63_Distance to TSS,
  raw63_Nearest PromoterID, raw63_Gene Name, raw63_Gene Alias,
  raw63_Gene Description, raw63_Gene Type
Only genome keys with an original *.63.gtf(.gz) receive values; others are blank.
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    HOMER_COLS,
    INPUT_DIR,
    OUT,
    WORK,
    load_reference_map,
    parse_organelle_chroms,
    resolve_genome_key,
)
from importlib import util as importlib_util

RAW_DIR = WORK / "raw63_annotation"
RAW63_COLS = [f"raw63_{c}" for c in HOMER_COLS]
# Flexible HOMER header aliases
ALIASES = {
    "Gene Alias": ("Gene Alias", "Gene Aliases"),
    "Gene Aliases": ("Gene Alias", "Gene Aliases"),
}


def import_raw63_keys(refmap: dict) -> set[str]:
    p = Path(__file__).resolve().parent / "13_prepare_raw63.py"
    spec = importlib_util.spec_from_file_location("prepare_raw63_mod", p)
    mod = importlib_util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return set(mod.raw63_keys(refmap))


def norm_strand(s: str) -> str:
    return s if s in ("+", "-") else "."


def build_cache(gkey: str) -> Path | None:
    """Join BED loci with HOMER raw63 output by PeakID/uid, then sort by coord."""
    bed = RAW_DIR / "beds" / f"{gkey}.bed"
    homer = RAW_DIR / "homer" / f"{gkey}.txt"
    if not bed.exists() or not homer.exists():
        print(f"[15] missing bed/homer for {gkey}", flush=True)
        return None
    cache_dir = RAW_DIR / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache = cache_dir / f"{gkey}.raw63.tsv.gz"
    tmp = cache.with_suffix(cache.suffix + f".tmp.{os.getpid()}")
    tmp_dir = RAW_DIR / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    work = tmp_dir / f"{gkey}.cache_build"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    sort_common = ["-S", "4G", "--parallel", "8", "-T", str(tmp_dir)]

    try:
        with open(homer) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            idx = {}
            for target in HOMER_COLS:
                names = ALIASES.get(target, (target,))
                found = -1
                for name in names:
                    if name in header:
                        found = header.index(name)
                        break
                if found < 0:
                    for i, h in enumerate(header):
                        if any(h.strip().startswith(n) for n in names):
                            found = i
                            break
                idx[target] = found
            missing = [k for k, v in idx.items() if v < 0]
            if missing:
                print(f"[15] WARN {gkey}: HOMER header lacks {missing}; filling blank", flush=True)
            homer_tsv = work / "homer_by_uid.tsv"
            n_h = 0
            with open(homer_tsv, "w") as fo:
                for line in fh:
                    hp = line.rstrip("\n").split("\t")
                    if not hp or not hp[0]:
                        continue
                    vals = [hp[idx[c]] if idx[c] >= 0 and idx[c] < len(hp) else "" for c in HOMER_COLS]
                    fo.write(hp[0] + "\t" + "\t".join(vals) + "\n")
                    n_h += 1
                    if n_h % 2_000_000 == 0:
                        print(f"[15] {gkey} homer parsed={n_h:,}", flush=True)

        bed_uid = work / "bed_by_uid.tsv"
        n_b = 0
        with open(bed) as fi, open(bed_uid, "w") as fo:
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if len(p) < 5:
                    continue
                fo.write(f"{p[3]}\t{p[0]}\t{p[1]}\t{p[2]}\t{p[5] if len(p) > 5 else '.'}\n")
                n_b += 1
        print(f"[15] {gkey}: bed_rows={n_b:,} homer_rows={n_h:,}; sorting for uid join", flush=True)

        bed_s = work / "bed_by_uid.sorted.tsv"
        homer_s = work / "homer_by_uid.sorted.tsv"
        with open(bed_s, "w") as fo:
            subprocess.check_call(["sort", "-t", "\t", "-k1,1", *sort_common, str(bed_uid)], stdout=fo, env=env)
        with open(homer_s, "w") as fo:
            subprocess.check_call(["sort", "-t", "\t", "-k1,1", *sort_common, str(homer_tsv)], stdout=fo, env=env)
        for p in (bed_uid, homer_tsv):
            p.unlink()

        joined = work / "joined.tsv"
        # left join: keep every BED uid; missing HOMER rows get empty annotation values
        fields = ["1.1", "1.2", "1.3", "1.4", "1.5"] + [f"2.{i}" for i in range(2, 2 + len(HOMER_COLS))]
        with open(joined, "w") as fo:
            subprocess.check_call(
                ["join", "-t", "\t", "-a", "1", "-e", "", "-o", ",".join(fields), str(bed_s), str(homer_s)],
                stdout=fo, env=env,
            )
        # reorder to chrom,start,end,strand,uid,vals... and sort by coordinate
        coord_in = work / "cache_coord_input.tsv"
        with open(joined) as fi, open(coord_in, "w") as fo:
            for line in fi:
                p = line.rstrip("\n").split("\t")
                if len(p) < 5 + len(HOMER_COLS):
                    p += [""] * (5 + len(HOMER_COLS) - len(p))
                uid, chrom, start, end, strand = p[:5]
                fo.write("\t".join([chrom, start, end, strand, uid] + p[5:5 + len(HOMER_COLS)]) + "\n")
        joined.unlink()

        coord_sorted = work / "cache_coord_sorted.tsv"
        with open(coord_sorted, "w") as fo:
            subprocess.check_call(
                ["sort", "-t", "\t", "-k1,1", "-k2,2n", "-k3,3n", *sort_common, str(coord_in)],
                stdout=fo, env=env,
            )
        n_out = 0
        with open(coord_sorted) as fi, gzip.open(tmp, "wt", newline="", compresslevel=3) as fo:
            fo.write("\t".join(["chrom", "start", "end", "strand", "uid"] + RAW63_COLS) + "\n")
            for line in fi:
                fo.write(line)
                n_out += 1
        if n_out != n_b:
            raise SystemExit(f"[15] {gkey}: joined rows={n_out} != bed_rows={n_b}")
        os.replace(tmp, cache)
        print(f"[15] built cache {cache} rows={n_out:,}", flush=True)
        return cache
    finally:
        shutil.rmtree(work, ignore_errors=True)


class Raw63Reader:
    def __init__(self, path: Path):
        self.fh = gzip.open(path, "rt")
        header = self.fh.readline().rstrip("\n").split("\t")
        self.idx = {c: i for i, c in enumerate(header)}
        self.col_idx = [self.idx.get(c, -1) for c in RAW63_COLS]
        self.next_item = self._read()
        self.last_coord = None
        self.last_matches = []
        self.last_strand = None
        self.last_pick = None

    def _read(self):
        line = self.fh.readline()
        if not line:
            return None
        p = line.rstrip("\n").split("\t")
        try:
            coord = (p[self.idx["chrom"]], int(p[self.idx["start"]]), int(p[self.idx["end"]]))
        except (ValueError, IndexError):
            return self._read()
        strand = p[self.idx.get("strand", 3)] if self.idx.get("strand", 3) < len(p) else "."
        vals = [p[j] if 0 <= j < len(p) else "" for j in self.col_idx]
        return coord, strand, vals

    def get(self, coord, strand):
        if coord == self.last_coord and strand == self.last_strand:
            return self.last_pick
        if coord == self.last_coord:
            matches = self.last_matches
        else:
            while self.next_item is not None and self.next_item[0] < coord:
                self.next_item = self._read()
            matches = []
            while self.next_item is not None and self.next_item[0] == coord:
                matches.append((self.next_item[1], self.next_item[2]))
                self.next_item = self._read()
            self.last_coord = coord
            self.last_matches = matches
            self.last_strand = None
        pick = None
        for st, vals in matches:
            if st == strand:
                pick = vals
                break
        if pick is None and matches:
            for st, vals in matches:
                if st == ".":
                    pick = vals
                    break
            if pick is None:
                pick = matches[0][1]
        self.last_strand = strand
        self.last_pick = pick
        return pick

    def close(self):
        self.fh.close()


def append_table(
    input_path: Path,
    output_path: Path,
    refmap: dict,
    raw_keys: set[str],
    organelle_map: dict,
    compresslevel: int = 1,
) -> dict:
    readers: dict[str, Raw63Reader | None] = {}
    summary = defaultdict(lambda: {"total": 0, "matched": 0, "blank": 0, "not_raw63": 0})
    tmp = output_path.with_suffix(output_path.suffix + f".tmp.{os.getpid()}")
    with gzip.open(input_path, "rt") as fin, gzip.open(tmp, "wt", newline="", compresslevel=compresslevel) as fout:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        # if raw63 cols already present, replace them in place (avoid duplicates)
        existing_raw = [c for c in header if c.startswith("raw63_")]
        if existing_raw:
            keep_idx = [i for i, c in enumerate(header) if not c.startswith("raw63_")]
            header = [header[i] for i in keep_idx]
            idx = {c: i for i, c in enumerate(header)}
        else:
            keep_idx = list(range(len(header)))
        out_header = header + RAW63_COLS
        fout.write("\t".join(out_header) + "\n")
        last_coord = {}
        fast_dedup = (
            not existing_raw
            and len(header) >= 6
            and header[:6] == ["species", "haplotype", "chrom", "start", "end", "strand"]
        )
        for row_no, line in enumerate(fin, start=1):
            if row_no % 2_000_000 == 0:
                print(f"[15] {input_path.name} rows={row_no:,}", flush=True)
            if fast_dedup:
                f6 = line.rstrip("\n").split("\t", 6)
                if len(f6) < 6:
                    fout.write(line if line.endswith("\n") else line + "\n")
                    continue
                species = f6[0].strip()
                hap = f6[1].strip()
                chrom = f6[2].strip()
                try:
                    start = int(float(f6[3]))
                    end = int(float(f6[4]))
                except (ValueError, TypeError):
                    fout.write(line.rstrip("\n") + "\t" + "\t".join([""] * len(RAW63_COLS)) + "\n")
                    continue
                strand = norm_strand(f6[5].strip())
                raw_line = line.rstrip("\n")
            else:
                f = line.rstrip("\n").split("\t")
                if len(f) < len(idx):
                    f += [""] * (len(idx) - len(f))
                if keep_idx != list(range(len(header))):
                    f = [f[i] if i < len(f) else "" for i in keep_idx]
                species = f[idx["species"]].strip() if "species" in idx else ""
                hap = f[idx["haplotype"]].strip() if "haplotype" in idx else "NA"
                chrom = f[idx["chrom"]].strip() if "chrom" in idx else ""
                try:
                    start = int(float(f[idx["start"]]))
                    end = int(float(f[idx["end"]]))
                except (ValueError, KeyError, TypeError):
                    vals = [""] * len(RAW63_COLS)
                    fout.write("\t".join(f + vals) + "\n")
                    continue
                strand = norm_strand(f[idx["strand"]].strip()) if "strand" in idx else "."
                raw_line = None
            gkey = resolve_genome_key(species, hap, chrom)
            vals = None
            if gkey and gkey in raw_keys and chrom not in organelle_map.get(gkey, set()):
                if gkey not in readers:
                    cp = RAW_DIR / "cache" / f"{gkey}.raw63.tsv.gz"
                    readers[gkey] = Raw63Reader(cp) if cp.exists() else None
                rd = readers[gkey]
                if rd is not None:
                    coord = (chrom, start, end)
                    prev = last_coord.get(gkey)
                    if prev is not None and coord < prev:
                        raise SystemExit(f"{gkey}: table not coordinate-sorted at {coord} after {prev}")
                    last_coord[gkey] = coord
                    vals = rd.get(coord, strand)
                    if vals is not None:
                        summary[(gkey)]["matched"] += 1
                    else:
                        summary[(gkey)]["blank"] += 1
                        vals = [""] * len(RAW63_COLS)
                else:
                    vals = [""] * len(RAW63_COLS)
                    summary[gkey]["blank"] += 1
            else:
                vals = [""] * len(RAW63_COLS)
                if gkey:
                    if gkey in raw_keys:
                        summary[gkey]["blank"] += 1
                    else:
                        summary[gkey]["not_raw63"] += 1
            if gkey:
                summary[gkey]["total"] += 1
            if fast_dedup:
                fout.write(raw_line + "\t" + "\t".join(vals) + "\n")
            else:
                fout.write("\t".join(f + vals) + "\n")
    for r in readers.values():
        if r is not None:
            r.close()
    os.replace(tmp, output_path)
    print(f"[15] wrote {output_path}", flush=True)
    return summary


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", default=str(OUT))
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--input", default=None, help="single custom input table (e.g. S3 annotated table)")
    ap.add_argument("--output", default=None, help="single custom output table")
    ap.add_argument("--summary-out", default=None, help="optional summary TSV path")
    ap.add_argument("--build-cache-only", action="store_true")
    ap.add_argument("--force-cache", action="store_true")
    ap.add_argument("--genome-key", nargs="*", default=None)
    args = ap.parse_args()
    refmap = load_reference_map()
    raw_keys = import_raw63_keys(refmap)
    if args.genome_key:
        raw_keys = {k for k in raw_keys if k in args.genome_key}
    if args.build_cache_only:
        for gk in sorted(raw_keys):
            build_cache(gk)
        return 0
    # build only missing/stale caches unless forced
    for gk in sorted(raw_keys):
        cp = RAW_DIR / "cache" / f"{gk}.raw63.tsv.gz"
        bed = RAW_DIR / "beds" / f"{gk}.bed"
        homer = RAW_DIR / "homer" / f"{gk}.txt"
        need = args.force_cache or not cp.exists()
        if not need and (bed.exists() or homer.exists()):
            src_m = max(
                bed.stat().st_mtime if bed.exists() else 0,
                homer.stat().st_mtime if homer.exists() else 0,
            )
            if src_m > cp.stat().st_mtime:
                need = True
        if need:
            build_cache(gk)
    organelle_map = {gk: parse_organelle_chroms(r.get("organelle_chroms", "")) for gk, r in refmap.items()}
    if args.input:
        if not args.output:
            raise SystemExit("--output required with --input")
        summary = append_table(Path(args.input), Path(args.output), refmap, raw_keys, organelle_map)
    else:
        input_dir = Path(args.input_dir)
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        summary = defaultdict(lambda: {"total": 0, "matched": 0, "blank": 0, "not_raw63": 0})
        for name in ("eccDNA_all_engines_dedup_annotated.tsv.gz", "eccDNA_all_engines_multiseg_segments_annotated.tsv.gz"):
            s = append_table(input_dir / name, out_dir / name, refmap, raw_keys, organelle_map)
            for k, v in s.items():
                for f in ("total", "matched", "blank", "not_raw63"):
                    summary[k][f] += v.get(f, 0)
    out_summary = Path(args.summary_out) if args.summary_out else (RAW_DIR / "raw63_annotation_summary.tsv")
    with open(out_summary, "w") as fh:
        fh.write("genome_key\ttotal_rows\tmatched_raw63\tblank_raw63\tnot_raw63\n")
        for gk in sorted(summary):
            v = summary[gk]
            fh.write(f"{gk}\t{v.get('total',0)}\t{v.get('matched',0)}\t{v.get('blank',0)}\t{v.get('not_raw63',0)}\n")
    print(f"[15] wrote {out_summary}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
