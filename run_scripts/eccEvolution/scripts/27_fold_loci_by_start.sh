#!/bin/bash
# 按 (genome_key, chrom, start) 折叠 orthogroup_ecc_loci.tsv.gz
# 输入列: 1 orthogroup, 2 genome_key, 4 chrom, 5 start, 6 end, 8 strand,
#         10 source_type, 18 conservation_class, 19 n_species_support
# 方式: 抽出轻量列 -> sort 按 (key, end) -> awk 流式聚合（低内存）

OUT=/home/siyangming/PlanteccDNADB/eccEvolution/out/orthogroup_ecc_loci_folded_by_start.tsv
IN=/home/siyangming/PlanteccDNADB/eccEvolution/out/orthogroup_ecc_loci.tsv.gz
TMP=/tmp/ecc_loci_light.tsv

zcat "$IN" | awk -F'\t' -v OFS='\t' '
NR==1 { next }
{
  key = $2 "|" $4 "|" sprintf("%012d", $5)
  print key, $5, $6, $8, $10, $1, $18, $19
}' > "$TMP"

export LC_ALL=C
sort -t$'\t' -k1,1 -k3,3n "$TMP" > "$TMP.sorted"

awk -F'\t' -v OFS='\t' '
function flush() {
  if (cur == "") return
  split(cur, ka, "|")
  print ka[1], ka[2], ka[3]+0, n, min_end, max_end, max_end - ka[3] + 1, \
        ends, strs, cc, sup, n_og, ogs, srcs
  cur = ""
}
NR == 1 {
  print "genome_key", "chrom", "start", "n_variants", "min_end", "max_end", \
        "span_bp", "ends", "strands", "conservation_class", \
        "max_n_species_support", "n_orthogroups", "orthogroups", "sources"
}
{
  key=$1; start=$2; end=$3+0; strand=$4; src=$5; og=$6; cls=$7; sp=$8+0
  if (key != cur) {
    flush()
    cur = key
    n = 0; ends = ""; strs = ""
    n_og = 0; ogs = ""; srcs = ""
    cc = "NA"; cc_pri = 0; sup = 0
    min_end = end; max_end = end
  }
  n++
  if (!((key "|" end) in seen_end)) {           # 组内 end 已按数值升序
    seen_end[key "|" end] = 1
    if (ends == "") { ends = end; min_end = end } else ends = ends ";" end
    if (end > max_end) max_end = end
    if (end < min_end) min_end = end
  }
  if (!((key "|" strand) in seen_str)) {
    seen_str[key "|" strand] = 1
    if (strs == "") strs = strand; else strs = strs ";" strand
  }
  if (cls == "conserved" && cc_pri < 3) { cc_pri = 3; cc = "conserved" }
  else if (cls == "species_specific" && cc_pri < 2) { cc_pri = 2; cc = "species_specific" }
  if (sp > sup) sup = sp
  if (!((key "|" og) in seen_og)) {
    seen_og[key "|" og] = 1
    if (ogs == "") ogs = og; else ogs = ogs ";" og
    n_og++
  }
  if (!((key "|" src) in seen_src)) {
    seen_src[key "|" src] = 1
    if (srcs == "") srcs = src; else srcs = srcs ";" src
  }
}
END {
  flush()
}' "$TMP.sorted" > "$OUT"

rm -f "$TMP" "$TMP.sorted"

echo "行数(含表头): $(wc -l < "$OUT")"
echo "单转录本: $(awk -F'\t' 'NR>1 && $4==1' "$OUT" | wc -l)"
echo "多转录本: $(awk -F'\t' 'NR>1 && $4>1' "$OUT" | wc -l)"
echo "多转录本组行数合计: $(awk -F'\t' 'NR>1 && $4>1 {s+=$4} END {print s}' "$OUT")"
echo "mixed strand 组: $(awk -F'\t' 'NR>1 && $9 ~ /;/' "$OUT" | wc -l)"
gzip -f "$OUT"
echo "输出: ${OUT}.gz"
