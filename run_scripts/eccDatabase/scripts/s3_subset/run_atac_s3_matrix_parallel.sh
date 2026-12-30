#!/usr/bin/env bash
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC
ROOT=/home/siyangming/PlanteccDNADB/eccATAC_S3
cd "$ROOT"
TAGS=(all promoter_TSS UTR5 exon intron UTR3 TTS Intergenic)
KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
mkdir -p work/matrix
run_one () {
  k="$1"; tag="$2"
  f="work/bpclass/${k}_${tag}.bed"
  [[ -s "$f" ]] || { echo "[skip] ${k} ${tag} no bed"; return 0; }
  n=$(wc -l < "$f")
  if [[ "$n" -lt 100 ]]; then echo "[skip] ${k} ${tag} n=${n}"; return 0; fi
  mapfile -t BWS < <(awk -F'\t' -v k="$k" '$1==k{print $4}' config/atac_samples.tsv)
  out="work/matrix/${k}_bpc_${tag}"
  computeMatrix reference-point --referencePoint center \
    -S "${BWS[@]}" -R "$f" \
    -b 2000 -a 2000 --binSize 50 --sortRegions no --missingDataAsZero \
    --numberOfProcessors 4 -o "${out}.gz" --outFileNameMatrix "${out}.tab" > /dev/null
  gzip -f "${out}.tab"
  echo "[ok] ${k} ${tag} n=${n}"
}
export -f run_one
for k in "${KEYS[@]}"; do for tag in "${TAGS[@]}"; do echo "$k $tag"; done; done | xargs -n 2 -P 8 bash -c 'run_one "$0" "$1"'
echo "[parallel] done"
