#!/usr/bin/env bash
# Compute only the S3 ATAC matrices needed by 01_plot (2 kb) and 04_combined (1 kb).
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC
ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC_S3}"
cd "${ROOT}"
mkdir -p work/matrix work/points

for k in Triticum_aestivum Oryza_sativa; do
  for ref in start end; do
    pts="work/points/${k}_${ref}.bed"
    sub="work/points/${k}_${ref}_sub10000.bed"
    if [[ ! -s "${sub}" ]]; then
      bedtools sample -i "${pts}" -n 10000 -seed 42 > "${sub}" 2>/dev/null || head -n 10000 "${pts}" > "${sub}"
    fi
  done
done

run_task () {
  local k="$1" tag="$2" regions="$3" win="$4"
  local out="work/matrix/${k}_${tag}"
  if [[ -s "${out}.gz" && -s "${out}.tab.gz" ]]; then
    echo "[skip] ${k} ${tag}"
    return 0
  fi
  local n
  n=$(wc -l < "${regions}")
  if [[ "${n}" -lt 100 ]]; then echo "[skip] ${k} ${tag} n=${n}"; return 0; fi
  mapfile -t BWS < <(awk -F'\t' -v k="${k}" '$1==k{print $4}' config/atac_samples.tsv)
  computeMatrix reference-point --referencePoint center \
    -S "${BWS[@]}" -R "${regions}" \
    -b "${win}" -a "${win}" --binSize "$([[ "${win}" == 1000 ]] && echo 20 || echo 50)" \
    --sortRegions no --missingDataAsZero --numberOfProcessors 6 \
    -o "${out}.gz" --outFileNameMatrix "${out}.tab" > /dev/null
  gzip -f "${out}.tab"
  echo "[ok] ${k} ${tag} n=${n}"
}
export -f run_task

# task list: key tag regions window
{
  for ref in start end; do
    echo "Triticum_aestivum ${ref}_all work/points/Triticum_aestivum_${ref}_sub10000.bed 2000"
    echo "Triticum_aestivum ${ref}_all_1k work/points/Triticum_aestivum_${ref}_sub10000.bed 1000"
    echo "Oryza_sativa ${ref}_all work/points/Oryza_sativa_${ref}_sub10000.bed 2000"
    echo "Oryza_sativa ${ref}_all_1k work/points/Oryza_sativa_${ref}_sub10000.bed 1000"
  done
  echo "Oryza_sativa bp_all work/subsample/Oryza_sativa_all.bed 2000"
} | xargs -n 4 -P 3 bash -c 'run_task "$0" "$1" "$2" "$3"'
echo "[matrices needed] done"
