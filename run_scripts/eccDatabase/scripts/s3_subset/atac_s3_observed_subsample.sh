#!/usr/bin/env bash
# Build S3 observed breakpoint overlap table and deterministic subsamples.
# Mirrors steps 3-4 of 05_overlap.sh on the S3 breakpoint set.
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC_S3}"
cd "${ROOT}"
KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
NSUB=20000
mkdir -p work/overlap work/subsample

run_key () {
  local k="$1"
  local peaks
  peaks=$(awk -F'\t' -v k="${k}" '$1==k{print $3}' config/species_map.tsv)
  local bp="work/breakpoints/${k}.bed"
  echo "[s3_obs] ${k}: start"
  : > "work/overlap/${k}_observed.tsv"
  printf "genome_key\twindow_spec\tecc_class\tn_bp\tn_hit\tobs_frac\n" >> "work/overlap/${k}_observed.tsv"
  for spec in 100 250 500 1000; do
    local w="work/windows/${k}_${spec}.bed"
    awk -F'\t' -v k="${k}" -v s="${spec}" -v OFS='\t' '
      NR==FNR {tot[$8]++; next}
      {hit[$NF]++}
      END {
        n=0; h=0
        for(c in tot) {
          printf "%s\t%s\t%s\t%d\t%d\t%.6f\n", k, s, c, tot[c], hit[c]+0, (hit[c]+0)/tot[c]
          n += tot[c]; h += hit[c]+0
        }
        printf "%s\t%s\tall\t%d\t%d\t%.6f\n", k, s, "all", n, h, h/n
      }
    ' "${w}" <(bedtools intersect -u -a "${w}" -b "${peaks}" | cut -f8) \
      >> "work/overlap/${k}_observed.tsv"
    echo "[s3_obs] ${k}: observed ${spec} done"
  done
  for cls in all single_source multi_copy multi_source; do
    local out="work/subsample/${k}_${cls}.bed"
    if [[ "${cls}" == "all" ]]; then
      bedtools sample -i "${bp}" -n "${NSUB}" -seed 42 > "${out}" 2>/dev/null || cp "${bp}" "${out}"
    else
      local n
      n=$(awk -F'\t' -v c="${cls}" '$8==c' "${bp}" | wc -l)
      if [[ "${n}" -eq 0 ]]; then continue; fi
      awk -F'\t' -v c="${cls}" '$8==c' "${bp}" > "${out}.tmp"
      bedtools sample -i "${out}.tmp" -n "${NSUB}" -seed 42 > "${out}" 2>/dev/null || cp "${out}.tmp" "${out}"
      rm -f "${out}.tmp"
    fi
    echo "[s3_obs] ${k}: subsample ${cls} = $(wc -l < "${out}")"
  done
  echo "[s3_obs] ${k}: done"
}
export -f run_key
for k in "${KEYS[@]}"; do
  run_key "${k}" > "work/logs/05_s3_${k}.log" 2>&1 &
done
wait
echo "[s3_obs] all done"
