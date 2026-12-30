#!/usr/bin/env bash
# Run HOMER annotatePeaks.pl on the original raw63 GTF for all nuclear loci.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DATA_ROOT="${ECC_DATA_ROOT:-/home/siyangming/PlanteccDNADB/eccAnnotation}"
if [[ ! -d "${DATA_ROOT}" ]]; then DATA_ROOT="$(cd "${HERE}/.." && pwd)"; fi
REF_MAP="${ECC_CONFIG:-${DATA_ROOT}/config}/reference_map.tsv"
WORK="${ECC_WORK_DIR:-${DATA_ROOT}/work}"
OUT="${ECC_OUT_DIR:-${DATA_ROOT}/out}"
ECC_ENV_DIR="${ECC_ENV_DIR:-${HOME}/miniforge3/envs/eccAnnotation}"
export PATH="${ECC_ENV_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${ECC_ENV_DIR}/lib:${LD_LIBRARY_PATH:-}"
SMOKE_N="${SMOKE_N:-500}"
CHUNK_LINES="${CHUNK_LINES:-500000}"
JOBS="${JOBS:-8}"

if [[ -x "${HOMER_BIN:-}" ]]; then
  command -v annotatePeaks.pl >/dev/null || export PATH="$(dirname "${HOMER_BIN}"):${PATH}"
fi
command -v annotatePeaks.pl >/dev/null || { echo "annotatePeaks.pl not found (ECC_ENV_DIR=${ECC_ENV_DIR})"; exit 1; }

RAW="${WORK}/raw63_annotation"
mkdir -p "${RAW}/homer" "${RAW}/smoke"

lookup_flag() {
  local gkey="$1"
  awk -F'\t' -v k="$gkey" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h["gene_flag"]; exit}' "${REF_MAP}"
}

run_one_bed() {
  local bed="$1" fa="$2" gene="$3" flag="$4" out="$5"
  annotatePeaks.pl "${bed}" "${fa}" ${flag} "${gene}" > "${out}"
}

KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  mapfile -t KEYS < <(ls "${RAW}/beds"/*.bed 2>/dev/null | xargs -n1 basename | sed 's/\.bed$//' | sort)
fi

for gkey in "${KEYS[@]}"; do
  bed="${RAW}/beds/${gkey}.bed"
  fa="${RAW}/refs/${gkey}/genome.fa"
  gene="${RAW}/refs/${gkey}/genes.gtf"
  flag="$(lookup_flag "${gkey}")"
  [[ -n "${flag}" ]] || flag="-gtf"
  if [[ ! -s "${bed}" || ! -e "${fa}" || ! -s "${gene}" ]]; then
    echo "[14] ERROR missing raw63 refs for ${gkey}" >&2
    exit 1
  fi

  if [[ "${SKIP_SMOKE:-0}" != "1" ]]; then
    smoke_bed="${RAW}/smoke/${gkey}.bed"
    smoke_out="${RAW}/smoke/${gkey}.homer.txt"
    head -n "${SMOKE_N}" "${bed}" > "${smoke_bed}"
    echo "[14] smoke ${gkey} n=$(wc -l < "${smoke_bed}")"
    run_one_bed "${smoke_bed}" "${fa}" "${gene}" "${flag}" "${smoke_out}"
    head -n 1 "${smoke_out}" | grep -q "Annotation" || { echo "[14] ERROR smoke output lacks Annotation for ${gkey}" >&2; exit 1; }
    [[ $(wc -l < "${smoke_out}") -gt 1 ]] || { echo "[14] ERROR empty smoke annotation for ${gkey}" >&2; exit 1; }
  fi

  nlines=$(wc -l < "${bed}")
  final="${RAW}/homer/${gkey}.txt"
  if [[ "${nlines}" -le "${CHUNK_LINES}" ]]; then
    echo "[14] raw63 HOMER ${gkey} lines=${nlines}"
    run_one_bed "${bed}" "${fa}" "${gene}" "${flag}" "${final}"
  else
    echo "[14] raw63 HOMER chunked ${gkey} lines=${nlines} chunk=${CHUNK_LINES} jobs=${JOBS}"
    chunk_dir="${RAW}/homer/chunks_${gkey}"
    rm -rf "${chunk_dir}"
    mkdir -p "${chunk_dir}"
    split -l "${CHUNK_LINES}" -d -a 4 --additional-suffix=.bed "${bed}" "${chunk_dir}/part_"
    ls "${chunk_dir}"/part_*.bed | sort | xargs -n1 -P "${JOBS}" -I{} bash -c '
      bed="$1"; fa="$2"; gene="$3"; flag="$4"
      out="${bed%.bed}.homer.txt"
      annotatePeaks.pl "$bed" "$fa" $flag "$gene" > "$out"
    ' _ {} "${fa}" "${gene}" "${flag}"
    first=1
    : > "${final}"
    for f in $(ls "${chunk_dir}"/part_*.homer.txt | sort); do
      if [[ "${first}" -eq 1 ]]; then
        cat "${f}" >> "${final}"
        first=0
      else
        tail -n +2 "${f}" >> "${final}"
      fi
    done
  fi
  echo "[14] wrote ${final} rows=$(wc -l < "${final}")"
done
