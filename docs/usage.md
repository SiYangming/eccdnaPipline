# eccdnaPipline: Usage

## Introduction

**eccdnaPipline** is a Nextflow pipeline for the identification of extrachromosomal circular DNA (eccDNA) in eukaryotic cells. It processes:

- **Short-read** data: Illumina WGS, ATAC-seq or Circle-Seq (FASTQ or pre-aligned BAM).
- **Long-read** data: PacBio HiFi / CLR and Oxford Nanopore (ONT) reads, including RCA, T7/enriched, CIDER-Seq and long-read WGS background.
- **Mixed samplesheets**: a single table may contain Illumina, PacBio and ONT rows; each row is routed independently.

How a row is routed (see [Routing model](#routing-model)):

| `platform`       | `assay`            | `datatype` | What runs                                                                                                                     |
| ---------------- | ------------------ | ---------- | ----------------------------------------------------------------------------------------------------------------------------- |
| `illumina`       | `wgs`              | `gdna`     | BWA alignment → `REFERENCE_MODE` + `GDNA_ANALYSIS` (mosdepth; Manta SV, CNVkit CNV, bcftools SNV)                             |
| `illumina`       | `circleseq`        | `eccdna`   | `ECCDNA_MODE` (Circle-Map + mosdepth) + any `--circle_identifier`                                                             |
| `pacbio` / `ont` | `wgs`              | `gdna`     | Long-read preprocessing → `LONG_READ_REFERENCE` + `GDNA_ANALYSIS` (minimap2, mosdepth; Sniffles SV, CNVpytor CNV, Clair3 SNV) |
| `pacbio` / `ont` | `rca` / `enriched` | `eccdna`   | Long-read preprocessing → engines from `--long_read_identifier`                                                               |
| `pacbio` / `ont` | `ciderseq`         | `eccdna`   | Long-read preprocessing → CIDER-Seq2 (when `ciderseq` in `--long_read_identifier`)                                            |

> Tools such as `circle_map_realign`, `circle_map_repeats`, `circle_finder`, `circexplorer2` and `find_circ` work best with ATAC-seq or Circle-Seq data. `ampliconarchitect` requires WGS data. The pipeline is recommended for Circle-Seq or WGS data; use ATAC-seq with caution due to false positives.

## Samplesheet input

Specify the samplesheet with `--input` and the input format with `--input_format`:

```bash
--input '[path to samplesheet file]' --input_format FASTQ
```

`--input_format` is mandatory and must be uppercase: `FASTQ` or `BAM`.

### Short-read FASTQ

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,data_type
circdna_1,circdna_1_R1.fastq.gz,circdna_1_R2.fastq.gz,eccDNA
circdna_2,circdna_2_R1.fastq.gz,circdna_2_R2.fastq.gz,eccDNA
control_gDNA,control_gDNA_R1.fastq.gz,control_gDNA_R2.fastq.gz,gDNA
```

| Column                      | Required | Description                                                                                        |
| --------------------------- | -------- | -------------------------------------------------------------------------------------------------- |
| `sample`                    | yes      | Sample identifier. Spaces are converted to underscores (`_`).                                      |
| `fastq_1`                   | yes      | Full path to R1 FASTQ (gzipped, `.fastq.gz` / `.fq.gz`).                                           |
| `fastq_2`                   | —        | Full path to R2 FASTQ (paired-end); leave empty for single-end.                                    |
| `data_type` (or `datatype`) | —        | `eccDNA` / `gDNA` (case-insensitive); defaults to `eccdna`.                                        |
| `lane`                      | —        | Lane/replicate identifier (merged via `CAT_FASTQ`).                                                |
| `platform`                  | —        | `illumina` (default for short-read rows).                                                          |
| `assay`                     | —        | Defaults: `gdna → wgs`, `eccdna → circleseq`.                                                      |
| `pair`                      | —        | Study/control pairing key used by ECCsplorer (eccDNA ↔ gDNA).                                     |
| `read_type`                 | —        | `pe` (default when `fastq_2` present) or `se`.                                                     |
| `enrichment`                | —        | `none` / `circleseq` / `mobilome` / `ciderseq` / `t7` / `exov` / `other` (annotation only).        |
| `eccsplorer_role`           | —        | `treatment` / `control`; used with `--eccsplorer_control_from_eccdna` for clu/all control pairing. |

An example is provided in [assets/samplesheet.csv](../assets/samplesheet.csv).

### Short-read BAM

```csv title="samplesheet.csv"
sample,bam
circdna_1,circdna_1.bam
circdna_2,circdna_2.bam
```

| Column   | Description                                         |
| -------- | --------------------------------------------------- |
| `sample` | Custom sample name.                                 |
| `bam`    | Full path to an aligned Illumina BAM file (`.bam`). |

BAM input skips trimming and alignment; the BAM is sorted with `SAMTOOLS_SORT` and then passed to the selected branches. An example is provided in [assets/samplesheet_bam.csv](../assets/samplesheet_bam.csv).

### Multiple runs of the same sample

Rows with the same `sample` name are grouped and concatenated with `CAT_FASTQ` before downstream analysis:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L003_R1_001.fastq.gz,AEG588A1_S1_L003_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L004_R1_001.fastq.gz,AEG588A1_S1_L004_R2_001.fastq.gz
```

### Long-read and mixed samplesheets

Long-read rows carry per-row routing columns. A row is treated as long-read when `platform` is `pacbio` or `ont`.

```csv title="samplesheet_long_read.csv"
sample,fastq_1,fastq_2,input_bam,entrypoint,platform,assay,datatype,pair,concatemer,read_type,enrichment
SAMPLE_A,/path/SAMPLE_A.hifi.fastq.gz,,,cleaned_fastq,pacbio,rca,eccdna,STUDY1,true,hifi,circleseq
SAMPLE_B,,,/path/SAMPLE_B.subreads.bam,subreads,pacbio,wgs,gdna,STUDY1,false,hifi,none
SAMPLE_C,/path/SAMPLE_C.fastq.gz,,,cleaned_fastq,ont,rca,eccdna,STUDY2,true,ont,other
SAMPLE_D,/path/SAMPLE_D.fastq.gz,,,cleaned_fastq,pacbio,ciderseq,eccdna,STUDY3,false,clr,ciderseq
```

| Column                  | Description                                                                                                                          |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`                | Sample identifier.                                                                                                                   |
| `fastq_1` / `input_bam` | Path to the long-read FASTQ or raw BAM (one of the two).                                                                             |
| `entrypoint`            | `cleaned_fastq` (already QC'ed FASTQ), `raw_fastq`, `hifi_bam`, or `subreads` (raw PacBio subreads BAM). Defaults to `--entrypoint`. |
| `platform`              | `pacbio` or `ont`.                                                                                                                   |
| `assay`                 | `wgs`, `rca`, `ciderseq`, `enriched` (mandatory for long-read rows; `--assay` can backfill it).                                      |
| `datatype`              | `gdna` or `eccdna`.                                                                                                                  |
| `pair`                  | Study grouping key (nullable).                                                                                                       |
| `concatemer`            | `true` / `false`. Controls TideHunter concatemer handling in `ecc_finder` ONT slim; only allowed when `assay=rca`.                   |
| `read_type`             | `hifi`, `clr`, `ont`, `pe`, `se`. Selects minimap2 preset and Flye mode; `clr` must be written explicitly.                           |
| `enrichment`            | `none`, `circleseq`, `mobilome`, `ciderseq`, `t7`, `exov`, `other` (annotation only).                                                |

Notes:

- `assay=wgs` requires `datatype=gdna` (long-read WGS is background only and never passed to a detection engine).
- `assay=rca` / `enriched` / `ciderseq` require `datatype=eccdna`.
- `concatemer=true` is rejected unless `assay=rca`.
- Ready-made tables in this repository: `samplesheets/circdna_tgs_clean.csv` (master long-read table), `samplesheets/circdnalr_{Species}_long_read.csv` (per-species), `samplesheets/circdna_representative.csv` (31-sample mixed representative set), `samplesheets/ciderseq_prod.csv` (CIDER-Seq2 row).

## Routing model

Routing is validated both in `bin/check_samplesheet.py` and in `workflows/circdna.nf`. Missing optional fields are filled with defaults:

| Field        | Values                                                                   | Role                                                                                                                                    |
| ------------ | ------------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------- |
| `platform`   | `illumina` / `pacbio` / `ont`                                            | Preprocessing chain (per row; mixed tables allowed). If absent, defaults to `illumina`, or the legacy `--protocol` value when provided. |
| `assay`      | `wgs` / `circleseq` / `rca` / `ciderseq` / `enriched`                    | Experimental type → engine set. Short-read defaults: `gdna→wgs`, `eccdna→circleseq`; long-read requires an explicit value or `--assay`. |
| `datatype`   | `gdna` / `eccdna`                                                        | Background (coverage only) vs detection. Defaults to `eccdna`, or `gdna` when `--mode reference`.                                       |
| `pair`       | string, nullable                                                         | Study grouping key. `eccsplorer_clu_slim` joins `illumina×circleseq×eccdna` to `illumina×wgs×gdna` rows sharing the same `pair`.        |
| `concatemer` | `true` / `false`                                                         | Long-read RCA concatemer switch (TideHunter). Default: `true` only for `assay=rca`.                                                     |
| `read_type`  | `hifi` / `clr` / `ont` / `pe` / `se`                                     | minimap2 preset / Flye mode. Long-read default: `ont` for `platform=ont`, `hifi` otherwise.                                             |
| `enrichment` | `none` / `circleseq` / `mobilome` / `ciderseq` / `t7` / `exov` / `other` | Annotation only; never routed on.                                                                                                       |

Valid `platform × assay × datatype` combinations:

- `illumina`: `wgs + gdna`, `circleseq + eccdna` (Illumina RCA must be written as `circleseq`).
- `pacbio` / `ont`: `wgs + gdna`, `rca + eccdna`, `enriched + eccdna`, `ciderseq + eccdna`.

`--mode` is no longer a master switch: it only backfills `datatype` when rows do not specify it (`reference → gdna`, `eccdna → eccdna`).

## Running the pipeline

### Short-read eccDNA detection

```bash
nextflow run main.nf \
    --input samplesheets/circdna_representative.csv \
    --input_format FASTQ \
    --fasta /path/to/reference.fa \
    --outdir results \
    --circle_identifier circexplorer2,circle_finder,circle_map_realign,circle_map_repeats \
    -profile docker
```

Without `--circle_identifier`, eccDNA rows run the default `ECCDNA_MODE` path: BAM preprocessing → `mosdepth` → Circle-Map (`ReadExtractor` → `Realign` + `Repeats`).

`--genome` can be used instead of `--fasta` when the genome is defined in `conf/server.config` (the PlanteccDNADB plant genomes) or `conf/igenomes.config`.

### Long-read detection

```bash
nextflow run main.nf \
    --input samplesheets/circdnalr_Arabidopsis_thaliana_long_read.csv \
    --input_format FASTQ \
    --fasta /path/to/reference.fa \
    --outdir results \
    --long_read_identifier cresil,fled,flye,eccfinder \
    --eccfinder_mode map \
    -profile server
```

Engines (`--long_read_identifier`, comma-separated):

| Identifier     | Engine                                                                     | Applies to                                       |
| -------------- | -------------------------------------------------------------------------- | ------------------------------------------------ | ------ | ------------------------- |
| `cresil`       | CReSIL (trim → identify / identify_wgls → annotate → visualize)            | ONT rows with `assay=rca` or `enriched`          |
| `fled`         | FLED                                                                       | `assay=rca` or `enriched`                        |
| `flye`         | Flye assembly + circular-contig remap (`minimap2 -x asm5`) + collapse + QC | `assay=rca` or `enriched`                        |
| `eccfinder`    | ecc_finder ONT slim (`--eccfinder_mode map                                 | asm                                              | both`) | `assay=rca` or `enriched` |
| `circleseeker` | CircleSeeker (CtcReads-Caller + SplitReads-Caller)                         | `assay=rca`, `concatemer=true`, `read_type=hifi` |
| `ciderseq`     | CIDER-Seq2 (separate → align → deconcat → annotate → phase)                | `assay=ciderseq`                                 |

- Default: `cresil,fled,flye,eccfinder`.
- Use `--long_read_identifier ''` for a WGS-only background table (no engine runs).
- `--eccfinder_mode`: `map` (default), `asm` (adds TideHunter consensus → cd-hit-est → remap), or `both`.

#### CircleSeeker

```bash
nextflow run main.nf \
    --input samplesheets/circdnalr_Alopecurus_myosuroides_long_read.csv \
    --input_format FASTQ --fasta reference.fa --outdir results \
    --long_read_identifier cresil,fled,flye,eccfinder,circleseeker \
    -profile server -c conf/large_genome.config
```

CircleSeeker only runs for rows with `assay=rca`, `concatemer=true` and `read_type=hifi`. Results are written to `results/long_read/circleseeker/<SAMPLE>/`.

#### CIDER-Seq2

CIDER-Seq2 needs a config JSON and its databases:

```bash
nextflow run main.nf \
    --input samplesheets/ciderseq_prod.csv \
    --input_format FASTQ --fasta reference.fa --outdir results \
    --long_read_identifier ciderseq \
    --ciderseq_config <ciderseq_config.json> \
    --ciderseq_blastdb <blastn_db_dir> \
    --ciderseq_align_targets <align_targets_dir> \
    --ciderseq_protein_db <tblastn_db_dir> \
    -profile docker
```

`--ciderseq_align_method` selects the align backend (`minimap2` default, `blastn`, or `muscle`). File paths inside the config are re-resolved by basename inside `--ciderseq_blastdb` / `--ciderseq_align_targets` / `--ciderseq_protein_db`. Each of the five steps is an independent Nextflow process and can be resumed separately. Results go to `results/long_read/ciderseq/<SAMPLE>/{separate,align,deconcat,annotate,phase}/`. With `--ciderseq_host_genome`, deconcatenated monomers are also screened against the host genome with `cs-eccDNA.py` (`results/long_read/ciderseq/<SAMPLE>/eccdna/`).

### Short-read identifiers

| Group     | Identifier                                                            | Tool / subworkflow                                                                                                                                                                                         |
| --------- | --------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Legacy    | `circexplorer2`                                                       | CIRCexplorer2 parse                                                                                                                                                                                        |
| Legacy    | `circle_map_realign` / `circle_map_repeats`                           | Circle-Map realign / repeats                                                                                                                                                                               |
| Legacy    | `circle_finder`                                                       | Circle-Finder                                                                                                                                                                                              |
| Legacy    | `find_circ`                                                           | find_circ (`--noncanonical`, CIRCULAR rows only)                                                                                                                                                           |
| Legacy    | `unicycler`                                                           | Unicycler + Minimap2 (FASTQ only)                                                                                                                                                                          |
| Legacy    | `ampliconarchitect`                                                   | AmpliconSuite / CNVkit (WGS only; needs `--mosek_license_dir`, `--aa_data_repo`, `--reference_build`; `--reference_build` can be any directory name under `--aa_data_repo`, e.g. a custom plant reference) |
| Black-box | `eccsplorer`                                                          | ECCsplorer; gDNA control paired by `pair`                                                                                                                                                                  |
| Black-box | `ecc_finder_map_sr` / `ecc_finder_asm_sr`                             | ecc_finder map/asm for short reads                                                                                                                                                                         |
| Black-box | `ecc_finder_map_ont` / `ecc_finder_asm_ont`                           | ecc_finder map/asm for long reads                                                                                                                                                                          |
| Slim      | `eccsplorer_map_slim` / `eccsplorer_clu_slim` / `eccsplorer_all_slim` | Modular ECCsplorer (segemehl+haarz / RepeatExplorer2 clu / comparative all)                                                                                                                                |
| Slim      | `ecc_finder_map_sr_slim` / `ecc_finder_asm_sr_slim`                   | Modular ecc_finder short-read chain                                                                                                                                                                        |
| Slim      | `ecc_finder_map_ont_slim` / `ecc_finder_asm_ont_slim`                 | Long-read rows only (short-read run exits with an error)                                                                                                                                                   |

### gDNA variant analysis

Rows with `datatype=gdna` never enter eccDNA detection engines. In addition to `mosdepth` coverage they run `GDNA_ANALYSIS`:

| Platform         | SV                         | CNV                                                                                                       | SNV / Indel                          |
| ---------------- | -------------------------- | --------------------------------------------------------------------------------------------------------- | ------------------------------------ |
| `illumina`       | `Manta` (`MANTA_GERMLINE`) | `CNVkit` (`--method wgs`, flat reference)                                                                 | `bcftools mpileup` + `bcftools call` |
| `pacbio` / `ont` | `Sniffles`                 | `CNVpytor` (`importreaddepth → histogram → partition → callcnvs → view`, bin size `--gdna_cnvpytor_bins`) | `Clair3` (model `--clair3_model`)    |

Outputs are written under `results/gdna/<tool>/<sample>/` (see [output.md](output.md#gdna-variant-analysis)).

### Large genomes (chromosomes > ~512 Mb)

`samtools index` / BAI cannot represent coordinates above ~512 Mb. For genomes such as _Triticum aestivum_, _Cryptomeria japonica_, _Alopecurus myosuroides_ or _Tragopogon porrifolius_ hap1, append:

```bash
-c conf/large_genome.config
```

This sets `params.use_csi_index = true` and overrides every `SAMTOOLS_INDEX` instance to emit CSI indexes.

### Profiles

| Profile                                                                                                                                                              | Description                                                                                                                                                                                                                                                  |
| -------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `test`                                                                                                                                                               | CI test profile (small dataset, docker).                                                                                                                                                                                                                     |
| `test_full`                                                                                                                                                          | Full-size test profile.                                                                                                                                                                                                                                      |
| `test_local`                                                                                                                                                         | Local short-read eccDNA test (small resources).                                                                                                                                                                                                              |
| `test_local_gdna`                                                                                                                                                    | Local gDNA / reference-mode test.                                                                                                                                                                                                                            |
| `test_bam_local`                                                                                                                                                     | Local BAM-input test.                                                                                                                                                                                                                                        |
| `test_nanopore_lr`                                                                                                                                                   | ONT long-read test.                                                                                                                                                                                                                                          |
| `test_pacbio_lr`                                                                                                                                                     | PacBio long-read test.                                                                                                                                                                                                                                       |
| `test_lr_wgs`                                                                                                                                                        | Long-read WGS background test.                                                                                                                                                                                                                               |
| `test_mixed_sr` / `test_mixed_assay`                                                                                                                                 | Mixed-samplesheet tests.                                                                                                                                                                                                                                     |
| `test_ciderseq_local`                                                                                                                                                | CIDER-Seq2 local test.                                                                                                                                                                                                                                       |
| `test_AA` / `test_AA_local`                                                                                                                                          | AmpliconArchitect tests (`--aa_data_repo`, `--mosek_license_dir`).                                                                                                                                                                                           |
| `server`                                                                                                                                                             | Production profile: defines the PlanteccDNADB plant genomes (`fasta_base_path`), default `circle_identifier`, keeps all intermediates (`save_* = true`, `save_all_intermediates = true`) and sets `cleanup = true` (removes `work/` after a successful run). |
| `docker` / `singularity` / `apptainer` / `conda` / `mamba` / `podman` / `shifter` / `charliecloud` / `gpu` / `arm64` / `emulate_amd64` / `wave` / `gitpod` / `debug` | Generic execution profiles inherited from the nf-core template.                                                                                                                                                                                              |

### Key parameters

| Parameter                                                                                                                                                                                                                                                      | Default                      | Description                                                                                             |
| -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------- | ------------------------------------------------------------------------------------------------------- |
| `--input`                                                                                                                                                                                                                                                      | —                            | Samplesheet file.                                                                                       |
| `--input_format`                                                                                                                                                                                                                                               | —                            | `FASTQ` or `BAM` (uppercase, mandatory).                                                                |
| `--fasta`                                                                                                                                                                                                                                                      | —                            | Reference genome FASTA.                                                                                 |
| `--genome`                                                                                                                                                                                                                                                     | —                            | Genome key from `conf/server.config` / `conf/igenomes.config`.                                          |
| `--mode`                                                                                                                                                                                                                                                       | `eccdna`                     | `eccdna` or `reference` (backfills `datatype` when rows omit it).                                       |
| `--circle_identifier`                                                                                                                                                                                                                                          | `null`                       | Short-read identifiers (comma-separated).                                                               |
| `--long_read_identifier`                                                                                                                                                                                                                                       | `cresil,fled,flye,eccfinder` | Long-read engines (comma-separated).                                                                    |
| `--eccfinder_mode`                                                                                                                                                                                                                                             | `map`                        | `map`, `asm`, `both`.                                                                                   |
| `--assay`                                                                                                                                                                                                                                                      | `null`                       | Backfill `assay` for long-read rows without one.                                                        |
| `--entrypoint`                                                                                                                                                                                                                                                 | `cleaned_fastq`              | Default long-read entry point.                                                                          |
| `--protocol`                                                                                                                                                                                                                                                   | `short_read`                 | Legacy platform fallback when a row has no `platform` column.                                           |
| `--primers`                                                                                                                                                                                                                                                    | `null`                       | Primer FASTA for ONT Pychopper.                                                                         |
| `--ccs_chunk_size`                                                                                                                                                                                                                                             | `2`                          | PacBio PBCCS chunk size in GB.                                                                          |
| `--bwa_index`                                                                                                                                                                                                                                                  | `null`                       | Pre-built BWA index directory (skips `BWA_INDEX`).                                                      |
| `--skip_qc` / `--skip_trimming`                                                                                                                                                                                                                                | `false`                      | Skip FastQC / Trim Galore on short reads.                                                               |
| `--skip_long_read_qc`                                                                                                                                                                                                                                          | `false`                      | Skip NanoPlot on long reads.                                                                            |
| `--skip_markduplicates`                                                                                                                                                                                                                                        | `false`                      | Skip Picard MarkDuplicates.                                                                             |
| `--keep_duplicates`                                                                                                                                                                                                                                            | `true`                       | Keep duplicates (`0x400`) for downstream callers; set `false` to pass `samtools view -F 0x0400` output. |
| `--use_csi_index`                                                                                                                                                                                                                                              | `false`                      | CSI indexing (enabled by `conf/large_genome.config`).                                                   |
| `--remap_min_mapq` / `--remap_max_gap`                                                                                                                                                                                                                         | `20` / `100`                 | `collapse_circle_alignments.py` parameters for assembled-circle remapping.                              |
| `--gdna_cnvpytor_bins`                                                                                                                                                                                                                                         | `1000`                       | CNVpytor bin size for long-read gDNA CNV analysis.                                                      |
| `--clair3_model`                                                                                                                                                                                                                                               | `r941_prom_sup_g5014`        | Clair3 model name for long-read gDNA SNV/Indel calling.                                                 |
| `--eccsplorer_control_from_eccdna`                                                                                                                                                                                                                             | `false`                      | Take clu/all controls from `datatype=eccdna` rows with `eccsplorer_role=control` (paired by `pair`).    |
| `--ciderseq_align_method`                                                                                                                                                                                                                                      | `minimap2`                   | CIDER-Seq2 align backend: `minimap2`, `blastn`, `muscle`.                                               |
| `--repeat_gff`                                                                                                                                                                                                                                                 | `null`                       | Reference repeat annotation (optional).                                                                 |
| `--save_long_read_intermediate`                                                                                                                                                                                                                                | `false`                      | Publish long-read preprocessing / mapping intermediates.                                                |
| `--save_reference` / `--save_trimmed` / `--save_merged_fastq` / `--save_markduplicates_bam` / `--save_sorted_bam` / `--save_circle_map_intermediate` / `--save_circle_finder_intermediate` / `--save_find_circ_intermediate` / `--save_unicycler_intermediate` | `false`                      | Intermediate-output switches (all `true` in `-profile server`).                                         |
| `--eccsplorer_*`                                                                                                                                                                                                                                               | see `nextflow.config`        | ECCsplorer slim parameters (`eccsplorer_taxon=vir`, `eccsplorer_window_size=100`, …).                   |
| `--eccfinder_*`                                                                                                                                                                                                                                                | see `nextflow.config`        | ecc_finder slim parameters (peak length, max p-value, ONT minimum read/coverage, …).                    |
| `--ciderseq_config` / `--ciderseq_blastdb` / `--ciderseq_align_targets` / `--ciderseq_protein_db` / `--ciderseq_host_genome`                                                                                                                                   | `null`                       | CIDER-Seq2 configuration and databases.                                                                 |
| `--aa_data_repo` / `--mosek_license_dir` / `--reference_build`                                                                                                                                                                                                 | `null`                       | AmpliconArchitect requirements.                                                                         |
| `--outdir`                                                                                                                                                                                                                                                     | —                            | Output directory.                                                                                       |
| `--publish_dir_mode`                                                                                                                                                                                                                                           | `copy`                       | How outputs are published.                                                                              |

### Running with a params file

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`:

```bash
nextflow run main.nf -profile docker -params-file params.yaml
```

with `params.yaml` containing e.g.:

```yaml
input: "./samplesheet.csv"
outdir: "./results/"
fasta: "/path/reference.fa"
input_format: "FASTQ"
circle_identifier: "circexplorer2,circle_finder,circle_map_realign,circle_map_repeats"
```

### Server profile and intermediates

When using `-profile server` (`conf/server.config`):

- `save_reference`, `save_trimmed`, `save_merged_fastq`, `save_markduplicates_bam`, `save_sorted_bam`, `save_circle_map_intermediate`, `save_circle_finder_intermediate`, `save_unicycler_intermediate`, `save_long_read_intermediate`, `save_all_intermediates` are all `true`.
- Processes without a dedicated `publishDir` copy their outputs to `<outdir>/intermediate/<process-path>/`.
- `cleanup = true` removes `work/` after a successful run. Failed runs are not cleaned. Use `nextflow clean -f -before <run_name>` to remove old caches, or override `cleanup=false` temporarily when `-resume` is needed.

### Updating the pipeline

The pipeline is normally run from a local checkout (`nextflow run ./path/to/main.nf ...`). Use `-r <version>` to pin a release when running from GitHub.

### Reproducibility

Specify a pipeline version (`-r`) and keep the `params.json` / `software versions` files written to `pipeline_info/` for each run.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen).

### `-profile`

Use this parameter to choose a configuration profile. Multiple profiles can be loaded: `-profile test,docker` (order matters; later profiles overwrite earlier ones).

If `-profile` is not specified the pipeline runs locally and expects all software on `PATH` (not recommended).

### `-resume`

Restart a pipeline and reuse cached results for identical inputs. You can also supply a run name: `-resume [run-name]` (use `nextflow log` to list previous run names).

### `-c`

Specify a config file (e.g. `conf/large_genome.config`). Do not pass parameters through `-c`; use the CLI or `-params-file`.

## Custom configuration

### Resource requests

Default resource requests are defined in `conf/base.config` (labels `process_single`, `process_low`, `process_medium`, `process_high`, `process_high_memory`, …), with `withName` overrides in `conf/base.config` and `conf/modules.config` for heavy steps (e.g. `PBCCS`, `CRESIL_IDENTIFY`, `FLYE`, `ECC_FINDER_ASM_*`). Adjust them in a custom config passed with `-c`.

### Custom tool arguments

Per-process `ext.args` are set in `conf/modules.config`.

## Running in the background

Nextflow handles job submissions and supervises running jobs. Use `-bg` to launch in the background, or run inside `screen` / `tmux`. See [SERVER_RUN_GUIDE.md](../SERVER_RUN_GUIDE.md) for the production screen workflow.

## Nextflow memory requirements

Limit the JVM heap when running on shared machines, e.g.:

```bash
export NXF_OPTS='-Xms1g -Xmx4g'
```
