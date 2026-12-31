<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/eccdnaPipline_logo_dark.png">
    <img alt="eccdnaPipline" src="docs/images/eccdnaPipline_logo_light.png">
  </picture>
</h1>

**eccdnaPipline** (version `4.7.10`) is an independent Nextflow pipeline for the identification of extrachromosomal circular DNA (eccDNA) in eukaryotic — primarily plant — genomes, using both **short-read** (Illumina WGS / Circle-Seq / ATAC-seq) and **long-read** (PacBio HiFi / CLR, Oxford Nanopore) data.

Key features:

- A **row-level routing model**: one samplesheet may mix Illumina, PacBio and ONT rows; each row is routed by `platform × assay × datatype × pair × concatemer × read_type`.
- A **long-read detection branch** with CReSIL, FLED, Flye (+ circular-contig remap), ecc_finder (slim ONT map/asm), CircleSeeker and CIDER-Seq2.
- Additional **short-read engines**: `find_circ`, ECCsplorer (black-box and modular slim chains) and ecc_finder (black-box slim and long-read slim chains).
- A **gDNA variant analysis branch** (`datatype=gdna`): coverage (`mosdepth`) plus SV / CNV / SNV calls — short-read `Manta` + `CNVkit` + `bcftools`, long-read `Sniffles` + `CNVpytor` + `Clair3`. gDNA rows never enter any eccDNA detection engine.
- Downstream analysis scripts in [`run_scripts/`](run_scripts) (eccAnnotation, eccATAC, eccDatabase, eccDiff, eccEvolution).
- Production additions: large-genome CSI indexing, incremental caching, and server profiles (`-profile server`).

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A525.04.8-23aa62.svg)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](http://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](http://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

The pipeline is built using [Nextflow](https://www.nextflow.io) (DSL2) and runs one container per process. Short-read data are trimmed and aligned with BWA-MEM, marked for duplicates, and passed to one or more circle callers; long-read data are preprocessed (PacBio PBCCS/LIMA or ONT Pychopper/Chopper), then passed to the selected long-read eccDNA engines. Both lanes split `datatype=gdna` background rows from `datatype=eccdna` detection rows: gDNA rows run coverage and variant analysis (SV / CNV / SNV), while eccDNA rows run detection engines. A single run can therefore produce eccDNA calls and gDNA variant calls in parallel.

## Pipeline summary

1. **Input validation and routing** (`INPUT_CHECK` / `bin/check_samplesheet.py`) — per-row routing by `platform`, `assay`, `datatype`, `pair`, `concatemer`, `read_type`.
2. **Short-read path** (`platform=illumina`, default)
   1. Merge lanes/replicates (`CAT_FASTQ`), QC (`FastQC`), adapter/quality trimming (`Trim Galore!`), optional existing BWA index (`--bwa_index`).
   2. Alignment with `BWA-MEM`, coordinate sort/index, `Picard MarkDuplicates` and SAMtools stats (`BAM_PREPROCESSING`). Duplicates are **kept by default** (`keep_duplicates = true`, flagged `0x400`).
   3. `datatype=gdna` → `REFERENCE_MODE` + `GDNA_ANALYSIS`: `mosdepth` coverage + `Manta` (SV) + `CNVkit` (CNV) + `bcftools` (SNV/Indel).
   4. `datatype=eccdna` → `ECCDNA_MODE` (default): `mosdepth` + `Circle-Map` (`ReadExtractor` → `Realign` + `Repeats`), plus any identifier selected with `--circle_identifier`:
      1. Legacy callers: `CIRCexplorer2`, `Circle_finder`, `find_circ`, `Unicycler` (+ `Minimap2`), `AmpliconArchitect` (WGS only).
      2. Black-box chains: `ECCsplorer` (with/without gDNA control paired by `pair`), `ecc_finder` (map/asm × short-read).
      3. Slim chains: modular ECCsplorer (`map` / `clu` / `all`) and ecc_finder (`map_sr` / `asm_sr`).
3. **Long-read path** (`platform=pacbio` or `ont`)
   1. `LONG_READ_PREPROCESSING`: `NanoPlot` QC; PacBio `PBCCS` (chunked) → `LIMA`, or ONT `Pychopper` / `Chopper`, according to `entrypoint` (`cleaned_fastq`, `raw_fastq`, `hifi_bam`, `subreads`).
   2. `datatype=gdna` → `LONG_READ_REFERENCE` + `GDNA_ANALYSIS`: `minimap2` → sort/index → `mosdepth` coverage + `Sniffles` (SV) + `CNVpytor` (CNV) + `Clair3` (SNV/Indel).
   3. `datatype=eccdna` → engines selected by `--long_read_identifier` (default `cresil,fled,flye,eccfinder`):
      1. `CReSIL` (ONT only) — trim → identify (or whole-genome WGLS) → annotate → visualize.
      2. `FLED` — junction event calling (OnesegJunction / MulsegFullJunction).
      3. `Flye` — assembly, extraction of circular contigs (`circ.=Y`), `minimap2 -x asm5` remap, coordinate collapse and per-sample QC.
      4. `ecc_finder` ONT slim — `--eccfinder_mode map|asm|both`; map = minimap2 → PAF filter → TideHunter (when `concatemer=true`) → Genrich → merge; asm = TideHunter → cd-hit-est → remap.
      5. `CircleSeeker` — only for `assay=rca`, `concatemer=true`, `read_type=hifi`.
      6. `CIDER-Seq2` — only for `assay=ciderseq`; separate → align → deconcat → annotate → phase (+ optional host screen `cs-eccDNA`).
4. **Reporting**: MultiQC report and `pipeline_info/` (execution report, timeline, trace, DAG, software versions, `params.json`).

## Functionality overview

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/metro_map_dark.png?v=bf05ee8">
    <img alt="eccdnaPipline workflow" src="docs/images/metro_map_light.png?v=bf05ee8" width="100%">
  </picture>
</p>

The flowchart is an [nf-metro](https://github.com/seqeralabs/nf-metro) metro map (the nf-core workflow schematic style): each software is one station, and coloured lines separate the four analysis routes — short-read eccDNA, long-read eccDNA, short-read gDNA variants and long-read gDNA variants. The editable source is [`assets/metro_map.mmd`](assets/metro_map.mmd); the vector output is [`docs/images/metro_map.svg`](docs/images/metro_map.svg), with light/dark PNGs at [`docs/images/metro_map_light.png`](docs/images/metro_map_light.png) and [`docs/images/metro_map_dark.png`](docs/images/metro_map_dark.png) (also declared via `manifest.diagram` in `nextflow.config`).

## Input

### Short-read samplesheet (FASTQ)

```csv
sample,fastq_1,fastq_2,data_type
CONTROL_REP1,/path/CONTROL_REP1_R1.fastq.gz,/path/CONTROL_REP1_R2.fastq.gz,eccDNA
CONTROL_gDNA,/path/CONTROL_gDNA_R1.fastq.gz,/path/CONTROL_gDNA_R2.fastq.gz,gDNA
```

- Required columns: `sample`, `fastq_1`, `fastq_2`; optional: `lane`, `data_type` (or `datatype`), `platform`, `protocol`, `assay`, `pair`, `read_type`, `enrichment`, `eccsplorer_role` (`treatment` / `control`, used with `--eccsplorer_control_from_eccdna`).
- `data_type` accepts `eccDNA` / `gDNA` (case-insensitive). `datatype` defaults to `eccdna`.
- `pair` links an eccDNA row to its gDNA control row for ECCsplorer control analysis and `eccsplorer_clu_slim`.

### Short-read samplesheet (BAM)

```csv
sample,bam
SAMPLE_A,/path/SAMPLE_A.bam
```

BAM input skips trimming/alignment and is sorted directly (`SAMTOOLS_SORT`).

### Long-read / mixed samplesheet

Long-read rows (and mixed tables) carry per-row routing columns. See `samplesheets/circdna_tgs_clean.csv`, `samplesheets/circdna_representative.csv` and the per-species `samplesheets/circdnalr_{Species}_long_read.csv`.

```csv
sample,fastq_1,fastq_2,input_bam,entrypoint,platform,assay,datatype,pair,concatemer,read_type,enrichment
SAMPLE_RCA,/path/SAMPLE_RCA.fastq.gz,,,cleaned_fastq,ont,rca,eccdna,STUDY1,true,ont,circleseq
SAMPLE_WGS,/path/SAMPLE_WGS.fastq.gz,,,cleaned_fastq,pacbio,wgs,gdna,STUDY1,false,hifi,none
SAMPLE_CIDER,/path/SAMPLE_CIDER.fastq.gz,,,cleaned_fastq,pacbio,ciderseq,eccdna,STUDY2,false,clr,ciderseq
SAMPLE_ILLUMINA,/path/SAMPLE_R1.fastq.gz,/path/SAMPLE_R2.fastq.gz,,,illumina,circleseq,eccdna,STUDY3,false,pe,circleseq
```

| Field        | Values                                                                   | Role                                                                     |
| ------------ | ------------------------------------------------------------------------ | ------------------------------------------------------------------------ |
| `platform`   | `illumina` / `pacbio` / `ont`                                            | Preprocessing chain (per row; mixed tables allowed)                      |
| `assay`      | `wgs` / `circleseq` / `rca` / `ciderseq` / `enriched`                    | Experimental type → engine set                                           |
| `datatype`   | `gdna` / `eccdna`                                                        | Background (coverage only) vs detection                                  |
| `pair`       | string, nullable                                                         | Study grouping key (ECCsplorer control pairing, clu joins)               |
| `concatemer` | `true` / `false`                                                         | Long-read RCA concatemer switch (TideHunter); only valid for `assay=rca` |
| `read_type`  | `hifi` / `clr` / `ont` / `pe` / `se`                                     | minimap2 preset / Flye mode (`clr` must be written explicitly)           |
| `enrichment` | `none` / `circleseq` / `mobilome` / `ciderseq` / `t7` / `exov` / `other` | Annotation only, never routed on                                         |
| `entrypoint` | `cleaned_fastq` / `raw_fastq` / `hifi_bam` / `subreads`                  | Long-read input entry point                                              |

Routing rules (validated both in `check_samplesheet.py` and in the workflow):

- Short-read defaults: `datatype=gdna → assay=wgs`; `datatype=eccdna → assay=circleseq`. Allowed: `wgs+gdna`, `circleseq+eccdna`.
- Long-read: `wgs` requires `datatype=gdna`; `rca`, `enriched`, `ciderseq` require `datatype=eccdna`. `assay` is mandatory on long-read rows (or backfilled with `--assay`).
- `concatemer=true` is rejected unless `assay=rca`.

## Usage

> [!NOTE]
>
> `--input_format FASTQ` (or `BAM`) is mandatory (uppercase). The reference is provided with `--fasta` or `--genome` (genome entries are defined in `conf/server.config` for the plant species and in `conf/igenomes.config`).

### Short-read eccDNA detection

```bash
nextflow run main.nf \
    --input samplesheets/circdna_representative.csv \
    --input_format FASTQ \
    --fasta reference.fa \
    --outdir results \
    --circle_identifier circexplorer2,circle_finder,circle_map_realign,circle_map_repeats \
    -profile docker
```

`--circle_identifier` is optional; without it, eccDNA rows run `ECCDNA_MODE` (BAM preprocessing + mosdepth + Circle-Map). Multiple identifiers are comma-separated.

### Long-read detection and mixed tables

```bash
nextflow run main.nf \
    --input samplesheets/circdnalr_Arabidopsis_thaliana_long_read.csv \
    --input_format FASTQ \
    --fasta reference.fa \
    --outdir results \
    --long_read_identifier cresil,fled,flye,eccfinder \
    --eccfinder_mode map \
    -profile server
```

- `circleseeker` runs only for `assay=rca + concatemer=true + read_type=hifi` rows.
- `ciderseq` requires `--ciderseq_config`, `--ciderseq_blastdb`, `--ciderseq_align_targets` and `--ciderseq_protein_db` (optional `--ciderseq_host_genome`).
- For a long-read WGS-only background table, set `--long_read_identifier ''`.

### Large genomes (chromosomes > ~512 Mb)

`bwa` / `samtools` BAI indexing fails above ~512 Mb per chromosome (e.g. wheat, Cryptomeria, Alopecurus, Tragopogon hap1). Add:

```bash
-c conf/large_genome.config
```

This sets `params.use_csi_index = true` and makes every `SAMTOOLS_INDEX` emit CSI indexes.

### Representative test profiles

| Profile                                               | Purpose                                                                                                     |
| ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `test` / `test_full`                                  | CI / full-size tests                                                                                        |
| `test_local` / `test_local_gdna` / `test_bam_local`   | Small local short-read, gDNA-only and BAM-input tests                                                       |
| `test_nanopore_lr` / `test_pacbio_lr` / `test_lr_wgs` | Long-read tests (ONT / PacBio / long-read WGS background)                                                   |
| `test_mixed_sr` / `test_mixed_assay`                  | Mixed-platform samplesheet tests                                                                            |
| `test_ciderseq_local`                                 | CIDER-Seq2 local test                                                                                       |
| `test_AA` / `test_AA_local`                           | AmpliconArchitect tests (requires `--aa_data_repo` and `--mosek_license_dir`)                               |
| `server`                                              | Production profile: server genomes, `circle_identifier` defaults, keeps all intermediates, `cleanup = true` |

## Available eccDNA identifiers

### Short-read legacy callers (`--circle_identifier`)

| Identifier           | Tool / subworkflow                       | Notes                                                 |
| -------------------- | ---------------------------------------- | ----------------------------------------------------- |
| `circexplorer2`      | CIRCexplorer2 (`CIRCEXPLORER2_PARSE`)    | Originally for circRNA; recall layer                  |
| `circle_map_realign` | Circle-Map Realign                       | Junction calls with realignment                       |
| `circle_map_repeats` | Circle-Map Repeats                       | Repetitive / multi-mapping eccDNA                     |
| `circle_finder`      | Circle-Finder (`CIRCLE_FINDER_PIPELINE`) | Uses a different BAM path (split/discordant reads)    |
| `find_circ`          | find_circ (`FIND_CIRC_PIPELINE`)         | `--noncanonical`, CIRCULAR rows only                  |
| `unicycler`          | Unicycler + Minimap2                     | De novo assembly of circular sequences (FASTQ only)   |
| `ampliconarchitect`  | AmpliconSuite / CNVkit                   | WGS only; requires Mosek license and `--aa_data_repo` |

### Short-read black-box and slim chains (`--circle_identifier`)

| Identifier                                                            | Subworkflow                                                                | Notes                                                                    |
| --------------------------------------------------------------------- | -------------------------------------------------------------------------- | ------------------------------------------------------------------------ |
| `eccsplorer`                                                          | `ECCSPLORER_PIPELINE`                                                      | Black-box ECCsplorer; pairs `pair`-matched gDNA controls                 |
| `ecc_finder_map_sr` / `ecc_finder_asm_sr`                             | `ECC_FINDER_PIPELINE`                                                      | Black-box ecc_finder map/asm for short reads                             |
| `ecc_finder_map_ont` / `ecc_finder_asm_ont`                           | `ECC_FINDER_PIPELINE`                                                      | Black-box ecc_finder map/asm for long reads                              |
| `eccsplorer_map_slim` / `eccsplorer_clu_slim` / `eccsplorer_all_slim` | `ECCSPLORER_SLIM_PIPELINE` / `ECCSPLORER_CLU_SLIM` / `ECCSPLORER_ALL_SLIM` | Modular segemehl + haarz, RepeatExplorer2 clu, and comparative all modes |
| `ecc_finder_map_sr_slim` / `ecc_finder_asm_sr_slim`                   | `ECC_FINDER_SLIM_PIPELINE`                                                 | Modular Genrich + TideHunter + merge_score / Unicycler asm               |
| `ecc_finder_map_ont_slim` / `ecc_finder_asm_ont_slim`                 | `ECC_FINDER_ONT_SLIM`                                                      | Long-read rows only (short-read callers exit with an error)              |

### Long-read engines (`--long_read_identifier`)

| Identifier     | Engine              | Notes                                                               |
| -------------- | ------------------- | ------------------------------------------------------------------- |
| `cresil`       | CReSIL              | ONT only (`assay=rca` or `enriched` rows)                           |
| `fled`         | FLED                | Junction events + FASTA                                             |
| `flye`         | Flye                | Assembly + circular-contig `minimap2 -x asm5` remap + collapse + QC |
| `eccfinder`    | ecc_finder ONT slim | `--eccfinder_mode map` (default), `asm`, or `both`                  |
| `circleseeker` | CircleSeeker        | Only `assay=rca + concatemer=true + read_type=hifi`                 |
| `ciderseq`     | CIDER-Seq2          | Only `assay=ciderseq`; requires `--ciderseq_*` parameters           |

## Key parameters

| Parameter                              | Default                      | Description                                                                  |
| -------------------------------------- | ---------------------------- | ---------------------------------------------------------------------------- |
| `--input`                              | —                            | Samplesheet (FASTQ / BAM / mixed)                                            |
| `--input_format`                       | —                            | `FASTQ` or `BAM` (uppercase)                                                 |
| `--mode`                               | `eccdna`                     | `eccdna` or `reference` (used only to backfill `datatype` when rows omit it) |
| `--fasta` / `--genome`                 | —                            | Reference FASTA / configured genome name                                     |
| `--circle_identifier`                  | `null`                       | Comma-separated short-read identifiers                                       |
| `--long_read_identifier`               | `cresil,fled,flye,eccfinder` | Comma-separated long-read engines                                            |
| `--eccfinder_mode`                     | `map`                        | `map`, `asm` or `both`                                                       |
| `--assay`                              | `null`                       | Fallback `assay` for long-read rows without an `assay` value                 |
| `--entrypoint`                         | `cleaned_fastq`              | Default long-read entry point                                                |
| `--protocol`                           | `short_read`                 | Legacy platform fallback when a row has no `platform` column                 |
| `--keep_duplicates`                    | `true`                       | Keep Picard-flagged duplicates for downstream callers                        |
| `--use_csi_index`                      | `false`                      | CSI indexing (set by `conf/large_genome.config`)                             |
| `--save_long_read_intermediate`        | `false`                      | Publish long-read preprocessing/mapping intermediates                        |
| `--remap_min_mapq` / `--remap_max_gap` | `20` / `100`                 | Collapse parameters for assembled-circle remapping                           |
| `--ccs_chunk_size`                     | `2`                          | PacBio PBCCS chunk size (GB)                                                 |
| `--gdna_cnvpytor_bins`                 | `1000`                       | CNVpytor bin size for long-read gDNA CNV analysis                            |
| `--clair3_model`                       | `r941_prom_sup_g5014`        | Clair3 model name for long-read gDNA SNV/Indel calling                       |
| `--eccsplorer_control_from_eccdna`     | `false`                      | Use `datatype=eccdna` rows with `eccsplorer_role=control` as controls        |
| `--ciderseq_align_method`              | `minimap2`                   | CIDER-Seq2 align backend: `minimap2`, `blastn`, `muscle`                     |

Full parameter documentation: see [`docs/usage.md`](docs/usage.md) and the schema-driven help (`nextflow run main.nf --help`).

## Pipeline output

Outputs are described in detail in [`docs/output.md`](docs/output.md). In short:

- Short-read: `results/circexplorer2/`, `results/circlefinder/`, `results/circlemap/{readextractor,repeats,realign}/`, `results/find_circ/`, `results/unicycler/`, `results/ampliconsuite/`, `results/eccsplorer/`, `results/eccsplorer_slim/`, `results/ecc_finder_slim/`, `results/mosdepth/<sample>/`
- Long-read: `results/long_read/{cresil,fled,flye,flye_minimap2_asm5,circleseeker,ciderseq}/<sample>/`, `results/long_read/eccfinder/{map,asm}/<sample>/` (black-box ecc_finder), `results/ecc_finder_slim/ont/` (slim ONT ecc_finder), `results/long_read/reference/minimap2/` (WGS background), `results/long_read/qc/nanoplot/<sample>/`
- gDNA variant analysis: `results/gdna/{manta,cnvkit,bcftools}/<sample>/` (short-read) and `results/gdna/{sniffles,cnvpytor,clair3}/<sample>/` (long-read)
- Common: `results/reports/`, `results/multiqc/`, `results/pipeline_info/`

## Downstream analysis scripts

[`run_scripts/`](run_scripts) contains the standalone downstream analyses that consume pipeline outputs (they are not Nextflow processes):

| Directory                                                        | Purpose                                                                              |
| ---------------------------------------------------------------- | ------------------------------------------------------------------------------------ |
| `run_scripts/eccAnnotation/`                                     | Merge annotations for eccDNA loci (genes, TEs, conservation, ATAC, etc.)             |
| `run_scripts/eccATAC/`                                           | ATAC-seq signal at eccDNA breakpoints                                                |
| `run_scripts/eccDatabase/`                                       | Cross-engine locus tables and subsetting scripts                                     |
| `run_scripts/eccDiff/`                                           | Differential eccDNA analysis                                                         |
| `run_scripts/eccEvolution/`                                      | Cross-species eco-evolutionary analysis (orthogroups, synteny, TE age, conservation) |
| `run_scripts/build_cnn.sh`, `build_data_repos.sh`, `run_aa_*.sh` | Helper scripts for CNVkit reference, AmpliconArchitect data repos and AA runs        |

## Documentation

- [docs/usage.md](docs/usage.md) — samplesheet formats, routing model, identifiers, parameters, profiles.
- [docs/output.md](docs/output.md) — output files and directories per engine.
- [SERVER_RUN_GUIDE.md](SERVER_RUN_GUIDE.md) — production commands on the server (`PlanteccDNADB` species tables, screen usage, long-read batch runs).
- [AGENTS.md](AGENTS.md) — pipeline architecture and change-management rules for maintainers.
- [CHANGELOG.md](CHANGELOG.md) / [CHANGES&FIX](CHANGES&FIX) — version history and per-change notes.

## Credits

The pipeline originated from nf-core/circdna, originally written by [Daniel Schreyer](https://github.com/DSchreyer), University of Glasgow, Institute of Cancer Sciences, Peter Bailey Lab. `eccdnaPipline` is independently developed and maintained by [SiYangming](https://github.com/SiYangming).

We thank the following people for their extensive assistance in the development of the upstream pipeline:

- Sébastian Guizard: Review and Discussion of Pipeline
- Alex Peltzer: Code Review
- Phil Ewels: Help in setting up the pipeline repository and directing the pipeline development
- nf-core community: Answering all nextflow and nf-core related questions
- Peter Bailey: Discussion of Software and Pipeline Architecture

This pipeline has been developed by Daniel Schreyer as part of the PRECODE project. PRECODE received funding from the European Union's Horizon 2020 Research and Innovation Program under the Marie Skłodowska-Curie grant agreement No 861196.

## Citations

If you use the upstream nf-core/circdna pipeline, please cite it using the following DOI: [10.5281/zenodo.6685250](https://doi.org/10.5281/zenodo.6685250).

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
