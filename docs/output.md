# eccdnaPipline: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory (`--outdir`).

### Server profile intermediate outputs

When running with `-profile server`, `conf/server.config` enables all `save_*` intermediate-output flags. In addition, every process without a dedicated `publishDir` rule copies its outputs to `<outdir>/intermediate/<process-path>/`, so intermediate files can be traced back after a run. The server profile also sets `cleanup = true`, so Nextflow removes `work/` after a successful run.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [FastQC](#fastqc) - Raw read QC
- [TrimGalore](#trimgalore) - Read trimming
- [BWA](#bwa) - Read mapping to reference genome
- [Samtools](#samtools) - Sorting, indexing, filtering & stats generation of BAM file
- [MarkDuplicates](#mark-duplicates) - Duplicate tagging / filtering
- [Mosdepth](#mosdepth) - Coverage tracks for gDNA background and eccDNA samples
- [gDNA variant analysis](#gdna-variant-analysis) - SV / CNV / SNV calling on gDNA rows (Manta, CNVkit, bcftools, Sniffles, CNVpytor, Clair3)
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution
- Short-read detection branches:
  - [Circle-Map Realign / Repeats](#circle_map_realign) (default `ECCDNA_MODE`)
  - [CIRCexplorer2](#circexplorer2)
  - [Circle_finder](#circle_finder)
  - [find_circ](#find_circ)
  - [Unicycler](#unicycler)
  - [AmpliconArchitect](#ampliconarchitect)
  - [ECCsplorer](#eccsplorer)
  - [ecc_finder (black-box)](#ecc-finder-black-box)
  - [ECCsplorer slim](#eccsplorer-slim)
  - [ecc_finder slim (short-read)](#ecc-finder-slim-short-read)
- Long-read branch:
  - [Long-read preprocessing](#long-read-preprocessing)
  - [Long-read WGS background](#long-read-wgs-background)
  - [CReSIL](#cresil)
  - [FLED](#fled)
  - [Flye + circular-contig remapping](#flye-circular-contig-remapping)
  - [ecc_finder ONT slim](#ecc-finder-ont-slim)
  - [CircleSeeker](#circleseeker)
  - [CIDER-Seq2](#ciderseq2)

## General Tools

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `reports/fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

:::note
The FastQC plots displayed in the MultiQC report show _untrimmed_ reads. They may contain adapter sequence and potentially regions with low quality.
:::

### TrimGalore

<details markdown="1">
<summary>Output files</summary>

- `trimgalore/`
  - `*_trimming_report.txt`: Trim Galore! trimming report.
  - `fastqc/*_fastqc.zip`: Zip archive containing the FastQC report.
  - `fastqc/*_fastqc.html`: FastQC report containing quality metrics.

</details>

[Trim Galore!](https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/) combines Cutadapt adapter/quality trimming with FastQC.

### BWA

[BWA](https://github.com/lh3/bwa) maps short reads to the reference genome. With `-profile server`, `save_sorted_bam` publishes the sorted alignments under `bwa/`.

**Output directory: `results/bwa/`** (when `save_sorted_bam` is enabled)

- `[SAMPLE].bam` and index: coordinate-sorted alignments.

### Samtools

#### samtools stats / flagstat / idxstats

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/reports/samtools_stats/[SAMPLE]`**

- `[SAMPLE].flagstat`
- `[SAMPLE].idxstats`
- `[SAMPLE].stats` — raw statistics used by MultiQC

For post-MarkDuplicates BAMs: `results/reports/samtools_stats/[SAMPLE]/md/`.

</details>

### Mark Duplicates

By default (`skip_markduplicates = false`), the pipeline runs [GATK/Picard MarkDuplicates](https://gatk.broadinstitute.org/hc/en-us/articles/360042477492-MarkDuplicates-Picard), which **tags** duplicate reads (`0x400`) in the BAM file.

**Default behaviour** (`keep_duplicates = true`): downstream circle callers (CIRCexplorer2, Circle-Map, find_circ, …) receive the **`*.md.bam` with duplicates retained**. Most callers do **not** auto-drop flag `0x400`, so PCR duplicates can still contribute junction support.

**Publication freeze (PlanteccDNADB v_pub):** keep this default. Comparative eccDNA tool benchmarks favour **split-read / junction filters over aggressive duplicate removal**; spot md-kept vs filtered reliability checks showed **0% verdict change**. MAPQ / unique-anchor false-positive control is applied in the **result-layer** database QC (`eccDNA_Database` tiers + reliability kit), not by changing CIRCexplorer2 / Circle-Map `ext.args` (left empty on purpose). find_circ keeps `--noncanonical` and **CIRCULAR-only** filtering in-pipeline; historical BEDs are cleaned at DB ingest (`norm` dropped).

**Caller-level check (2026-11-19).** Beta vulgaris `ERR6004146` (Picard `PERCENT_DUPLICATION` 0.428841) was re-called from the existing `*.md.bam` after `samtools view -F 0x400`. No re-trim and no re-alignment. Callers: CIRCexplorer2, CircleFinder, Circle-Map repeats, find_circ, with the frozen parameters.

| caller             |   kept |  dedup | both ends ≤20 bp |              only in the kept BAM |
| ------------------ | -----: | -----: | ---------------: | --------------------------------: |
| CIRCexplorer2      | 36,258 | 35,030 |   35,030 (96.6%) | 1,228 (3.4%; 1,091 had support 1) |
| CircleFinder       | 23,317 | 22,405 |   22,401 (96.1%) |       916 (3.9%; 781 had count 1) |
| Circle-Map repeats |    317 |    233 |      165 (52.1%) |                               152 |
| find_circ CIRCULAR |     63 |     63 |        63 (100%) |                                 0 |
| find_circ sites    |    532 |    532 |       532 (100%) |                                 0 |

Duplicate removal therefore lowers junction support and drops a few percent of singleton CIRCexplorer2 / CircleFinder calls in this 43% duplicate library. The production default stays `keep_duplicates=true`.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/markduplicates/bam`**

- `[SAMPLE].md.bam` and `[SAMPLE].md.bai`
  - MarkDuplicates-tagged BAM (duplicates kept when `keep_duplicates = true`)

**Output directory: `results/markduplicates/duplicates_removed`** (only when `keep_duplicates = false`)

- `[SAMPLE].md.filtered.sorted.bam` and index
  - Duplicates removed (`samtools view -F 0x0400`)

</details>

### Mosdepth

`mosdepth` (`--fast-mode --by 1000`) computes coverage for gDNA background rows (`datatype=gdna`, both short-read and long-read) and for eccDNA rows in `ECCDNA_MODE`.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/mosdepth/[SAMPLE]/`**

- `[SAMPLE].mosdepth.summary.txt`: summary of mean coverage per chromosome.
- `[SAMPLE].regions.bed.gz` / `.regions.bed.gz.csi`: per-window coverage (1 kb bins).
- `[SAMPLE].mosdepth.global.dist.txt`: global coverage distribution.

</details>

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: static images from the report in various formats.

</details>

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt` and `pipeline_dag_*.html`.
  - `nf_core_circdna_software_mqc_versions.yml`: software versions used by the pipeline.
  - `samplesheet.valid.csv`: reformatted samplesheet used as input.
  - `params.json`: parameters used by the pipeline run.

</details>

## gDNA variant analysis

gDNA rows (`datatype=gdna`) never enter any eccDNA detection engine. They run coverage (`mosdepth`) plus SV / CNV / SNV calls through `GDNA_ANALYSIS`:

- **Short-read gDNA (`illumina`, `assay=wgs`)** — `Manta` (SV), `CNVkit` (CNV, flat reference), `bcftools` (SNV/Indel).
- **Long-read gDNA (`pacbio` / `ont`, `assay=wgs`)** — `Sniffles` (SV), `CNVpytor` (CNV), `Clair3` (SNV/Indel).

### Output files

**Output directory: `results/gdna/`**

- `manta/[SAMPLE]/` — `*.diploid_sv.vcf.gz` (short-read SV, `MANTA_GERMLINE`)
- `cnvkit/[SAMPLE]/` — `*.cnn` / `*.cnr` / `*.cns` (short-read CNV, `CNVKIT_BATCH` + `CNVKIT_SEGMENT`, `--method wgs`)
- `bcftools/[SAMPLE]/` — `*.vcf.gz` (short-read SNV/Indel, `BCFTOOLS_MPILEUP` + `BCFTOOLS_CALL`)
- `sniffles/[SAMPLE]/` — `*.vcf.gz` (long-read SV, `SNIFFLES`)
- `cnvpytor/[SAMPLE]/` — `*.pytor` and `*_<bin>.vcf` (long-read CNV, `CNVPYTOR_IMPORTREADDEPTH → HISTOGRAM → PARTITION → CALLCNVS → VIEW`)
- `clair3/[SAMPLE]/` — `*merge_output.vcf.gz` (long-read SNV/Indel, `CLAIR3`)

Coverage tracks for the same gDNA samples are written to `results/mosdepth/[SAMPLE]/` (`REFERENCE_MODE` for short reads, `LONG_READ_REFERENCE` for long reads).

## Short-read branches

### Default `ECCDNA_MODE` (Circle-Map)

Without `--circle_identifier`, Illumina `datatype=eccdna` rows run `ECCDNA_MODE`: `BAM_PREPROCESSING` → `MOSDEPTH` → `CIRCLE_MAP_PIPELINE` (`Circle-Map ReadExtractor` → `Circle-Map Realign` + `Circle-Map Repeats`).

[Circle-Map](https://github.com/iprada/Circle-Map) identifies putative circular DNA junctions from split and discordant reads and uses read realignment for single-nucleotide breakpoints. See the [original paper](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-019-3160-3).

#### Circle-Map Readextractor

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/circlemap/readextractor`**

- `[SAMPLE].qname.sorted.circular_read_candidates.bam`
  - Query-name-sorted BAM of candidate circular reads.

</details>

#### Circle-Map Realign

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/circlemap/realign`**

- `[SAMPLE]_circularDNA_coordinates.bed`
  - BED file with putative circular DNA junctions and realigned breakpoints.

</details>

#### Circle-Map Repeats

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/circlemap/repeats`**

- `[SAMPLE]_circularDNA_repeats_coordinates.bed`
  - BED file with putative repetitive / multi-mapping circular DNA regions.

</details>

### Branch: `circle_finder`

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/circlefinder/`**

- `[SAMPLE].microDNA-JT.txt`
  - Putative circular DNA junction calls.

</details>

[Circle_finder](https://github.com/pk7zuva/Circle_finder) identifies putative circular DNA junctions from paired-end split and discordant reads. The pipeline uses `samtools sort -n` → `samblaster` → split/concordant BED conversion → `CIRCLEFINDER`. Intermediate files are published under `results/circlefinder/{samtools,samblaster,split,concordant}/` when `save_circle_finder_intermediate` is enabled.

### Branch: `circexplorer2`

[CIRCexplorer2](https://circexplorer2.readthedocs.io/en/latest/) identifies putative circular DNA junctions. It was developed for circRNA detection from RNA-seq, but can be used as a candidate recall layer on genomic data.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/circexplorer2/`**

- `[SAMPLE].circexplorer_circdna.bed`
  - BED file with putative circular DNA regions.
- `[SAMPLE].CIRCexplorer2_parse.log`
  - Log file.

</details>

### Branch: `find_circ`

[find_circ](https://github.com/marvin-jens/find_circ) extracts unmapped reads (SAM flag 4), builds anchors, runs Bowtie2 and find_circ with `--noncanonical`, and keeps CIRCULAR rows only.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/find_circ/`**

- `[SAMPLE]_find_circ.bed`: filtered BED of circular junctions.
- `[SAMPLE].sites.bed` / `.sites.reads` / `.sites.log`: native find_circ outputs.

Intermediate files (`unmapped/`, `genome/`, `bowtie2_index/`, `anchors/`) are published under `results/find_circ/` when `save_find_circ_intermediate` is enabled.

</details>

### Branch: `unicycler`

[Unicycler](https://github.com/rrwick/Unicycler) de novo assembles circular DNAs together with [Minimap2](https://github.com/lh3/minimap2) mapping of the circular sequences back to the reference (FASTQ input only).

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/unicycler/`**

- `unicycler/[SAMPLE].assembly.gfa.gz`: assembly graph.
- `unicycler/[SAMPLE].assembly.scaffolds.fa.gz`: assembled sequences with circular contig information.
- `getcircularreads/[SAMPLE]*.fastq`: extracted circular-query reads.
- `minimap2/[SAMPLE].paf`: mapping of circular sequences to the reference.

</details>

### Branch: `ampliconarchitect`

This branch is only usable with WGS data. It uses the [AmpliconSuite-Pipeline](https://github.com/AmpliconSuite/AmpliconSuite-pipeline) to call copy numbers using [CNVkit](https://cnvkit.readthedocs.io/en/stable/), collect amplified seeds, call amplicons using [AmpliconArchitect](https://github.com/jluebeck/AmpliconArchitect), and classify them with [AmpliconClassifier](https://github.com/jluebeck/AmpliconClassifier).

<details markdown="1">
<summary>Output files</summary>

**Output directories:**

- `results/ampliconsuite/logs` — `[SAMPLE]_run_metadata.json`, `[SAMPLE]_perc_timing_log.txt`, `[SAMPLE]_sample_metadata.json`, `[SAMPLE]_finishing_flag.txt`
- `results/ampliconsuite/cnvkit` — `[SAMPLE]_CNV_GAIN.bed`, `[SAMPLE]_AA_CNV_SEEDS.bed`, `[SAMPLE].md_CNV_CALLS_.bed`, `[SAMPLE].cnvkit.segment.cns`, `[SAMPLE].cnvkit.segment.cnr`
- `results/ampliconsuite/ampliconarchitect` — `amplicons/[SAMPLE]_[AMPLICONID]_cycles.txt`, `amplicons/[SAMPLE]_[AMPLICONID]_graph.txt`, `intermediate/[SAMPLE]_[SEGMENT]_graph.txt`, `[SAMPLE]_summary.txt`, `sv_view/[SAMPLE]_[AMPLICONID].{png,pdf}`
- `results/ampliconsuite/ampliconclassifier` — `input/[SAMPLE].input`, `amplicon_information/[SAMPLE]_[AMPLICON]_intervals.bed`, `[SAMPLE]_[AMPLICON]_SV_summary.tsv`, `[SAMPLE]_[AMPLICON]_annotated_cycles.txt`, `result/[SAMPLE]_result_table.[tsv,json]`, `[SAMPLE]_amplicon_classification_profiles.tsv`, `[SAMPLE]_gene_list.tsv`, `[SAMPLE]_context_calls.tsv`, `[SAMPLE]_ecDNA_counts.tsv`, `[SAMPLE]_feature_basic_properties.tsv`

</details>

### ECCsplorer

Black-box [ECCsplorer](https://github.com/Schmidtlinn/ECCsplorer) integration (`--circle_identifier eccsplorer`). eccDNA rows are processed with `ECCSPLORER`; when a `pair`-matched gDNA row is present, `ECCSPLORER_WITH_CONTROL` is used.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/eccsplorer/`**

- `[SAMPLE]_candidates.bed`: eccDNA candidate regions.
- `[SAMPLE]_junction_reads.txt`: junction reads supporting candidates.
- `[SAMPLE]_lowconf_ecc_regions.bed`: low-confidence candidate regions.
- `[SAMPLE]_ecc_sequences.fasta`: candidate eccDNA sequences.
- `[SAMPLE]_alignment_stats.txt`: alignment statistics.
- `[SAMPLE]_eccpipe_results/`: ECCsplorer result tree.

</details>

### ecc_finder (black-box)

`--circle_identifier ecc_finder_map_sr` / `ecc_finder_asm_sr` (short read) and `ecc_finder_map_ont` / `ecc_finder_asm_ont` (long read) run the native [ecc_finder](https://github.com/ueda0413/ECC_finder) scripts.

<details markdown="1">
<summary>Output files</summary>

**Output directories:**

- `results/long_read/eccfinder/map/[SAMPLE]/` — `[SAMPLE].csv` + `[SAMPLE].fasta` (map mode)
- `results/long_read/eccfinder/asm/[SAMPLE]/` — `[SAMPLE].csv` + `[SAMPLE].fasta` (asm mode)

</details>

### ECCsplorer slim

Modular re-implementation of ECCsplorer (`--circle_identifier eccsplorer_map_slim`, `eccsplorer_clu_slim`, `eccsplorer_all_slim`): segemehl + haarz split-read detection, makewindows + coverage + peak/discordant detection, candidate extraction, RepeatExplorer2 clustering (`clu`), comparative BLAST (`all`).

<details markdown="1">
<summary>Output files</summary>

**Output directories (under `results/eccsplorer_slim/`):**

- `clu_prepare/`, `repeatexplorer2/`, `clu_candidates/` — clu chain (RepeatExplorer2 seqclust)
- `bam/`, `haarz/`, `peak_detect/`, `dr_detect/`, `candidates/`, `coverage/`, `normalized/`, `plots/`, `report/` — map chain
- `blast_combineddb/`, `blast_annotate/` — BLAST annotation (when `eccsplorer_database` is set)

</details>

### ecc_finder slim (short-read)

Modular ecc_finder for short reads (`ecc_finder_map_sr_slim` / `ecc_finder_asm_sr_slim`), reusing the preprocessed BAM: name-sorted BAM → Genrich peak calling → TideHunter split detection → merge + score; `asm_sr` uses nf-core Unicycler → assembly filter.

<details markdown="1">
<summary>Output files</summary>

**Output directories (under `results/ecc_finder_slim/`):**

- `genrich/` — Genrich peak calls
- `tidehunter/` — TideHunter split-read calls
- `split_detect/` — split/discordant-read BED
- `merge_score/` — merged and scored eccDNA candidates (CSV + FASTA)
- `asm_filter/` — filtered assembly candidates
- `distribution/` — candidate size distribution plots

</details>

## Long-read branch

Long-read processing is driven by per-row `platform`, `assay`, `datatype`, `concatemer` and `read_type`; `--long_read_identifier` selects detection engines.

### Long-read preprocessing

`LONG_READ_PREPROCESSING` runs NanoPlot QC and platform-specific preprocessing:

- PacBio: `PBCCS` (chunked by `ccs_chunk_size`) → `SAMTOOLS_CAT` → `LIMA` for `subreads` / `hifi_bam` entrypoints; `cleaned_fastq` is passed through.
- ONT: `PYCHOPPER` (when `--primers` is given) or `CHOPPER` for `raw_fastq`; `cleaned_fastq` is passed through.

<details markdown="1">
<summary>Output files</summary>

- `results/long_read/qc/nanoplot/[SAMPLE]/` — NanoPlot QC report.
- `results/long_read/preprocessing/{pbccs,lima,chopper,pychopper}/[SAMPLE]/` — intermediates (published when `save_long_read_intermediate` is enabled, `true` in `-profile server`).

</details>

### Long-read WGS background

`datatype=gdna` long-read rows (e.g. `assay=wgs`) run `LONG_READ_REFERENCE`: `minimap2` (preset from `read_type`) → `SAMTOOLS_SORT/INDEX` → `MOSDEPTH`. No detection engine is ever run on these rows.

<details markdown="1">
<summary>Output files</summary>

- `results/long_read/reference/minimap2/` — reference alignments (when `save_long_read_intermediate` is enabled).
- `results/mosdepth/[SAMPLE]/` — coverage summary / regions BED / global distribution.

</details>

### CReSIL

[CReSIL](https://gitlab.com/visanu/cresil) detects eccDNA from ONT long reads (default medaka consensus model for ONT; PacBio rows are never routed to CReSIL). Container: `quay.io/bioinfortools/cresil`.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/long_read/cresil/[SAMPLE]/`**

- `[SAMPLE].trim.txt` — trim step log.
- `[SAMPLE].eccDNA_final.txt` — identify result table.
- `cresil_run/`, `cresil_result/` — native CReSIL run directories.
- `wgls/` — whole-genome long-read (WGLS) identify outputs (when `identify_wgls` runs).
- `annotate/` — `*_gene.annotate.txt`, `*_CpG.annotate.txt`, `*_repeat.annotate.txt`, `*_variant.annotate.txt`, `cresil_gAnnotation/`.
- `visualize/` — `*_for_Circos` configuration files.

</details>

### FLED

[FLED](https://github.com/ejbs-lab/fled) identifies eccDNA junction events from long reads (container `quay.io/bioinfortools/fled`).

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/long_read/fled/[SAMPLE]/`**

- `[SAMPLE].fled_junctions.txt` — merged junction events (OnesegJunction + MulsegFullJunction).
- `[SAMPLE].DiGraph.OnesegJunction.out`, `[SAMPLE].DiGraph.MulsegFullJunction.out` — native runtime event tables.
- `[SAMPLE].DiGraph.OnesegJunction.fa`, `[SAMPLE].DiGraph.MulsegFullJunction.fa` — junction sequences.

</details>

### Flye + circular-contig remapping

[Flye](https://github.com/fenderglass/Flye) assembles long reads; circular contigs (`circ.=Y` in `assembly_info.txt`) are extracted and mapped back to the reference with a Flye-specific `minimap2 -x asm5` subworkflow (`FLYE_MINIMAP2_ASM5`), followed by coordinate collapsing and per-sample QC.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/long_read/flye/[SAMPLE]/`**

- Flye assembly outputs (`assembly.fasta`, `assembly_info.txt`, `assembly_graph.gfa`, …).

**Output directory: `results/long_read/flye_minimap2_asm5/[SAMPLE]/`**

- `[SAMPLE].circ_ids.txt`: contig IDs selected by `circ.=Y`.
- `[SAMPLE].flye_circ.fasta`: the corresponding assembled circular-contig sequences.
- `[SAMPLE].bam` and its BAI/CSI index: sorted reference-genome alignments.
- `[SAMPLE]_all.bed` (BED6): alignments retaining original contig IDs in column 4.
- `[SAMPLE].collapsed.bed` (BED7): genomic candidate loci after MAPQ filtering and coordinate collapsing; column 7 is contig/query support, not raw read support.
- `[SAMPLE].remap_qc.tsv`: total, circular, extracted, mapped, high-MAPQ and unmapped contig counts, collapsed locus count, and empty-result status.

Remapping uses the same reference recorded for the original run. Coordinates follow that reference's sequence naming (the naming used by the accompanying annotation GFF) — e.g. `Alopecurus_myosuroides_v1.fa` yields `Chr0`–`Chr7` (NCBI `CM054057`–`CM054063` are the same assembly under different names), and `Nicotiana_benthamiana_v1.fa` yields `Chr1`…. No coordinate conversion is applied. `FLYE_MINIMAP2_ASM5:SAMTOOLS_INDEX_REMAP` honours `use_csi_index` (sets `-c`) for plant chromosomes > 512 Mb.

</details>

### ecc_finder ONT slim

The long-read `eccfinder` identifier runs `ECC_FINDER_ONT_SLIM` (`--eccfinder_mode map|asm|both`):

- **map** (default): `minimap2` (preset from `read_type`, not hard-coded) → PAF filtering → `TideHunter` unit splitting (only when `concatemer=true`) → unit re-alignment → `Genrich` → merge to the official 6-column CSV (`refID, rstart, rend, read_number, repeat_unit, ecc_len`) + FASTA (`>{refID}:{rstart}-{rend}`) + length distribution plot.
- **asm**: `TideHunter` consensus → `cd-hit-est` clustering → singleton removal; output FASTA is remapped by `REMAP_ASSEMBLED_CIRCLES` (`collapse_circle_alignments.py`).
- `concatemer=false` (linearized RCA / T7 debranching) skips TideHunter and runs minimap2 → Genrich → merge only.
- `asm` branch only runs for `concatemer=true` and `read_type != clr`.

<details markdown="1">
<summary>Output files</summary>

**Output directories (under `results/ecc_finder_slim/ont/`):**

- `unit/`, `asm_tidehunter/`, `cdhit/` — TideHunter / cd-hit outputs
- `minimap2/`, `genrich_prep/`, `genrich/` — alignment and peak calling
- `paf_filter/` — filtered PAF
- `ont_merge/` — `[SAMPLE].csv`, `[SAMPLE].fasta`, length distribution
- `ont_asm/` — asm-mode consensus FASTA
- `distribution/` — `[SAMPLE].distribution.png`
- `read_bam/`, `unit_bam/` — sorted BAM intermediates

Remapped asm-mode results are published under `results/long_read/remap/minimap2/` and `<outdir>/intermediate/...` per the remap subworkflow configuration.

</details>

### CircleSeeker

[CircleSeeker](https://github.com/leoxqy/CircleSeeker) is an optional long-read eccDNA detection engine (enabled by adding `circleseeker` to `--long_read_identifier`). It only runs for `assay=rca + concatemer=true + read_type=hifi` samples. It detects and classifies eccDNA from PacBio HiFi reads using two evidence-based callers: the CtcReads-Caller (tandem repeat / concatemer evidence, producing "Confirmed" eccDNA) and the SplitReads-Caller (split-read / junction evidence, producing "Inferred" eccDNA). EccDNA are classified as Unique (UeccDNA), Multiple (MeccDNA) or Chimeric (CeccDNA).

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/long_read/circleseeker/[SAMPLE]/`**

- `[SAMPLE]_eccDNA_summary.csv` — combined table of all detected eccDNA (eccDNA_id, type, state, chr, start, end, strand, length, location, segment_count, read_count, copy_number, confidence, inferred_reads)
- `[SAMPLE]_eccDNA_all.fasta` — sequences of all detected eccDNA
- `[SAMPLE]_eccDNA_reads.csv` — per-read support table (read_name, copy_number, match_degree, identity, mapq)
- `[SAMPLE]_eccDNA_regions.csv` — per-region table (region_idx, chr, start, end, strand, length, role)
- `[SAMPLE]_summary.txt` — summary statistics text report
- `[SAMPLE]_report.html` — interactive HTML report
- `UeccDNA/`, `MeccDNA/`, `CeccDNA/` — per-type subdirectories with `*.bed` and `*.fasta` files
- Optional `[SAMPLE]_Confirmed_*` / `[SAMPLE]_Inferred_*` / `[SAMPLE]_merged_output.csv` outputs

</details>

### CIDER-Seq2

[CIDER-Seq2](https://github.com/devang-mehta/ciderseq2) five-step pipeline for `assay=ciderseq` rows: separate → align → deconcat → annotate → phase. Requires `--ciderseq_config`, `--ciderseq_blastdb`, `--ciderseq_align_targets`, `--ciderseq_protein_db`.

<details markdown="1">
<summary>Output files</summary>

**Output directory: `results/long_read/ciderseq/[SAMPLE]/`**

- `separate/` — BLASTn read binning per genome
- `align/` — MUSCLE end trimming per genome
- `deconcat/` — DeConcat monomer extraction per genome
- `annotate/` — tBLASTn ORF annotation per genome
- `phase/` — sequence phasing per genome
- `eccdna/` — optional `cs-eccDNA.py` host-genome screen (when `--ciderseq_host_genome` is provided)

</details>
