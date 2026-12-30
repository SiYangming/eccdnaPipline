#!/usr/bin/env bash
set -euo pipefail
RB=/home/siyangming/miniforge3/envs/eccEvolution/bin/Rscript
S=/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccEvolution/scripts
R=/home/siyangming/PlanteccDNADB/eccEvolution_S3
O=$R/figures_s3
mkdir -p "$O"
export ECCEVO_ROOT="$R"
export ECCEVO_OUT_ROOT="$O"
export PROJECT_ROOT="/home/siyangming/PlanteccDNADB/eccEvolution_S3"

# 03 wilcoxon + box (figures into full dirs, wilcoxon tables needed by 07)
$RB "$S/03_wilcoxon_box.R" "$R/out/conservation/full_Ath" Ath_allchr_phyloP "$R/out/conservation/full_Ath" "Arabidopsis all chromosomes, S3" phylop
$RB "$S/03_wilcoxon_box.R" "$R/out/conservation/full_Oryza" Oryza_allchr_phyloP "$R/out/conservation/full_Oryza" "Oryza all chromosomes, S3" phylop
$RB "$S/07_wholegenome_phylop_box.R" "$R/out/conservation/full_Ath" Ath_allchr_phyloP "$O/wholegenome_box/Ath" "Arabidopsis all chromosomes, S3" Ath phylop
$RB "$S/07_wholegenome_phylop_box.R" "$R/out/conservation/full_Oryza" Oryza_allchr_phyloP "$O/wholegenome_box/Oryza" "Oryza all chromosomes, S3" Oryza phylop
$RB "$S/06_plot_annotation_matched.R" "$R/out/conservation/full_Ath" Ath_allchr_phyloP "$R/out/conservation/annotation_matched_Ath" "$O/annotation_matched_Ath" "Arabidopsis all chromosomes, S3" Ath phylop
$RB "$S/06_plot_annotation_matched.R" "$R/out/conservation/full_Oryza" Oryza_allchr_phyloP "$R/out/conservation/annotation_matched_Oryza" "$O/annotation_matched_Oryza" "Oryza all chromosomes, S3" Oryza phylop
$RB "$S/08_bar_significance.R" "$R/out/conservation/full_Ath" Ath_allchr_phyloP "$R/out/conservation/annotation_matched_Ath/anno_matched_stats.tsv" "$R/out/conservation/full_Ath/length_bin_stats.tsv" "$O/full_Ath" "Arabidopsis all chromosomes, S3" Ath phylop
$RB "$S/08_bar_significance.R" "$R/out/conservation/full_Oryza" Oryza_allchr_phyloP "$R/out/conservation/annotation_matched_Oryza/anno_matched_stats.tsv" "$R/out/conservation/full_Oryza/length_bin_stats.tsv" "$O/full_Oryza" "Oryza all chromosomes, S3" Oryza phylop
$RB "$S/09_combined_bar_charts.R"
$RB "$S/10_ggpubr_three_forms.R"
echo "[s3plots] done"
