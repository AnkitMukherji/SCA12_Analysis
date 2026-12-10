#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/faruq2/lab_users/ankit/nanopore_analysis/MF_5RACE_PPP2R2B_29082025/analysis_long_read"
GENOME="/mnt/faruq2/lab_data/reference/human_ref/hg38/dragen_fasta/hg38.fa"
REFSEQ_GTF="$DIR/reference/GCF_000001405.40_GRCh38.p14_genomic_ucsc_nomenclature_empty_transcripts_removed.primer_capped.gtf"
POOLED_BAM="$DIR/flair/pooled/pooled_reads.bam"

OUT="$DIR/isoquant"

SHORT_READ_BAMS=(
    "$DIR/sqanti3/input_data/bams/150_N2.chr5.bam"
    "$DIR/sqanti3/input_data/bams/150_NEU_5JAN1.chr5.bam"
    "$DIR/sqanti3/input_data/bams/150_NEU_5JAN2.chr5.bam"
    "$DIR/sqanti3/input_data/bams/ATC2555_NEU3.chr5.bam"
    "$DIR/sqanti3/input_data/bams/ATC2555_NEU5.chr5.bam"
    "$DIR/sqanti3/input_data/bams/ATC2555_NEU6.chr5.bam"
    "$DIR/sqanti3/input_data/bams/150_NSC_P14.chr5.bam"
    "$DIR/sqanti3/input_data/bams/150_NSC_P8.chr5.bam"
    "$DIR/sqanti3/input_data/bams/ATC2555_NSCP14.chr5.bam"
    "$DIR/sqanti3/input_data/bams/ATC2555_NSCP8.chr5.bam"
    "$DIR/sqanti3/input_data/bams/GOC29_N3.chr5.bam"
    "$DIR/sqanti3/input_data/bams/GOC29_N4.chr5.bam"
    "$DIR/sqanti3/input_data/bams/NEU-GOC-29-SCA12.chr5.bam"
)

samtools quickcheck -v "$POOLED_BAM"

isoquant \
    --reference "$GENOME" \
    --genedb "$REFSEQ_GTF" \
    --bam "$POOLED_BAM" \
    --labels Pooled \
    --illumina_bam "${SHORT_READ_BAMS[@]}" \
    --data_type nanopore \
    --matching_strategy default \
    --splice_correction_strategy default_ont \
    --model_construction_strategy sensitive_ont \
    --analysis quantification transcript_discovery exon_quantification \
    --polya_requirement never \
    --use_replicas false \
    --check_canonical \
    --sqanti_output \
    --large_output read_info read2transcripts corrected_bed \
    --process_only_chr chr5 \
    --threads 16 \
    --prefix PPP2R2B_pooled \
    --output "$OUT/pooled" \
    2>&1 | tee "$OUT/logs/pooled.log"

SAMPLE_DIR="$OUT/pooled/PPP2R2B_pooled"
VIZ_DIR="$OUT/viz/sensitive"
GENE_LIST="$OUT/gene_to_viz.txt"

mkdir -p "$VIZ_DIR"

# Gene to visualize
printf '%s\n' "PPP2R2B" > "$GENE_LIST"

# Visualize using isoquant
isoquant-visualize "$OUT/pooled" --gene_list "$GENE_LIST" --viz_output "$VIZ_DIR" --counts 2>&1 | tee "$OUT/logs/pooled_visualization.log"
