#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/faruq2/lab_users/ankit/nanopore_analysis/MF_5RACE_PPP2R2B_29082025/analysis_long_read"
GENOME="/mnt/faruq2/lab_data/reference/human_ref/hg38/dragen_fasta/hg38.fa"
CAPPED_GTF="$DIR/reference/GCF_000001405.40_GRCh38.p14_genomic_ucsc_nomenclature_empty_transcripts_removed.primer_capped.gtf"
OUT="$DIR/isoquant"

LONG_READ_BAMS=(
    "$DIR/alignment/ppp2r2b_bam/5RACE_150_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_AT2555_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_150_NSC.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_AT2555_NSC.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_GOC29_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_GOC29_NSC.PPP2R2B.bam"
)

LABELS=(
    "Case_Neuron_1"
    "Case_Neuron_2"
    "Case_NSC_1"
    "Case_NSC_2"
    "Control_Neuron"
    "Control_NSC"
)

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

isoquant \
    --reference "$GENOME" \
    --genedb "$CAPPED_GTF" \
    --bam "${LONG_READ_BAMS[@]}" \
    --labels "${LABELS[@]}" \
    --illumina_bam "${SHORT_READ_BAMS[@]}" \
    --data_type nanopore \
    --matching_strategy default \
    --splice_correction_strategy default_ont \
    --model_construction_strategy default_ont \
    --analysis quantification transcript_discovery exon_quantification \
    --polya_requirement never \
    --use_replicas false \
    --check_canonical \
    --sqanti_output \
    --large_output read_info read2transcripts corrected_bed \
    --process_only_chr chr5 \
    --threads 16 \
    --force \
    --prefix PPP2R2B \
    --output "$OUT/primary" \
    2>&1 | tee "$OUT/logs/primary.log"

EMPTY_DIR="$OUT/isoquant_empty_chr5"
VIZ_DIR="$OUT/viz"

mkdir -p "EMPTY_DIR" "VIZ"

# Move empty files outside of the primary directory
find primary/PPP2R2B -maxdepth 1 -type f -name 'PPP2R2B_chr5.*' -size 0 -exec mv -t "$EMPTY_DIR" -- {} +

# Gene to visualize
echo "PPP2R2B" >> gene_to_viz.txt

# Visualize using isoquant
isoquant-visualize primary --gene_list gene_to_viz.txt --viz_output viz --counts
