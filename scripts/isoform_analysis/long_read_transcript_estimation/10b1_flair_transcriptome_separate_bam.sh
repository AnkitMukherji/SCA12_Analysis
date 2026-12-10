#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/faruq2/lab_users/ankit/nanopore_analysis/MF_5RACE_PPP2R2B_29082025/analysis_long_read"
GENOME="/mnt/faruq2/lab_data/reference/human_ref/hg38/dragen_fasta/hg38.fa"
REFSEQ_GTF="$DIR/reference/GCF_000001405.40_GRCh38.p14_genomic_ucsc_nomenclature_empty_transcripts_removed.primer_capped.gtf"

JUNCTIONS="$DIR/short_read_junctions/merged"
OUTDIR="$DIR/flair/separate_bam_flair/flair_transcriptome"

LONG_READ_BAMS=(
    "$DIR/alignment/ppp2r2b_bam/5RACE_150_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_AT2555_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_150_NSC.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_AT2555_NSC.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_GOC29_NEURON.PPP2R2B.bam"
    "$DIR/alignment/ppp2r2b_bam/5RACE_GOC29_NSC.PPP2R2B.bam"
)

SAMPLE_NAMES=(
    "5RACE_150_NEURON"
    "5RACE_AT2555_NEURON"
    "5RACE_150_NSC"
    "5RACE_AT2555_NSC"
    "5RACE_GOC29_NEURON"
    "5RACE_GOC29_NSC"
)

SAMPLE_JUNCTIONS=(
    "$JUNCTIONS/150_NEURON.SJ.out.tab"
    "$JUNCTIONS/AT2555_NEURON.SJ.out.tab"
    "$JUNCTIONS/150_NSC.SJ.out.tab"
    "$JUNCTIONS/AT2555_NSC.SJ.out.tab"
    "$JUNCTIONS/GOC29_NEURON.SJ.out.tab"
    ""
)

mkdir -p "$OUTDIR"

for i in "${!SAMPLE_NAMES[@]}"; 
do
    sample="${SAMPLE_NAMES[$i]}"
    bam="${LONG_READ_BAMS[$i]}"
    junction_file="${SAMPLE_JUNCTIONS[$i]}"
    sample_out="$OUTDIR/$sample"

    mkdir -p "$sample_out"

    junction_args=()
    if [[ -n "$junction_file" ]]; then
        [[ -s "$junction_file" ]] || {
            echo "ERROR: Missing matched junction file for $sample: $junction_file" >&2
            exit 1
        }
        junction_args=(--junction_tab "$junction_file" --junction_support 2)
    else
        echo "WARNING: No matched short-read junction file for $sample; omitting --junction_tab."
    fi

    echo "================================================"
    echo "Running FLAIR for $sample"
    echo "Long-read BAM: $bam"
    if [[ -n "$junction_file" ]]; then
        echo "Junction file: $junction_file"
    fi
    echo "================================================"

    flair transcriptome \
        -b "$bam" \
        -g "$GENOME" \
        -f "$REFSEQ_GTF" \
        "${junction_args[@]}" \
        --ss_window 15 \
        --support 5 \
        --stringent \
        --check_splice \
        --end_window 75 \
        --max_ends 1 \
        --filter default \
        -t 24 \
        -o "$sample_out/${sample}_transcriptome" \
        2>&1 | tee "$sample_out/flair_transcriptome.log"
done

echo "Per-sample FLAIR runs completed: $OUTDIR"
