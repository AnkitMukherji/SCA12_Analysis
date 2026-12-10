#!/usr/bin/env bash

set -euo pipefail

###############################################################################
# FLAIR QUANTIFY - PPP2R2B 5' RACE
#
# FLAIR quantify manifest format:
#
#     sample_id    condition    batch    reads.fastq
#
# IMPORTANT:
#     Do NOT use underscores in the first three fields.
#
# We also intentionally DO NOT use --sample_id_only because FLAIR downstream
# diffexp/diffsplice workflows use the concatenated metadata:
#
#     sampleID_condition_batch
#
###############################################################################

# =============================================================================
# Main paths
# =============================================================================

WORK="/mnt/faruq2/lab_users/ankit/nanopore_analysis/MF_5RACE_PPP2R2B_29082025/analysis_long_read"

FLAIR_DIR="${WORK}/flair/separate_bam_flair"

BAM_DIR="${WORK}/alignment/ppp2r2b_bam"

QUANT_DIR="${FLAIR_DIR}/flair_quantify"
FASTQ_DIR="${QUANT_DIR}/quantify_fastq"
TEMP_DIR="${QUANT_DIR}/temp"

mkdir -p "${FASTQ_DIR}" "${QUANT_DIR}" "${TEMP_DIR}"

# =============================================================================
# FLAIR combine output directories
# =============================================================================

COMBINE_DIR="${FLAIR_DIR}/flair_combine"

# =============================================================================
# Combined transcriptomes
# =============================================================================

ISOFORM_FA="${COMBINE_DIR}/PPP2R2B_short_read_junctions.fa"
ISOFORM_BED="${COMBINE_DIR}/PPP2R2B_short_read_junctions.bed"

# =============================================================================
# Parameters
# =============================================================================

THREADS=30

###############################################################################
# EXPERIMENTAL METADATA
###############################################################################

# =============================================================================
# Disease status
#
# Allowed values:
#
#     CaseGait
#     CaseTremor
#     Control
#
# Do NOT use underscores.
# =============================================================================

GOC29_STATUS="Control"
S150_STATUS="CaseGait"
AT2555_STATUS="CaseTremor"

# =============================================================================
# Sequencing batch
#
# Do NOT use underscores.
# =============================================================================


GOC29_BATCH="B1"
S150_BATCH="B1"
AT2555_BATCH="B1"

###############################################################################
# STEP 1
# Check PPP2R2B BAM files
###############################################################################

echo
echo "======================================================================"
echo "Checking PPP2R2B BAM files"
echo "======================================================================"
echo

BAMS=("${BAM_DIR}"/*.PPP2R2B.bam)

echo

###############################################################################
# STEP 2
# Convert PPP2R2B BAM -> FASTQ
###############################################################################

echo
echo "======================================================================"
echo "Converting PPP2R2B BAM files to FASTQ"
echo "======================================================================"
echo


for BAM in "${BAMS[@]}"
do
    SAMPLE=$(basename "${BAM}" .PPP2R2B.bam)
    FASTQ="${FASTQ_DIR}/${SAMPLE}.fastq.gz"

    echo
    echo "----------------------------------------------------------------------"
    echo "Sample: ${SAMPLE}"
    echo "----------------------------------------------------------------------"

    echo
    echo "Input BAM:"
    echo "${BAM}"

    echo
    echo "Output FASTQ:"
    echo "${FASTQ}"

    # -------------------------------------------------------------------------
    # Convert BAM -> FASTQ
    #
    # Nanopore reads are single-end.
    #
    # samtools fastq restores the sequence and quality information from the BAM.
    # -------------------------------------------------------------------------

    samtools fastq \
        -@ "${THREADS}" \
        "${BAM}" \
        | gzip -c > "${FASTQ}"

    echo
    echo "FASTQ created successfully."

done

###############################################################################
# STEP 3
# FASTQ QC
###############################################################################

echo
echo "======================================================================"
echo "FASTQ summary"
echo "======================================================================"
echo


for FASTQ in "${FASTQ_DIR}"/*.fastq.gz
do

    SAMPLE=$(basename "${FASTQ}" .fastq.gz)
    READS=$(zcat "${FASTQ}" | awk 'END {print NR/4}')

    printf "%-30s %12s reads\n" \
        "${SAMPLE}" \
        "${READS}"

done

echo

###############################################################################
# STEP 4
# Create FLAIR quantify manifest
###############################################################################

# =============================================================================
# FLAIR manifest format:
#
# sample_id    condition    batch    reads.fastq
#
#
# IMPORTANT:
#
# FLAIR documentation specifies that underscores should NOT occur within
# the first three fields.
#
# Example FLAIR output column:
#
#     GOC29N1_CaseNeuron_B1
#
#
# The underscores separating the metadata fields are introduced by FLAIR.
# There are NO underscores inside the individual metadata fields.
# =============================================================================

MANIFEST="${QUANT_DIR}/reads_manifest.tsv"

# =============================================================================
# Construct manifest
# =============================================================================

printf '%s\t%s\t%s\t%s\n' \
    "GOC29N1"  "${GOC29_STATUS}Neuron"  "$GOC29_BATCH"  "${FASTQ_DIR}/5RACE_GOC29_NEURON.fastq.gz" \
    "GOC29S1"  "${GOC29_STATUS}NSC"     "$GOC29_BATCH"  "${FASTQ_DIR}/5RACE_GOC29_NSC.fastq.gz" \
    "S150N1"   "${S150_STATUS}Neuron"   "$S150_BATCH"   "${FASTQ_DIR}/5RACE_150_NEURON.fastq.gz" \
    "S150S1"   "${S150_STATUS}NSC"      "$S150_BATCH"   "${FASTQ_DIR}/5RACE_150_NSC.fastq.gz" \
    "AT2555N1" "${AT2555_STATUS}Neuron" "$AT2555_BATCH" "${FASTQ_DIR}/5RACE_AT2555_NEURON.fastq.gz" \
    "AT2555S1" "${AT2555_STATUS}NSC"    "$AT2555_BATCH" "${FASTQ_DIR}/5RACE_AT2555_NSC.fastq.gz" \
    > "$MANIFEST"

###############################################################################
# STEP 5
# Validate manifest
###############################################################################

echo
echo "======================================================================"
echo "FLAIR QUANTIFY MANIFEST"
echo "======================================================================"
echo

column -t -s $'\t' "${MANIFEST}" || cat "${MANIFEST}"

echo

# =============================================================================
# Check exactly four fields
# =============================================================================

echo "Checking manifest column count..."


awk -F'\t' '

NF != 4 {

    print "ERROR: Manifest line " NR \
          " contains " NF \
          " fields instead of 4."

    print $0

    error=1
}

END {

    if (error)
        exit 1

}

' "${MANIFEST}"


echo "Manifest contains exactly four columns."


# =============================================================================
# Check for underscores in first three fields
# =============================================================================

echo
echo "Checking first three fields for underscores..."


awk -F'\t' '

$1 ~ /_/ || $2 ~ /_/ || $3 ~ /_/ {

    print "ERROR: Underscore detected in first three manifest fields."
    print "Line:", NR
    print $0

    error=1
}

END {

    if (error)
        exit 1

}

' "${MANIFEST}"


echo "No underscores detected in first three fields."

# =============================================================================
# Check duplicate sample IDs
# =============================================================================

echo
echo "Checking for duplicate sample IDs..."

DUPLICATES=$(cut -f1 "${MANIFEST}" | sort | uniq -d)


if [[ -n "${DUPLICATES}" ]]; then

    echo
    echo "ERROR: Duplicate sample IDs detected:"
    echo
    echo "${DUPLICATES}"

    exit 1

fi

echo "All sample IDs are unique."

# =============================================================================
# Check FASTQ files from manifest
# =============================================================================

echo
echo "Checking FASTQ files..."
echo


while IFS=$'\t' read -r SAMPLE CONDITION BATCH FASTQ
do

    printf "%-12s %-18s %-8s " \
        "${SAMPLE}" \
        "${CONDITION}" \
        "${BATCH}"


    if [[ -s "${FASTQ}" ]]; then

        echo "FASTQ OK"

    else

        echo "FASTQ MISSING"

        echo
        echo "ERROR: FASTQ not found:"
        echo
        echo "    ${FASTQ}"

        exit 1

    fi

done < "${MANIFEST}"

###############################################################################
# STEP 6
# Check FLAIR combined transcriptomes
###############################################################################

echo
echo "======================================================================"
echo "Checking FLAIR combined transcriptomes"
echo "======================================================================"
echo

# =============================================================================
# Short-read-junction transcriptome
# =============================================================================

[[ -s "${ISOFORM_FA}" ]] || {

    echo "ERROR: Short-junction combined FASTA not found:"
    echo
    echo "${ISOFORM_FA}"
    echo

    exit 1
}


[[ -s "${ISOFORM_BED}" ]] || {

    echo "ERROR: Short-junction combined BED not found:"
    echo
    echo "${ISOFORM_BED}"
    echo

    exit 1
}


echo "SHORT-READ-JUNCTION TRANSCRIPTOME"
echo

echo "FASTA:"
echo "${ISOFORM_FA}"

echo

echo "BED:"
echo "${ISOFORM_BED}"

echo

###############################################################################
# STEP 7
# FLAIR quantify
#
# SHORT-READ RNA-SEQ JUNCTION-SUPPORTED TRANSCRIPTOME
###############################################################################

echo
echo "======================================================================"
echo "FLAIR QUANTIFY"
echo "Short-read RNA-seq-junction transcriptome"
echo "======================================================================"
echo

flair quantify \
    -r "${MANIFEST}" \
    -i "${ISOFORM_FA}" \
    --isoform_bed "${ISOFORM_BED}" \
    -o "${QUANT_DIR}/PPP2R2B_short_junction" \
    -t "${THREADS}" \
    --tpm \
    --generate_map \
    --output_bam \
    --temp_dir "${TEMP_DIR}" \
    --stringent \
    --check_splice

echo
echo "Short-read-junction quantification complete."
echo
