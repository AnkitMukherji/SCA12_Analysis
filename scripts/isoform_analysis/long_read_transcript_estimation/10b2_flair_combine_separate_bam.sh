#!/usr/bin/env bash

set -euo pipefail

###############################################################################
# FLAIR COMBINE
#
# Combine sample-wise PPP2R2B transcriptomes generated using:
#
#   Short-read RNA-seq junctions from STAR/DRAGEN SJ.out.tab
#
###############################################################################


# =============================================================================
# Paths
# =============================================================================

WORK="/mnt/faruq2/lab_users/ankit/nanopore_analysis/MF_5RACE_PPP2R2B_29082025/analysis_long_read"
FLAIR_DIR="${WORK}/flair/separate_bam_flair/flair_transcriptome"
COMBINE_DIR="${WORK}/flair/separate_bam_flair/flair_combine"

mkdir -p "${COMBINE_DIR}"


# =============================================================================
# Samples
# =============================================================================

# GOC29_NSC is absent because matched short-read RNA-seq junctions
# are not available.

SAMPLES=(
    "5RACE_GOC29_NEURON"
    "5RACE_150_NEURON"
    "5RACE_150_NSC"
    "5RACE_AT2555_NEURON"
    "5RACE_AT2555_NSC"
)


###############################################################################
# Function to locate FLAIR transcriptome output files
###############################################################################

find_flair_file() {

    SAMPLE_DIR=$1
    PATTERN=$2

    find "${SAMPLE_DIR}" \
        -maxdepth 1 \
        -type f \
        -name "${PATTERN}" \
        | head -n 1
}


###############################################################################
# Function to construct a FLAIR combine manifest
###############################################################################

make_manifest() {

    TRANSCRIPTOME_DIR=$1
    MANIFEST=$2
    shift 2

    SAMPLES=("$@")

    echo
    echo "======================================================================"
    echo "Creating FLAIR manifest"
    echo "======================================================================"
    echo

    > "${MANIFEST}"

    for SAMPLE in "${SAMPLES[@]}"
    do

        SAMPLE_DIR="${TRANSCRIPTOME_DIR}/${SAMPLE}"

        echo "Sample: ${SAMPLE}"

        # ---------------------------------------------------------------------
        # Check sample directory
        # ---------------------------------------------------------------------

        if [[ ! -d "${SAMPLE_DIR}" ]]; then
            echo "ERROR: Sample directory not found:"
            echo "${SAMPLE_DIR}"
            exit 1
        fi


        # ---------------------------------------------------------------------
        # Locate FLAIR output files
        # ---------------------------------------------------------------------

        BED=$(find_flair_file "${SAMPLE_DIR}" "*isoforms.bed")
        FA=$(find_flair_file "${SAMPLE_DIR}" "*isoforms.fa")
        READMAP=$(find_flair_file "${SAMPLE_DIR}" "*isoform.read.map.txt")


        # ---------------------------------------------------------------------
        # BED is mandatory
        # ---------------------------------------------------------------------

        if [[ -z "${BED}" ]]; then
            echo "ERROR: isoforms BED not found for ${SAMPLE}"
            echo "Directory:"
            echo "${SAMPLE_DIR}"
            exit 1
        fi


        # ---------------------------------------------------------------------
        # Print detected files
        # ---------------------------------------------------------------------

        echo "BED:"
        echo "${BED}"

        if [[ -n "${FA}" ]]; then
            echo "FASTA:"
            echo "${FA}"
        else
            echo "FASTA: NOT FOUND"
        fi

        if [[ -n "${READMAP}" ]]; then
            echo "Read map:"
            echo "${READMAP}"
        else
            echo "Read map: NOT FOUND"
        fi


        # ---------------------------------------------------------------------
        # Manifest format:
        #
        # sample_name
        # sample_type
        # isoforms.bed
        # isoforms.fa
        # combined.isoform.read.map.txt
        #
        # We expect all three files because they are useful downstream.
        # ---------------------------------------------------------------------

        if [[ -z "${FA}" ]]; then
            echo "ERROR: FASTA missing for ${SAMPLE}"
            echo "FLAIR combine can run without FASTA, but FASTA output would"
            echo "not be generated. Stopping so this can be checked."
            exit 1
        fi

        if [[ -z "${READMAP}" ]]; then
            echo "ERROR: isoform read-map file missing for ${SAMPLE}"
            echo "Stopping because read support information is important"
            echo "for downstream isoform filtering."
            exit 1
        fi


        # ---------------------------------------------------------------------
        # Add manifest entry
        # ---------------------------------------------------------------------

        printf "%s\tisoform\t%s\t%s\t%s\n" \
            "${SAMPLE}" \
            "${BED}" \
            "${FA}" \
            "${READMAP}" \
            >> "${MANIFEST}"

        echo

    done
}


###############################################################################
# Combine transcriptomes generated using short-read RNA-seq junctions
###############################################################################

MANIFEST="${COMBINE_DIR}/manifest.tsv"


make_manifest \
    "${FLAIR_DIR}" \
    "${MANIFEST}" \
    "${SAMPLES[@]}"


echo
echo "======================================================================"
echo "Short-read junction manifest"
echo "======================================================================"

column -t -s $'\t' "${MANIFEST}" || cat "${MANIFEST}"

echo


# =============================================================================
# Run FLAIR combine
# =============================================================================

echo
echo "======================================================================"
echo "Running FLAIR combine: RNA-seq-supported transcriptomes"
echo "======================================================================"
echo


flair combine \
    -m "${MANIFEST}" \
    -o "${COMBINE_DIR}/PPP2R2B_short_read_junctions" \
    -w 50 \
    -p 1 \
    -f 5 \
    -c


echo
echo "Short-read junction FLAIR combine completed."
echo
