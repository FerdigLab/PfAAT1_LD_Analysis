#!/usr/bin/env bash
#
# prepLD.sh
#
# Batch-convert all compressed VCF files (*.vcf.gz) in a directory
# to PLINK 2 PGEN format.
#
# Usage:
#   ./prepLD.sh [VCF_DIRECTORY] [THREADS]
#
# Examples:
#   ./prepLD.sh
#       Processes all VCFs in the current directory using 8 threads.
#
#   ./prepLD.sh /path/to/region_year_vcfs 16
#       Processes all VCFs in the specified directory using 16 threads.
#
# Output:
#   AF_E_1995.vcf.gz -> AF_E_1995.uniq.pgen/.pvar/.psam
#
# IMPORTANT:
#   Each VCF must already contain the intended region-year samples.
#   This script does not perform sample-level population filtering.

set -euo pipefail

# $1: Directory containing input VCF files (default: current directory).
VCF_DIR="${1:-.}"

# $2: Number of threads PLINK2 uses for each file (default: 8).
THREADS="${2:-8}"

# Path to PLINK2 executable.
PLINK2="~/PathToPlink/jkane22/plink2"

# Check that the input directory exists.
if [[ ! -d "${VCF_DIR}" ]]; then
    echo "ERROR: Input directory does not exist: ${VCF_DIR}" >&2
    exit 1
fi

# Check that PLINK2 is executable.
if [[ ! -x "${PLINK2}" ]]; then
    echo "ERROR: PLINK2 executable not found: ${PLINK2}" >&2
    exit 1
fi

# Expand *.vcf.gz into an array.
# nullglob prevents an unmatched pattern from being treated as a filename.
shopt -s nullglob
VCF_FILES=( "${VCF_DIR%/}"/*.vcf.gz )

# Stop if no VCF files were found.
if (( ${#VCF_FILES[@]} == 0 )); then
    echo "ERROR: No .vcf.gz files found in ${VCF_DIR}" >&2
    exit 1
fi

echo "Found ${#VCF_FILES[@]} VCF file(s)."
echo "Using ${THREADS} thread(s) per file."
echo

# Process each VCF individually.
for VCF_IN in "${VCF_FILES[@]}"; do

    # Remove the .vcf.gz extension and append .uniq.
    # Example: AF_E_1995.vcf.gz -> AF_E_1995.uniq
    OUT_PREFIX="${VCF_IN%.vcf.gz}.uniq"

    echo "============================================================"
    echo "Processing: ${VCF_IN}"
    echo "Output prefix: ${OUT_PREFIX}"
    echo "============================================================"

    "${PLINK2}" \
        --vcf "${VCF_IN}" \
        --make-pgen \
        --out "${OUT_PREFIX}" \
        --set-all-var-ids '@:#:$r:$a' \
        --new-id-max-allele-len 200 \
        --allow-extra-chr \
        --chr-set 14 no-xy no-mt \
        --threads "${THREADS}"

    echo "Finished: ${VCF_IN}"
    echo

done

echo "Preprocessing complete."
echo "Successfully processed ${#VCF_FILES[@]} VCF file(s)."