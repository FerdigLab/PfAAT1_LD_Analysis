#!/usr/bin/env bash
#
# Convert one region-year VCF into PLINK 2 PGEN format.
#
# USAGE:
#   bash prepLD.sh <input.vcf.gz> [threads]
#
# ARGUMENTS:
#   $1 = Input bgzipped VCF for ONE population subset (e.g. AF_E_1995.vcf.gz).
#   $2 = Number of PLINK threads (optional; default: 8).
#
# OUTPUT:
#   <input-prefix>.uniq.pgen
#   <input-prefix>.uniq.pvar
#   <input-prefix>.uniq.psam
#
# IMPORTANT:
#   This script does not subset samples by region or year. The input VCF
#   must already contain the intended region-year population.
#   Use subset
#

set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash prepLD.sh <input.vcf.gz> [threads]" >&2
    exit 1
fi

VCF_IN="$1"                  # $1: path to the input .vcf.gz file
THREADS="${2:-8}"            # $2: optional thread count; defaults to 8

PLINK2="~/PathToPlink/plink2"  # Update this path for your system

if [[ ! -f "$VCF_IN" ]]; then
    echo "ERROR: Input VCF not found: $VCF_IN" >&2
    exit 1
fi

if [[ ! -x "$PLINK2" ]]; then
    echo "ERROR: PLINK 2 executable not found or not executable: $PLINK2" >&2
    exit 1
fi

# Remove the .vcf.gz suffix to create the output prefix.
OUT_PREFIX="${VCF_IN%.vcf.gz}.uniq"

"$PLINK2" \
    --vcf "$VCF_IN" \
    --make-pgen \
    --out "$OUT_PREFIX" \
    --set-all-var-ids '@:#:$r:$a' \
    --new-id-max-allele-len 200 \
    --allow-extra-chr \
    --chr-set 14 no-xy no-mt \
    --threads "$THREADS"

echo "PLINK 2 preparation complete: $OUT_PREFIX"
