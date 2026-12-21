#!/usr/bin/env bash
#
# summarize_LD.sh
#
# Extract the PfAAT1-PfCRT LD value from the genome-wide
# interchromosomal LD results and compare it against the
# background interchromosomal LD distribution.
#
# Usage:
#   ./summarize_LD.sh <LD_OUTPUT_DIRECTORY>
#
# Example:
#   ./summarize_LD.sh AF_E_1995.uniq_LD
#
# Expected input files:
#   AF_E_1995.uniq_LD/interchr.ld.all
#   AF_E_1995.uniq.psam
#
# Outputs:
#   LD_summary.txt
#   target_pair.ld
#   background.ld
#
# Target variants:
#   PfAAT1 S258L: Pf3D7_06_v3:1215233
#   PfCRT K76T:  Pf3D7_07_v3:403625
#
# IMPORTANT:
#   The background distribution contains only pairs retained
#   by the PLINK2 r2 threshold (currently r2 >= 0.001).
#   The empirical upper-tail proportion is descriptive, not
#   a formal statistical p-value, because SNP pairs are not
#   independent observations.

set -euo pipefail

# ------------------------------------------------------------
# 1. Input arguments and file paths
# ------------------------------------------------------------

# $1: Directory containing the interchromosomal LD results.
#     Example: AF_E_1995.uniq_LD
LD_DIR="${1:?Usage: ./summarize_LD.sh <LD_OUTPUT_DIRECTORY>}"

# Remove trailing slash if supplied.
LD_DIR="${LD_DIR%/}"

# Recover the original PGEN prefix from the LD directory name.
# Example: AF_E_1995.uniq_LD -> AF_E_1995.uniq
PFILE="${LD_DIR%_LD}"

# Extract the population-year name.
# Example: AF_E_1995.uniq -> AF_E_1995
POPULATION="${PFILE##*/}"
POPULATION="${POPULATION%.uniq}"

# Input files.
LD_ALL="${LD_DIR}/interchr.ld.all"
PSAM="${PFILE}.psam"

# Output files.
SUMMARY="${LD_DIR}/LD_summary.txt"
TARGET_FILE="${LD_DIR}/target_pair.ld"
BACKGROUND_FILE="${LD_DIR}/background.ld"

# Target variant positions.
PFAAT1="Pf3D7_06_v3:1215233"
PFCRT="Pf3D7_07_v3:403625"

# ------------------------------------------------------------
# 2. Check that required input files exist
# ------------------------------------------------------------

if [[ ! -f "${LD_ALL}" ]]; then
    echo "ERROR: LD results file not found: ${LD_ALL}" >&2
    exit 1
fi

if [[ ! -f "${PSAM}" ]]; then
    echo "ERROR: Sample file not found: ${PSAM}" >&2
    exit 1
fi

# ------------------------------------------------------------
# 3. Count samples
# ------------------------------------------------------------

# Count individuals in the PSAM file, excluding the header.
N_SAMPLES=$(awk 'NR > 1 {n++} END {print n+0}' "${PSAM}")

# ------------------------------------------------------------
# 4. Extract the PfAAT1-PfCRT target pair
# ------------------------------------------------------------

# In the PLINK2 interchromosomal LD output:
#   Column 3 = Variant ID on chromosome A
#   Column 6 = Variant ID on chromosome B
#   Column 7 = Unphased r2
#
# Match the target chromosome-position prefixes because
# variant IDs also contain reference and alternate alleles.
#
# Check both possible chromosome/variant orders.

awk -v a="${PFAAT1}" -v b="${PFCRT}" '
    NR == 1 && $7 !~ /^[0-9.eE+-]+$/ {next}
    {
        if ((index($3, a) == 1 && index($6, b) == 1) ||
            (index($3, b) == 1 && index($6, a) == 1)) {
            print
        }
    }
' "${LD_ALL}" > "${TARGET_FILE}"

# Confirm that exactly one target pair was found.
N_TARGET=$(wc -l < "${TARGET_FILE}")

if [[ "${N_TARGET}" -ne 1 ]]; then
    echo "ERROR: Expected exactly one PfAAT1-PfCRT pair, found ${N_TARGET}." >&2
    echo "Check that both target variants are present and that their IDs match." >&2
    exit 1
fi

# Extract observed target r2.
TARGET_R2=$(awk '{print $7}' "${TARGET_FILE}")

# ------------------------------------------------------------
# 5. Generate the background LD distribution
# ------------------------------------------------------------

# Exclude the PfAAT1-PfCRT target pair from the background.
# Retain all other interchromosomal pairs.
awk -v a="${PFAAT1}" -v b="${PFCRT}" '
    NR == 1 && $7 !~ /^[0-9.eE+-]+$/ {next}
    {
        is_target = ((index($3, a) == 1 && index($6, b) == 1) ||
                     (index($3, b) == 1 && index($6, a) == 1))

        if (!is_target) {
            print $7
        }
    }
' "${LD_ALL}" > "${BACKGROUND_FILE}"

# ------------------------------------------------------------
# 6. Calculate background LD statistics
# ------------------------------------------------------------

# Calculate:
#   - Number of background SNP pairs
#   - Mean background r2
#   - Number of pairs with r2 below the target
#   - Number of pairs with r2 equal to or above the target
#
# Percentile = percentage of background pairs below target r2.
# Empirical upper-tail proportion = fraction at or above target r2.

STATS=$(awk -v obs="${TARGET_R2}" '
    {
        sum += $1
        n++

        if ($1 < obs) {
            below++
        }

        if ($1 >= obs) {
            above++
        }
    }
    END {
        if (n == 0) {
            print "0 0 0 0 0"
        } else {
            mean = sum / n
            percentile = 100 * below / n
            empirical_p = above / n

            printf "%d %.8f %d %.4f %.8f\n", \
                n, mean, below, percentile, empirical_p
        }
    }
' "${BACKGROUND_FILE}")

read -r N_PAIRS MEAN_R2 N_BELOW PERCENTILE EMPIRICAL_P <<< "${STATS}"

if [[ "${N_PAIRS}" -eq 0 ]]; then
    echo "ERROR: No background LD pairs found." >&2
    exit 1
fi

# ------------------------------------------------------------
# 7. Write summary output
# ------------------------------------------------------------

{
    echo "Population: ${POPULATION}"
    echo "Number of samples: ${N_SAMPLES}"
    echo

    echo "Target variants:"
    echo "PfAAT1: ${PFAAT1}"
    echo "PfCRT:  ${PFCRT}"
    echo

    echo "Observed PfAAT1-PfCRT LD:"
    echo "r2 = ${TARGET_R2}"
    echo

    echo "Background interchromosomal LD:"
    echo "Number of pairs = ${N_PAIRS}"
    echo "Mean r2 = ${MEAN_R2}"
    echo

    echo "Target LD relative to background:"
    echo "Percentile = ${PERCENTILE}%"
    echo "Empirical upper-tail proportion = ${EMPIRICAL_P}"
} > "${SUMMARY}"

# ------------------------------------------------------------
# 8. Print results to terminal
# ------------------------------------------------------------

echo "============================================================"
echo "LD summary complete: ${POPULATION}"
echo "============================================================"
cat "${SUMMARY}"
echo
echo "Summary written to: ${SUMMARY}"