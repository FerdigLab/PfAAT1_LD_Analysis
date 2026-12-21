#!/usr/bin/env bash
#
# Calculate pairwise interchromosomal LD for one region-year PGEN dataset.
#
# USAGE:
#   bash run_interchr_ld.sh <pgen-prefix> [threads]
#
# ARGUMENTS:
#   $1 = PLINK 2 PGEN file prefix, WITHOUT .pgen/.pvar/.psam.
#        Example: AF_E_1995.uniq
#   $2 = Number of PLINK threads (optional; default: 12).
#
# OUTPUT DIRECTORY:
#   <pgen-prefix-without-.uniq>_LD/
#
# IMPORTANT:
#   The input must represent one region-year population.
#   Only interchromosomal pairs with r2 >= R2_FLOOR are retained by PLINK.
#   Consequently, the resulting mean is conditional on this r2 threshold,
#   not the mean across every possible interchromosomal SNP pair.
#

set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash run_interchr_ld.sh <pgen-prefix> [threads]" >&2
    exit 1
fi

PFILE="$1"                   # $1: PLINK 2 prefix, e.g. AF_E_1995.uniq
THREADS="${2:-12}"            # $2: optional thread count; defaults to 12

PLINK2="~/PathToPlink/plink2"  # Update this path for your system
R2_FLOOR=0.001                # Retain pairs with unphased r2 >= this value

# Chromosome names must match the chromosome labels in the PVAR/VCF files.
CHRS=(
    Pf3D7_01_v3 Pf3D7_02_v3 Pf3D7_03_v3 Pf3D7_04_v3
    Pf3D7_05_v3 Pf3D7_06_v3 Pf3D7_07_v3 Pf3D7_08_v3
    Pf3D7_09_v3 Pf3D7_10_v3 Pf3D7_11_v3 Pf3D7_12_v3
    Pf3D7_13_v3 Pf3D7_14_v3
)

if [[ ! -f "${PFILE}.pgen" || ! -f "${PFILE}.pvar" || ! -f "${PFILE}.psam" ]]; then
    echo "ERROR: Could not find all PGEN files for prefix: $PFILE" >&2
    echo "Expected: ${PFILE}.pgen, ${PFILE}.pvar, and ${PFILE}.psam" >&2
    exit 1
fi

if [[ ! -x "$PLINK2" ]]; then
    echo "ERROR: PLINK 2 executable not found or not executable: $PLINK2" >&2
    exit 1
fi

# Example: AF_E_1995.uniq becomes AF_E_1995_LD/
OUTDIR="${PFILE%.uniq}_LD"
mkdir -p "$OUTDIR"

LD_RAW="${OUTDIR}/interchr.ld.raw"
LD_ALL="${OUTDIR}/interchr.ld.all"
MEAN_FILE="${OUTDIR}/mean_interchr_r2.txt"
HIST_FILE="${OUTDIR}/interchr_r2_histogram.txt"
SIGNAL_FILE="${OUTDIR}/interchr.ld.r2_ge_0.05"

# Start fresh so results from an earlier run are not appended accidentally.
rm -f "$LD_RAW" "$LD_ALL" "$MEAN_FILE" "$HIST_FILE" "$SIGNAL_FILE"
touch "$LD_RAW"

echo "Starting interchromosomal LD for: $PFILE"
echo "Threads: $THREADS"
echo "Minimum retained r2: $R2_FLOOR"

# Iterate over each unique chromosome pair (14 choose 2 = 91 comparisons).
for ((i=0; i<${#CHRS[@]}; i++)); do
    for ((j=i+1; j<${#CHRS[@]}; j++)); do

        CHR_A="${CHRS[i]}"
        CHR_B="${CHRS[j]}"

        echo "Calculating LD: $CHR_A vs $CHR_B"

        "$PLINK2" \
            --pfile "$PFILE" \
            --chr "$CHR_A" "$CHR_B" \
            --r2-unphased inter-chr \
            --ld-window-r2 "$R2_FLOOR" \
            --threads "$THREADS" \
            --out "${OUTDIR}/tmp_ld"

        # PLINK writes a header in each .vcor file. Remove it before
        # appending the pairwise results to the combined raw output.
        awk 'NR > 1' "${OUTDIR}/tmp_ld.vcor" >> "$LD_RAW"

        rm -f "${OUTDIR}"/tmp_ld.*
    done
done

# Keep only rows where chromosome A (column 1) differs from chromosome B
# (column 4). This explicitly enforces the interchromosomal definition.
awk '$1 != $4' "$LD_RAW" > "$LD_ALL"
rm -f "$LD_RAW"

N_PAIRS=$(wc -l < "$LD_ALL" | tr -d ' ')
echo "Retained interchromosomal pairs: $N_PAIRS"

if [[ "$N_PAIRS" -eq 0 ]]; then
    echo "ERROR: No interchromosomal LD pairs were retained." >&2
    exit 1
fi

# Calculate mean r2 across all retained interchromosomal pairs.
# Note: because PLINK applied R2_FLOOR, this is a thresholded mean.
awk '
{
    sum += $7
    n++
}
END {
    if (n > 0) {
        printf "Mean interchromosomal r2 (r2 >= 0.001) = %.8g\n", sum/n
        printf "Number of retained pairs = %d\n", n
    }
}' "$LD_ALL" > "$MEAN_FILE"

# Generate a histogram using bins of width 0.01.
awk '
{
    r2 = $7
    bin = int(r2 * 100) / 100
    hist[bin]++
}
END {
    for (bin in hist) {
        printf "%.2f\t%d\n", bin, hist[bin]
    }
}' "$LD_ALL" | sort -n > "$HIST_FILE"

# Save pairs with r2 >= 0.05 as a separate high-LD subset.
awk '$7 >= 0.05' "$LD_ALL" > "$SIGNAL_FILE"

echo "Mean r2: $(cat "$MEAN_FILE")"
echo "High-LD pairs (r2 >= 0.05): $(wc -l < "$SIGNAL_FILE" | tr -d ' ')"
echo "Completed: $OUTDIR"
