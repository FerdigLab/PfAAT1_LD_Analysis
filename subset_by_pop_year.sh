#!/bin/bash
# Usage: bash subset_by_pop_year.sh Pf8_samples.vcf.gz Samples_for_LD_Analysis.csv [outdir]
set -euo pipefail

VCF=$1
CSV=$2
OUT=${3:-subsets}
mkdir -p "$OUT/sample_lists"
rm -f "$OUT"/sample_lists/*.txt

# One sample list per population/year, keeping Fws >= 0.9 (AF-E -> AF_E)
tr -d '\r' < "$CSV" | awk -F',' -v dir="$OUT/sample_lists" '
    NR > 1 && $4 != "" && $4 + 0 >= 0.9 {
        pop = $3; gsub(/-/, "_", pop)
        f = dir "/" pop "_" $2 ".txt"
        print $1 >> f; close(f)
    }'

# Subset the VCF once per list
for list in "$OUT"/sample_lists/*.txt; do
    name=$(basename "$list" .txt)
    echo "$name: $(wc -l < "$list") samples listed"
    bcftools view -S "$list" --force-samples --threads 4 -O z -o "$OUT/$name.vcf.gz" "$VCF"
    bcftools index -t "$OUT/$name.vcf.gz"
done
