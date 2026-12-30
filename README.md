# PfAAT1_LD_Analysis

This workflow computes r² for every inter-chromosomal pair of SNPs passing
filters, builds an empirical null distribution from those pairs, and locates
the *pfcrt* K76T – *pfaat1* S258L pair within it to give an empirical p-value
for each population and year. Because SNPs on different chromosomes are
unlinked, that p-value is simply the fraction of inter-chromosomal pairs whose
r² is at least as high as the target's — a p of 0.01 means the pair is more
strongly correlated than 99% of unlinked pairs in the same samples. To allow
broad comparisons across Africa while acknowledging regional diversity,
samples are grouped into West Africa (AF_W) and East Africa (AF_E) as defined
by MalariaGEN; a per-country analysis of West Africa is included to show the
within-region variation these groupings average over.

## Data access

Running the notebook in Google Colab connects directly to the MalariaGEN Pf8
Google Cloud Storage bucket, so the full sequence data never needs to be
downloaded. See the
[MalariaGEN cloud data access instructions](https://malariagen.github.io/parasite-data/cloud_data_access/parasite-cloud-data-access.html)
for obtaining access.

## Input

**Samples_for_LD_Analysis.csv** is the only file that must be uploaded. It
carries Sample, Year, Population and Fws, and restricts the analysis to
effectively monoclonal infections (Fws ≥ 0.90) beyond the QC applied during
Pf8 curation.

**Pf8_PfCRT_genotypes.csv** and **Pf8_PfAAT1_genotypes.csv** are Pf-HaploAtlas
exports, included for independent calculation of allele frequencies and
linkage over time. The notebook does not read them.


## Runtime

The export from the Zarr store takes roughly 2.5 h and is **disabled by
default** (`RUN_EXPORT = False` in Section 8). It writes one VCF per group to
Google Drive; Section 7 restores them on every later run, so the notebook only
needs the slow step once. Relatedness analysis is about 95 min and the LD sweep
about 45 min; everything else runs in minutes.

## Output

Written to `MyDrive/pf8_ld/`:

- `interchr_ld_summary.csv` — background r², target r², empirical p per group
- `pair_stats.csv` — haplotype counts, D, D′, r² and r²max per group
- `SupplementaryTable_AFW_country_LD.csv` — the same at country × year resolution
- `ld/<group>/r2_histogram.csv` — the empirical null each p-value is drawn from
- `floor_sensitivity.csv` — empirical p across a range of r² thresholds
- `figures/` — publication figures

## Dependencies

Installed by Section 1: `malariagen_data`, PLINK 2, bcftools, tabix.
Section 10 additionally builds [hmmIBD-rs](https://github.com/bguo068/hmmibd-rs)
and [hmmIBD](https://github.com/glipsnort/hmmIBD).

PLINK 2 version used: `<paste the output of plink2 --version>`. The behaviour of
`--r2-unphased` has changed across alpha releases.

## Citation

Kane J, et al. (in review).
