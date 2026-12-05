# Analysis methods and implementation

This document describes the analysis scripts. Execution order is provided in [WORKFLOW.md](../WORKFLOW.md).

## Data preparation

Script 03 constructs a phyloseq object from ASV counts, taxonomy, a tree and metadata. It excludes Unassigned Domain, Chloroplast and Mitochondria, and retains samples with at least 800 reads. ASVs must reach at least 8 reads in one sample, 4 reads in each of two samples, or 3 reads in each of three samples. The filtered object contains 211 samples and 18,790 ASVs.

Sediment and incubation diversity analyses use data rarefied to 6,000 reads; differential abundance analyses use unrarefied counts. The shared inputs are `analysis/input/microcosm_counts.tsv` (unrarefied counts for 3,254 ASVs across 143 bottles), `microcosm_metadata.tsv` and `microcosm_metadata_schema.tsv`. A helper restores column types and factor levels.

## Sediments

Script 06 resamples the filtered object with sediment metadata using seed 999, selects project samples and chooses representatives by station and depth. Surface comparisons include 24 station representatives; depth comparisons include 14 samples from five stations. Script 08 plots ordinations, 09 summarizes and plots composition, and 10 summarizes candidate ASV proportions. Script 09 uses the saved `hydrocarbon_reference_matches.tsv`.

Surface PERMANOVA fits `distance ~ Ecosystem + Region`; the depth model fits `distance ~ Depth + Station`, with permutations restricted within stations. Each comparison uses the sample list exported by the script.

Script 31 produces Table S6 statistics for Shannon, Chao1, PCoA1–3 and overall community composition based on weighted UniFrac. Surface comparisons use the joint `Ecosystem + Region` model. Depth comparisons use `Depth + (1 | Station)` for alpha diversity and PCoA axes, with singular fits retained and marked; overall composition uses PERMANOVA with Station as a fixed effect and permutations restricted within stations. See [Table S6](../analysis/sediment_diversity/table_s6/README.md) for adjustment rules and limitations. Script 31 produces a CSV.

## Incubation communities and ordination

Script 10 prepares rarefied data for 143 bottles. Script 12 fits Shannon, Chao1 and individual PCoA axes using:

```text
response ~ Oil + Nutrient + Pressure + (1 | Station)
```

Models use REML, and Type III tests use Satterthwaite degrees of freedom. PCoA axis models and distance-based PERMANOVA are reported separately. PERMANOVA fits `distance ~ Oil + Nutrient + Pressure + Station` using `adonis2`, `by="margin"` and 9,999 permutations restricted within stations.

PCoA uses weighted UniFrac, with axis percentages based on the sum of positive eigenvalues. Negative-eigenvalue diagnostics are saved in `_eigenvalues.csv`. Effect sizes, P values and BH adjustment scopes are specified in the exported tables and code.

## CO₂

Script 13 reads Excel summaries of means and SE for 11 stations and reconstructs two-sided Welch tests from summary statistics with n=3 per group. It reports 33 group means and applies BH adjustment across 22 light/heavy oil versus control comparisons. Units are µmol CO₂ g⁻¹ wet sediment d⁻¹.

## Oil-response screening

Script 16 calculates the following for all 3,254 ASVs across 143 bottles:

```text
CLR_i = log2(count_i + 1) - mean_ASVs(log2(count + 1))
CLR ~ Oil + Nutrient + Pressure + (1 | Station)
```

BH adjustment is applied across all ASVs separately for light/control and heavy/control. Positive effects with q<0.05 comprise 171 light-responsive and 161 heavy-responsive ASVs, with a union of 238. Script 17 selects 14 ASVs with a coefficient >2.5 and q<0.05 in the same contrast, then retains 11 with mean relative abundance >0.4% across oil-treated bottles.

Script 15 fits DESeq2 on the same unrarefied input using `~ Station + Oil + Nutrient + Pressure`, with Station as a fixed effect. It matches fixed `analysis/provenance/size_factors.csv` values by sample name and refits dispersions and coefficients. Script 17 selects 56 ASVs with log2FoldChange>0 and BH-adjusted P<1e-4 in at least one oil contrast, then retains 10 using the same abundance threshold. The intersection with dream candidates by full ASV identifier contains nine ASVs.

These counts are results for the current data. `analysis/lib/export_network_nodes.R` rebuilds node statistics from the intersection, raw counts and taxonomy.

## Networks

Script 18 prepares counts for 238 ASVs. Script 19 uses the bundled SparCC functions on Linux with 999 resamples, 32 cores, seed=20261108, iter=20, inner_iter=10 and th=0.1. All 28,203 pairs enter the BH denominator. Script 20 calculates Spearman/Fisher and partial rank correlations for the nine nodes and extracts 36 pairs from the full SparCC table. `--check-saved` compares saved results.

Display thresholds are Spearman correlation ≥0.35 or partial correlation ≥0.30, with BH q<0.05 and Fisher OR>1 with BH q<0.01; SparCC requires correlation ≥0.35 and BH q<0.05 across all pairs. Partial rank correlations control for nutrient, pressure and Station as categorical fixed effects. Their t tests assume independent residuals. Figure positions, colors and display names are predefined.

## Reference genomes and HADEG

The 16 reference identities are listed in `analysis/reference_inputs/reference_genomes.csv`, with Reference, Accession and Display_label. Script 26 rebuilds `reference_annotations.csv` with seven functional classifications.

Script 22 runs `FastTree -nt -gtr` on the saved trimmed alignment of 25 sequences. FastTree support values are SH-like local supports.

Script 23 prepares the bundled 16 HADEG proteomes: 14 GTDB r226 representative proteomes and Prodigal-predicted proteins for two non-representative genomes. Script 24 uses Proteinortho 6.0.33 with identity=40%, coverage=70%, E=1e-5 and connectivity=0.1, with HADEG and supplemental todC1/C2 references. Markers require orthogroup evidence; other gene-set elements accept orthogroup or DIAMOND hits (identity≥40%, query coverage≥70%, E≤1e-20).

Ordinary gene sets require a marker and ≥50% of their elements. Emulsan requires the wzb orthogroup marker and detection of both wzb and wzc; alkB and almA are classified by their markers. `complete` means all elements of the defined set are detected. Biphenyl and toluene share an RHD α-family marker; all seven references positive for both have orthogroup evidence for bphD and todF at distinct loci. `clustered` is the maximum number of selected loci whose numbering spans at most 10.

Supplemental todC1/C2 references are UniProt A5W4F2/A5W4F1. Scripts 25–28 rebuild summaries from saved orthogroups and direct hits; script 30 plots colors and circles for shared loci. Functional results refer to the reference genomes.

## GenomeSPOT

GenomeSPOT 1.0.1 predictions were run on 2026-11-13 using the same 16 proteomes as HADEG. All 16 tasks completed, producing 160 predictions. Script 29 checks the raw predictions and genome and protein sources, then rebuilds summaries including error, novelty and warning fields. The batch script uses the shared proteins and accepts a model directory through `--models-dir`.

## Fixed normalization factors

`analysis/provenance/size_factors.csv` contains fixed DESeq2 size factors for 143 samples. `analysis/lib/read_fixed_size_factors.R` checks sample uniqueness and matching, and that values are finite and positive. Dream and network analyses use raw counts.
