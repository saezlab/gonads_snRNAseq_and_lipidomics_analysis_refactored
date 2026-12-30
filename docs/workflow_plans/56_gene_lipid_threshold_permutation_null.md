# Workflow 56 · Permutation null for the |r| ≥ 0.65 gene–lipid threshold

Reviewer 1, point 3 asks what justifies the |r| ≥ 0.65 cut on the Figure 6
gene–lipid correlations. Workflow 05 chose it by a combined
entropy/stability/specificity score
(`optimal_threshold_metrics.csv`), which is an internal criterion: it says
where the membership partition is most informative, not how much of the
membership would be there by chance. Workflow 56 adds the null.

Run [Workflow 56](../../scripts/workflows/56_gene_lipid_threshold_permutation_null.R)
from the repository root.

## Inputs

- `data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv`: the current
  expanded-marker FCG zonation pseudobulks, 43 mice × 2 zones.
- `../misc/data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`:
  the cleaned FCG liver lipid matrix, 1,069 species × 48 samples, read exactly
  as `load_lipidomic_data()` reads it for Workflow 05 (transposed, log2,
  sample names `sx42-05` → `sx42_5`).
- `results/current/05_sex_polarised_zonation_gene_lipid_interactions/fcg05/sex_specific_zonation_genes_summary.csv`:
  the 173 sex-polarised zonation-biased genes with the context that selected
  them (93 TPC, 39 TPP, 17 OPC, 24 OPP).

## Method

- **Observed.** Within each gonad-by-zone context the genes of that context are
  correlated (Pearson, across the 22 testis-bearing or 21 ovary-bearing mice of
  that context) with all 1,069 lipid species. This is what
  `scripts/core/engines/05_zonation_analysis_legacy.R` does through
  `make_cor_network()`, and 173 × 1,069 = 184,937 pairs are tested in all, each
  gene in the one context that selected it. Two statistics are counted at a
  threshold *t*: the number of gene–lipid pairs with |r| ≥ *t*, summed over the
  four contexts, and the number of distinct lipid species with at least one
  such pair in any context — the Figure 6C membership statistic.
- **Null.** The mouse labels of the lipid matrix are permuted against the RNA
  matrix independently within each context. Gene–gene and lipid–lipid
  correlation structure, the sample size and every marginal distribution are
  preserved; only the gene–lipid pairing is broken. Both statistics are
  recounted in every permutation at every threshold of the sweep
  (0.5, 0.6, 0.65, 0.7, 0.8).
- Empirical p = (1 + #{null ≥ observed}) / (1 + n). Empirical FDR = mean null
  pairs / observed pairs at that threshold.
- The threshold is not re-optimised within each permutation: the question is
  what a fixed cut buys, not whether the entropy criterion is itself calibrated.

## Results

Published run: 10,000 permutations, seed 20261230, 131 s
(`gene_lipid_threshold_permutation_null.csv`, draws in
`gene_lipid_threshold_permutation_draws.csv`).

Observed at |r| ≥ 0.65: 1,176 pairs and 520 of 1,069 lipid species (48.6%),
reproducing the manuscript's Figure 6B–C numbers exactly.

| Threshold | Statistic | Observed | Null mean | Null 95% interval | p | Empirical FDR |
| --- | --- | --- | --- | --- | --- | --- |
| 0.50 | pairs | 8,988 | 3,461.5 | 2,189–5,994 | 8.0 × 10⁻⁴ | 38.5% |
| 0.50 | lipids | 1,027 | 938.3 | 837–1,008 | 2.4 × 10⁻³ | 91.4% |
| 0.60 | pairs | 2,464 | 647.5 | 336–1,358 | 1.6 × 10⁻³ | 26.3% |
| 0.60 | lipids | 748 | 387.7 | 252–544 | < 1 × 10⁻⁴ | 51.8% |
| 0.65 | pairs | 1,176 | 227.8 | 102–511 | 1.0 × 10⁻³ | 19.4% |
| 0.65 | lipids | 520 | 166.8 | 88–278 | < 1 × 10⁻⁴ | 32.1% |
| 0.70 | pairs | 530 | 66.9 | 23–166 | 5.0 × 10⁻⁴ | 12.6% |
| 0.70 | lipids | 307 | 55.2 | 21–116 | < 1 × 10⁻⁴ | 18.0% |
| 0.80 | pairs | 53 | 2.7 | 0–11 | 3.0 × 10⁻⁴ | 5.1% |
| 0.80 | lipids | 42 | 2.5 | 0–10 | 3.0 × 10⁻⁴ | 6.0% |

Reading the sweep: the empirical FDR falls monotonically with the threshold,
so 0.65 is not the point of lowest false discovery — 0.8 is. What 0.65 buys is
a balance between specificity and coverage: at 0.5 almost every lipid joins the network in
permuted data too (938 of 1,069 by chance against 1,027 observed, FDR 91%),
whereas at 0.65 the observed 520 is 3.1× the null mean and above every one of
10,000 permutations. The 748 lipids at 0.6 also exceed every permutation, but
at a membership FDR of 52% against 32% at 0.65. Going further to 0.8 would halve the FDR again but keep
only 42 lipid species, too few to support a class-level description.

The null distributions are wide — the pair count's null 95% interval at 0.65
spans 102 to 511, with a maximum of 2,204 — because lipid–lipid correlation
makes the counts strongly over-dispersed. Preserving that structure is the
point of permuting mouse labels rather than resampling correlations, and it is
why the empirical FDR is best read as a rate, not as a per-pair error bar.
