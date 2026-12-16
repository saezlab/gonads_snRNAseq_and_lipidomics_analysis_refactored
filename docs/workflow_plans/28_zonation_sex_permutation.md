# Workflow 28 · Sex-label permutation null for the sex-polarised zonation genes

The manuscript (Results section 5) selects 173 genes whose zonation is
confined to one gonadal sex, "using the entropy-optimised interaction threshold
(|sex × zone interaction t| > 4.4, with |t| < 1 in the opposite gonadal group;
empirical false discovery rate < 1% by sex-label permutation; Figure S18A)".
The threshold and the 173 genes come from Workflows 05 and 17; the permutation
had no tracked code. Workflow 28 adds it.

Run [Workflow 28](../../scripts/workflows/28_zonation_sex_permutation.R) from the repository root.

## Inputs

`data/RNA/zonation/current/fcg/scaled_RNA_zonation.csv` and
`meta_data_df_zonation.csv`: the current expanded-marker FCG zonation
pseudobulks, 43 mice × 2 zones, the same inputs as Workflows 05 and 17.

## Method

- **Observed.** The Workflow 05 model refitted compactly: blocked limma with the
  within-mouse correlation from `duplicateCorrelation` (0.647), and contrasts
  PP − PC in ovary-bearing mice, PP − PC in testis-bearing mice, and their
  difference (Workflow 05 `testes_effect_zonation`). A gene is selected when
  |interaction t| > 4.4 and |t| < 1 in the opposite group. This reproduces 173
  genes: 93 TPC, 39 TPP, 17 OPC, 24 OPP.
- **Null.** Gonadal type is permuted between mice: both zones of a mouse move
  together and the group sizes stay fixed. Each permutation refits the model,
  re-estimating the within-mouse correlation, and applies the same rule at the
  same 4.4 threshold. Empirical FDR = mean null count / 173. The permutation p
  counts null sets at least as large as the observed one.
- The threshold is not re-optimised within each permutation. Re-optimising
  would make the null more conservative only if the entropy criterion favoured
  lower thresholds in null data; this is not tested here.

## Results

The published run (200 permutations, seed 20261212, correlation re-estimated in
each permutation; `results/current/05_sex_polarised_zonation_gene_lipid_interactions/zonation_sex_permutation/`):

| Quantity | Value |
| --- | --- |
| Observed selected genes | 173 |
| Null mean / median / maximum | 0.42 / 0 / 4 |
| Null 95th / 99th percentile | 2 / 3 |
| Permutations with no gene selected | 132 of 200 |
| Empirical FDR (null mean / 173) | 0.0024 (0.24%) |
| Permutations at or above 173 | 0 (permutation p = 1/201 = 0.005, the smallest value 200 permutations can give) |

This supports the manuscript's "empirical false discovery rate < 1% by
sex-label permutation". The permutation p is limited by the number of
permutations, not by the data. Values differ slightly with the seed and the
number of permutations; a three-permutation probe gave a null mean of 0.33.

## Rerun and outputs

```sh
Rscript scripts/workflows/28_zonation_sex_permutation.R --validate-only
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript scripts/workflows/28_zonation_sex_permutation.R \
  --output=results/runs/workflow28_zonation_permutation_DATE --permutations=200
```

`--validate-only` refits the observed model and stops unless the 173-gene
selection and its four context counts reproduce (about one minute). Set the BLAS
thread variables for the permutation run: single-threaded, each permutation
takes about 20 seconds, and a multithreaded BLAS is several times slower here.
`--fixed-correlation` keeps the observed within-mouse correlation instead of
re-estimating it. `--seed` defaults to 20261212.

Outputs: `tables/observed_selected_genes.csv`, `permutation_counts.csv`
(per-permutation counts by context and the number of relabelled mice),
`permutation_summary.csv`, `settings.csv`, `input_provenance.csv` and
`session_info.txt`.
