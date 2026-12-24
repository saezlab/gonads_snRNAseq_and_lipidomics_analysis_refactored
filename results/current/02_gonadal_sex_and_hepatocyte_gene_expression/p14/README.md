# P14 pre-pubertal hepatocytes (Figures S8A–B, Table S9)

Outputs of the P14 sections of `scripts/figures/figure_s8.R`
(`gonad_dependent_at_p14/`) and of the P14 zonation feasibility check
(`zonation_feasibility/`). Imported on 12 December 2026 from
`fcgl_paper/p14_sci/`; provenance in
`docs/provenance/offrepo_data_import_20261212.csv`. Table S9 is the Workflow 19 fit
(`../supplementary_tables/TableS9_*.csv`, re-exported 24 December 2026 from the local
P14, FCG and GDX pseudobulk objects whose SHA-256 are in
`TableS9_input_sha256.csv`): 3,216 matched gonad-dependent genes, 363 with
|adult log2FC| ≥ 1 (median 1.52 adult, 0.17 at P14), and interval exclusion
96.7 / 87.7 / 81.8 / 68.2% across the four adult effect-size bands. Its source
tables for Figures S8A–B are in `workflow19_source_data/`. The earlier
figure-script export remains in `gonad_dependent_at_p14/`; it now agrees with
Workflow 19 exactly, Xist log2FC = −10.0636714, t = −75.0366, FDR 7.04 × 10⁻⁷ in
`positive_control_sex_chromosome.csv` and in `TableS9_positive_control.csv`
alike.

The tables and the canonical S8A–B panels now hold the same fit, and S8A and S8B
are pixel-identical to this run. The 13 December export (3,220 genes, 364 at
|adult log2FC| ≥ 1, 96.4 / 87.3 / 81.9 / 68.5%) was made with edgeR 4.10.7 and
limma 3.68.5, but before `adaptive.span = FALSE` was pinned at every `voom()`
call (23 December 2026, d5b2dae9). With that pin the fit is the same under limma
3.68.5 and 3.62.2, and it reproduces James's recorded reversal check exactly
(3,932 matched and 983 in the top adult |t| quartile, `matches_james = TRUE` in
`TableS9_adult_reversal_check.csv`, where the 13 December export read 3,938 and
985 and `FALSE`). The package set is pinned in `envs/R_limma_edger.txt`; this
export used R 4.4.3 with limma 3.68.5, edgeR 4.4.2 and statmod 1.5.1.
