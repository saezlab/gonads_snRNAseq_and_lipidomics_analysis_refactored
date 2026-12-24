# P14 pre-pubertal hepatocytes (Figures S8A–B, Table S9)

Outputs of the P14 sections of `scripts/figures/figure_s8.R`
(`gonad_dependent_at_p14/`) and of the P14 zonation feasibility check
(`zonation_feasibility/`). Imported on 12 December 2026 from
`fcgl_paper/p14_sci/`; provenance in
`docs/provenance/offrepo_data_import_20261212.csv`. Table S9 is now the Workflow 19 fit
(`../supplementary_tables/TableS9_*.csv`, run 13 December 2026 from the local
P14, FCG and GDX pseudobulk objects whose SHA-256 are in
`TableS9_input_sha256.csv`): 3,220 matched gonad-dependent genes, 364 with
|adult log2FC| ≥ 1 (median 1.52 adult, 0.17 at P14), and interval exclusion
96.4 / 87.3 / 81.9 / 68.5% across the four adult effect-size bands. Its source
tables for Figures S8A–B are in `workflow19_source_data/`. The earlier
figure-script export (3,216 genes, 363 at |adult log2FC| ≥ 1) remains in
`gonad_dependent_at_p14/` (Xist log2FC = −10.06, t = −75.04, FDR 7.0 × 10⁻⁷ in
`positive_control_sex_chromosome.csv`).

These tables and the canonical S8A–B panels do not hold the same fit. The tables
were made with edgeR 4.10.7 and limma 3.68.5; the panels were drawn again on
21 December 2026 (b4754f3) with edgeR 4.4.2 and limma 3.62.2, so S8A shows 363
genes and S8B prints 97 / 88 / 82 / 68%.
