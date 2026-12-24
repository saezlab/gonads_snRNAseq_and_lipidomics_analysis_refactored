# FCG gonad × chromosome

- Figure S2C: `01_gonadal_sex_and_hepatic_lipid_homeostasis/panels/FigureS2C.pdf` in the run folder, `results/figure_panels/FigureS2/FigureS2C.pdf` in the repository
- Figure S6A: `02_gonadal_sex_and_hepatocyte_gene_expression/panels/FigureS6A.pdf` in the run folder, `results/figure_panels/FigureS6/FigureS6A.pdf` in the repository
- [Table S4](supplementary_tables/TableS4.csv), [summary](supplementary_tables/TableS4_summary.csv), [within-chromosome concordance](supplementary_tables/TableS4_within_chromosome_concordance.csv)
- [Matched mouse roster](samples.csv) and [input file hashes](input_sha256.csv)

Workflow 18 builds on the input preparation from Workflows 02 and 03. See docs/workflow_plans/18_fcg_gonad_chromosome.md.
The hepatocyte result reproduces James's unfiltered scaled-expression fit. The 14,245-gene fit described in the draft has no matching supplied inputs or filter specification.
Per-assay effect units are log2 lipid intensity and scaled expression. BH is applied separately to each term within each assay.
The concordance table reports Pearson r across the two within-chromosome effects and across their moderated t-statistics.
