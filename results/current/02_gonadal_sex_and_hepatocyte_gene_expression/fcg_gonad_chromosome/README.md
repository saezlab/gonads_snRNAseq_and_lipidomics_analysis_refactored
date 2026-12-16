# Table S4: FCG gonad × chromosome fits

Workflow 18 (`--output`), run on 12 December 2026 and copied here so that Table S4
is a tracked file. Figures S2D and S6D come from the same fits; their canonical
renders are in `results/figure_panels/` (the rerun S2D is byte-identical; in S6D
only the ggrepel leader lines move).

- [Table S4](supplementary_tables/TableS4.csv): one row per assay and feature,
  1,254 lipid species and 20,123 hepatocyte genes, with gonad, chromosome,
  interaction and the two within-chromosome gonad contrasts (BH within term and assay).
- [Summary](supplementary_tables/TableS4_summary.csv): the two gene
  interaction hits at q < 0.05 are Sult5a1 and Zap70; the two lipid chromosome
  hits are listed there too.
- [Within-chromosome concordance](supplementary_tables/TableS4_within_chromosome_concordance.csv).
- [Matched mouse roster](samples.csv), [input hashes](input_sha256.csv), [session](sessionInfo.txt).

See [the Workflow 18 plan](../../../../docs/workflow_plans/18_fcg_gonad_chromosome.md).
