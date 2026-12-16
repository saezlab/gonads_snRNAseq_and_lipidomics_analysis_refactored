# Figure S17D source data (sorted hepatocyte fractions)

Workflow 19 `--cohort=sorted --panels=S17D`, rerun on 12 December 2026 from the
negative-ion export archive `20261106_Lipidomics_Hepatocytes_Exp1.tar`
(SHA256 `565c08c6…1143574`, kept locally under `fcgl_paper/misc/data/spatial_sorting_metabolomics/`).
The rerun is byte-identical to the 9 December run behind the promoted
`results/figure_panels/FigureS17/FigureS17D.*`.

- `FigureS17D_sorted_lipid_zonation_stats.csv`: PI 36:2 and PI 40:6, sex × zone
  interaction across 5 female and 5 male mice (pooled t-test and exact
  relabelling p). PI 36:2 p = 0.0022 (exact 0.0079); PI 40:6 p = 0.19.
- `FigureS17D_sorted_lipid_zonation_points.csv`: per-mouse log2 PC / PP.
- `FigureS17D_lipid_relative_fits.csv`, `FigureS17D_lipid_samples.csv`: the
  lipidome-wide relative-abundance fits and the sample table.
- `FigureS17D_inferred_zone_summary.csv`, `_per_gene`, `_per_edge`, `_per_lipid`:
  inferred (Figure 5) vs measured (sorted) zone agreement with permutation
  nulls; 46 of 112 genes agree (41.1%; null 40.2%, p = 0.93).
- `FigureS17D_sorted_lipidome_zonation.csv`, `FigureS17D_sorted_lipidome_ledger.csv`:
  the cleaned two-mode sorted lipidome (914 lipids) with per-sex PC − PP, and
  the fate of every measured feature.

The inferred-zone tables and the two-part panel were added on 13 December 2026;
the four earlier tables were unchanged by that rerun.

Rerun:

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S17D \
  --sorted-lipids=PATH/20261106_Lipidomics_Hepatocytes_Exp1.tar --output=results/runs/NEW_DIR
```
