# Human GSE210077 gene-level results behind Figures old 2I, old 2J, S8 and S6E–H

The limma fits and mouse–human comparison tables read by the figure scripts
`scripts/figures/figure_2.R`, `figure_s9.R` and `figure_s21.R`, for the two
donor age bands with at least 20 nuclei per zone (`*_min20`), as written by the
human preprocessing (Workflow 00e). Imported on 12 December 2026 from the local
`fcgl_paper/human/rahman/`; provenance in
`docs/provenance/offrepo_data_import_20261212.csv`.

These are not the Workflow 19 `--cohort=human` fit behind the canonical
old Figure 2I and Table S14: on these files the old Figure 2I rule (|mouse t| > 5.4)
gives 465/806 (≤50 y) and 454/798 (>50 y). The panel's own value is 505/855,
from Workflow 19; limma 3.68.5 and 3.62.2 both give it, because every `voom()`
call pins `adaptive.span = FALSE` (d5b2dae9; see the Workflow 19 plan and
`envs/R_limma_edger.txt`). The Table S14 output is tracked in
`../supplementary_tables/TableS14_*.csv`.

| File | Figure |
| --- | --- |
| `human_rahman_limma_all_contrasts_age_{le50,gt50}_min20.csv` | old 2J, S6E, S6F (all contrasts, per gene) |
| `human_rahman_mousehuman_sex_overall_age_{le50,gt50}_min20.csv` | old 2I |
| `human_rahman_mousehuman_sex_in_{pc,pp}_age_{le50,gt50}_min20.csv` | S6H |
| `human_rahman_mouse_human_sexbias_age_le50_min20.csv` | consistency check in `figure_s9.R` |

The ≥50-nuclei and all-ages variants of the same run are not used by any figure
and are not copied.
