# Whole-section RNA FISH zonation, male Cyp2c38 hetKO versus wild type

Outputs of [Workflow 23](../../../../docs/workflow_plans/23_gdx_rna_fish_zonation.md) with `--cohort=cyp2c38ko`, for the
hetKO arm of [Figure S15F](../../../current_panels.md#figs15f). One Cyp2e1/Cyp2f2 section from each of 12 male csb327
mice (6 per genotype). Run: `results/runs/workflow23_hetko_rna_fish_20261217_final`, from the raw slides.

Result: periportal tissue 53.8 ± 2.8% (wild type) versus 53.1 ± 1.5% (hetKO), difference −0.7 points
(95% CI −3.7 to 2.3), Welch p = 0.61.

| Path | Content |
| --- | --- |
| `tables/segment_*.csv` | Per-section values, 1 mm tiles and Welch tests, as for the csb177 arm |
| `tables/hetko_exposure_check*.csv` | Re-segmentation, tissue mask included, after normalising exposure or intensity (`hetko_exposure_check.py`) |
| `figures/hetko_fish_raw_quality_sheet.jpg` | Raw signal of all 12 sections with close-ups |
| `figures/hetko_fish_full_sections.jpg` | All 12 sections in full at one scale, raw signal above segmentation (`hetko_full_sections.py`) |
| `figures/`, `qc_segment/`, `segment_maps/`, `source_data/` | Rule comparison, segmented sections, per-slide QC, label maps and panel source data |

The panel is `results/figure_panels/FigureS15/FigureS15F.pdf`.
