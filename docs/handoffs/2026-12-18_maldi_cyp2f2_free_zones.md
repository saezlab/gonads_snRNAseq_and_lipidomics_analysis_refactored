# MALDI-MSI zones without Cyp2f2: Figure S17J–L (18 December 2026)

Branch `james/maldi-cyp2f2-free-zones`, from `e43ccfc` (`james/lipid-class-harmonisation`).

## Why

Reviewer 3 (point 3) and our own Figure S16C show that Cyp2f2 is male-biased. The MALDI-MSI zones are drawn from RNA FISH,
so the pericentral/periportal boundary could sit differently in the two sexes. Experiment 4 (Figure 4H, three mice per sex)
does not threshold Cyp2f2 alone: each pixel goes to the stronger of Cyp2e1 and Cyp2f2, each scaled to its median over
the six cores. The check below re-zones the cores with no FISH signal at all.

## What changed

- New input `data/maldi_msi/expt4/pixels.csv.gz` (550,497 pixels of cores 01–06: coordinates, tissue flag, FISH zone,
  Leiden pass-2 cluster and zone, RMS taurocholate m/z 514.28), made by the new `scripts/core/maldi_msi/derive_expt4_pixels.py`
  from `Expt4_new/anndatas.zip` without extraction. Checked against extracted copies: zones and clusters identical,
  taurocholate within float32 rounding.
- Workflow 24 (`maldi_msi_analysis.R`, `24_maldi_msi.R`): the notebook's Leiden pass-2 clusters are oriented per core by
  distance from bile ducts (brightest 0.5/1/2% taurocholate pixels as seeds; AUC of the per-pixel distance, cluster 1 against
  cluster 2). The workflow stops unless the orientation is consistent across thresholds and reproduces the stored Leiden zone of
  every tissue pixel. Per-core agreement and Cohen's κ with the FISH zones; FISH- against Leiden-zone ion effects.
- New panels S17J (zone maps), S17K (orientation, agreement, periportal fraction), S17L (ion effects under both zonings),
  tables `S17J_taurocholate_orientation.csv`, `S17K_zone_agreement.csv`, `S17L_fish_vs_leiden_summary.csv`,
  `S17L_category_changes.csv` and their source data, promoted to `results/current/04_.../maldi_msi/` and `results/figure_panels/FigureS17/`.
- Index, current_panels, panel README and manifest, workflow plan 24, dependency record, data README updated. The panel README
  link of S17I pointed to `#figs17j`; corrected to `#figs17i`.
- Existing Workflow 24 tables and source data are byte-identical after the rerun. Existing panel PDFs were not replaced.

## Results

- Cluster 1 is farther from bile ducts in 18 of 18 core × threshold combinations (AUC 0.52–0.77); the zones equal the stored Leiden zones.
- Agreement with FISH: females 0.855, 0.870, 0.833 (κ 0.706, 0.725, 0.653); males 0.753, 0.761, 0.770 (κ 0.517, 0.517, 0.522).
  Welch p = 0.006 (agreement), 0.014 (κ). Leiden calls 71–74% of male zoned tissue periportal (FISH 47–53%).
- Ion effects (497 unflagged ions): zonation r = 0.963 (F), 0.978 (M); sex r = 0.976 (PC), 0.997 (PP). 62 ions change category,
  all by crossing a threshold, none to the opposite zone or sex. Figure 4H counts with Leiden zones 108/66/25/41 (FISH 115/57/22/41).

## Manuscript (applied as suggestions in the Google Docs, 18 December)

Results (Experiment 4 paragraph), Figure 4G legend, Methods (FISH zones; Leiden orientation), Figure S17 legend J–L, and the
reply to Reviewer 3 point 3. The Methods previously said that all zones came from per-section Cyp2f2 thresholding; that is
true of Experiment 2 only.

Figure 4I–J stay the hand-assembled crops (James). They are Experiment 2 with an inverted grey scale. The 4J PI 36:2 crops match
the ¹³C isotope m/z 862.55 better than 861.55 (male r 0.97 against 0.78), while the legend says 861.55. Second commit:
replacement tiles at 861.55 (the MS/MS precursor), same fields and grey scale, in `results/current/04_.../maldi_msi/figure4_artwork/`
from the new `export_fig4j_pi362_tiles.py`, for James to place in Illustrator (main figure 4J, PI 36:2 row).

## Checks

- `Rscript scripts/workflows/24_maldi_msi.R --validate-only` passes; a full run to a fresh directory reproduces all promoted files.
- `build_workflow_documentation.py`, `verify_repository_organization.py` (0 byte mismatches) and `audit_github_readiness.py --strict` (ready).
