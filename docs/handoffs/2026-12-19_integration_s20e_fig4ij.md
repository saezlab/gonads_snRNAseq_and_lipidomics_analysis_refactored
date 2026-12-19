# 19 December 2026: Figure S20E, Figure 4I–J from Experiment 4, and the integration rebuild

Branch `james/revision-20261219`, after `618be4a`. Three parallel sessions were consolidated
into this branch on 19 December; this note covers everything after `618be4a`.

## Commits

| Commit | Purpose |
| --- | --- |
| `141a83f` | Figure 4I–J redrawn from Experiment 4 tissue-microarray cores (female core 05, male core 02), whole cores, every scale shared between the sexes, Cyp2e1/Cyp2f2 two-colour FISH (branch `james/leiden-fig4ij`, committed as WIP because the shared generated files were left for this rebuild) |
| `30527eb` | Figure S20E: sorted hepatocytes vs MALDI-MSI, lipid by lipid (branch `james/sorted-vs-maldi`) |
| `d08cae7`, `a455e64` | Merges of the two branches |
| this commit | Integration: manuscript index entry for S20E, panel manifest rows for 4I, 4J and S20E, panel shelf README rows, Table S30 rows (4I, 4J now Experiment 4; new S20E), S20 proof layout, generated documentation rebuilt once in shared mode |

## Figure S20E (new supplementary panel)

- Workflow 19 `--cohort=sorted --panels=S20E`; code `scripts/reports/cohort_panels_sorted_maldi.R`.
- Sorted fractions: every species of both ion modes (TIC areas, one feature per name), per-mouse
  log2 PC / PP, female minus male, tested as in S20D. MALDI: the Workflow 24 Table S26 ion tables
  (Experiment 4 interaction test, FISH zones, unflagged ions; Experiment 2 sign check).
- Matching by m/z: [M-H]- at the sorted reference m/z (primary); [M+Cl]- or, for PC/SM, [M-CH3]-
  for species without a negative-mode [M-H]- ion (tentative); bin ± 5 ppm.
- Result: 121 Experiment 4 ions (103 primary). Spearman rho 0.24 (p = 0.008) between the two
  interaction estimates. Of the 16 ions with sorted p < 0.1, 10 replicate in Experiment 4 (p < 0.1,
  same direction) and 3 go the other way (one-sided Fisher p = 0.041; at p < 0.05 the overlap is not
  enriched, p = 0.31). No sorted interaction survives BH over the lipidome (lowest q = 0.47).
- Concordant ten: PI 36:2, PI 34:2, SM 40:1;O2, SM 34:1;O2, PE 42:7, PE 40:6, PE 42:6, PE 39:6,
  PE 38:7, CL 74:8. Discordant three: LPI 20:4, DGGA 34:2, PE 38:2.
- S20D is unchanged (PI 36:2 p = 0.0022, PI 40:6 p = 0.19; 46 of 112 genes agree).
- Source tables: `results/current/04_*/sorted_fractions/source_data/FigureS20E_*.csv`.
- Layout (James): S20E sits beside the S20B placeholder on row 2 (`ROWS["S20"]` in
  `assemble_manuscript_figures.py`); the supplementary assembler now accepts a curated row whose
  letters are out of order. Only the S20 proof changed.

## Figure 4I–J (main figure, redo in Illustrator)

See the Workflow 24 plan, section "Figure 4I–J". Inputs `data/maldi_msi/expt4/figure4ij_cores.npz`
(derived by `scripts/core/maldi_msi/derive_expt4_fig4ij.py` from the analysed AnnData and the
FISH image of record). The earlier Experiment 2 hand crops and the 43f28e3 PI 36:2 tiles are
superseded but kept. Table S30 rows 4I/4J now describe Experiment 4.

## Values that changed

- Table S30: rows 4I and 4J (Experiment 2 → Experiment 4), new row S20E, index hash.
- No existing statistic or panel changed.

## Other fixes

- `results/figure_panels/README.md`: the S20D row linked to `#figs21a` (left over from the renumbering); now `#figs20d`.

## Checks

`build_workflow_documentation.py --check-shared`, `verify_repository_organization.py`
(0 byte mismatches), `audit_github_readiness.py --strict` (ready), `tests/test_workflow_documentation.py`,
`tests/test_catalog_promotion.py`, `tests/test_github_readiness_links.py`,
`tests/test_manuscript_cohort_panels.R`: all pass.

## Open

- Manuscript and letter text for S20E and for the Experiment 4 Figure 4I–J (legend, 4G legend,
  Results citation of the whole sections) go in as suggestions in the Google Docs.
- Push: `git push -u origin james/revision-20261219` from a terminal with credentials, then one PR.

## Addendum: Figure 4I–J sex symbols (19 December 2026, later)

At James's request the column titles of Figure 4I–J are now the sex symbols ♀ and ♂ (in the female and male pericentral colours), as in the rest of Figure 4, instead of the words "Female" and "Male". Only `scripts/core/maldi_msi/figure_4ij_expt4.py` changed (a `SYMBOL` map, title font 9 pt). Re-rendered from `data/maldi_msi/expt4/figure4ij_cores.npz`; `Figure4IJ_display.csv` is byte-identical. Arial carries both glyphs (no fallback font in the PDFs). Updated with it: `panel_manifest.csv` hashes, the code snapshot in `docs/manuscript_index.json` (shared-mode build), and the index hash in `TableS30_inputs.csv`.

Later the same day: the scale bars of Figure 4I–J were doubled in width (line width 1.5 → 3 pt in `scale_bar()`), at James's request, and the FISH gene labels Cyp2e1 and Cyp2f2 set in italic rather than bold; nothing else changed, `Figure4IJ_display.csv` again byte-identical. Manifest hashes, code snapshot and the Table S30 index hash updated with it.

Correction, same day: James wanted only the ♀/♂ symbols at twice the line weight, not the scale bars. The scale bars are back at 1.5 pt (as in ecf53bd); the symbols get a same-colour outline (`SYMBOL_STROKE_PT` = 0.26 pt, the measured stroke of Arial ♀/♂ at 9 pt), which doubles their stroke (measured about 0.30 → 0.55 pt). The italic Cyp2e1/Cyp2f2 labels of e956813 stay. Rendering compared with ecf53bd differs only in the title and gene-label band.
