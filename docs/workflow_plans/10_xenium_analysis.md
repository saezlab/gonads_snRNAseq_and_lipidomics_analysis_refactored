# Workflow 10: Xenium spatial transcriptomics of wild-type female and male liver

**Script:** `scripts/workflows/10_xenium_analysis.py`\
**Environment:** `scripts/core/xenium/environment.yml` (conda; Python 3.11, Scanpy 1.9.8, pandas 1.5.3)\
**Purpose:** Rebuild the Xenium differential-expression tables behind Tables S13 and S25 and Figures 2D and 4A from the public BioImage Archive deposit S-BIAD3448, and check every sheet against the retained collaborator workbooks.

**Runtime status:** Executable. Verified rerun on 9 December 2026: every retained sheet
reproduced. One core, under a minute and 1.6 GB; the analysis reads 50 MB.

## Manuscript

| Reference | Role |
| --- | --- |
| [Figure 2D](../../results/current_panels.md#fig2d) | Data producer. `All_Hepatocytes_Sex` for the 81 gonad-biased (gdg) panel genes; drawn by the [saved-panel renderer](saved_manuscript_panels.md). |
| [Figure 4A](../../results/current_panels.md#fig4a) | Producer. `Portal_vs_Central` joined with `All_Hepatocytes_Sex` by gene; drawn by `scripts/reports/figure_4_panels.R`. |
| [Table S13](../../results/current_panels.md#tables13) | Producer. `TableS13_xenium_sex_by_cell_type.xlsx`: female versus male in all hepatocytes and in each cell type, with each gene's panel reason. Its `All_hepatocytes` sheet holds the Results count of 79 of 81 gdg genes. |
| [Table S25](../../results/current_panels.md#tables25) | Producer. `DGE_hepatocytes_results.xlsx`. |
| Figures [S13C](../../results/current_panels.md#figs13c), [S13D](../../results/current_panels.md#figs13d) and [4C](../../results/current_panels.md#fig4c) | Producer. `scripts/core/xenium/xenium_image_panels.py` (4C: its functions, called by `scripts/reports/figure_4_image_panels.py`) places Xenium Explorer exports, with computed outlines, zonal calls and scale bars; see [Image panels](#image-panels). The run also reports the within-sex portal-versus-central log fold change of Aox3. |
| Figures [2E](../../results/current_panels.md#fig2e), [S13E](../../results/current_panels.md#figs13e) and [S13F](../../results/current_panels.md#figs13f) | Producer. `scripts/core/xenium/xenium_main_figure_panels.py` places the original Xenium Explorer exports at the artwork's coordinates; see [Image panels](#image-panels). The run also reports the within-sex portal-versus-central log fold changes of Cyp2c38 and C9. |
| Figure 2C | Schematic of the microarray and assay. |

The tissue images were left out by decision on 9 December 2026 and added later from the Xenium
Explorer exports: S13C, S13D and the present 4C on 24 December, Figures 2E, S13E and S13F on 25 December 2026.

## Data

- **Deposit:** BioImage Archive [S-BIAD3448](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD3448),
  one Xenium run (instrument XETG00078, slide 0018188, Region_1, xenium-1.7.1.0, panel
  mMulti_100g with 100 genes, 253,169 cells, 0.2125 µm per pixel).
- **Design:** a tissue microarray of ten liver cores from 12-week-old wild-type
  C57BL/6J mice on one slide. The cores at x < 5000 µm are male and those at
  x > 5000 µm female, checked against Xist in every core.
- **Files read:** `cell_feature_matrix.h5`, `cells.csv.gz`, `nucleus_boundaries.csv.gz`,
  `experiment.xenium`, `gene_panel.json` and `metrics_summary.csv`, 50 MB in all. Their
  sizes and SHA-256 are in [the snapshot](../provenance/xenium_s_biad3448_snapshot.json);
  `nucleus_boundaries.csv.gz` is byte-identical to the copy the collaborator analysed.
- **Repository inputs:** `support/FCGL_Xenium_Panel.csv` (the reason each gene is on the
  panel: gdg, xci or cell-type marker) and the frozen per-cell annotation
  `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/cell_type_annotations.csv`
  (237,377 cells after merging). The four retained workbooks under
  `xenium/liver4g_Xenium_DGE_results_2024_08_06/` are the reference the run is checked against.

## Method

1. **Cells.** Keep cells with at least 10 counts on the cell-type marker genes (the panel
   genes that are neither gdg nor xci, kept if detected in at least 5 cells): 252,071 of
   253,169.
2. **Touching nuclei.** Nucleus outlines are buffered by 1 µm; two nuclei touch when each
   outline meets the other's buffer. Outlines whose minimum rotated rectangle is more than
   10 times longer than wide (2) are segmentation artefacts and are left out. Connected
   components of exactly two nuclei are candidate binucleated cells: 38,160, of which
   38,003 have both nuclei kept.
3. **Annotation.** Cell types come from the frozen annotation. The collaborator mapped
   Leiden clusters to cell types by hand, and the clustering does not reproduce across
   library versions, so the annotation is an input rather than a step.
4. **Merging.** Touching pairs of the same hepatocyte type (Central, MidLobular, Portal,
   Other_hep) are summed into one cell: 14,694 pairs. The script stops unless every merged
   cell in the annotation is a hepatocyte whose partner is a touching nucleus, no touching
   pair of the same hepatocyte type is left unmerged, and every annotated cell is
   accounted for. Counts are then normalised per cell and log-transformed.
5. **Cores and sex.** Each cell is assigned to its core from the microarray grid and to the
   sex of its column: 129,741 female and 107,636 male cells, 138,665 hepatocytes. The
   collaborator's labels had the two columns swapped. The script stops unless every
   female core has a higher fraction of Xist-positive hepatocytes than every male core
   (female 0.91–0.94, male 0.09–0.18).
6. **Contrasts.** Scanpy Wilcoxon rank-sum tests with default settings and
   Benjamini–Hochberg adjustment: female versus male in each cell type and in all
   hepatocytes; the three pairwise zone contrasts among hepatocytes; merged versus single
   cells per hepatocyte type, in all hepatocytes and in all cells; and Portal versus
   Central within each sex.
7. **Workbooks.** The contrasts are written as the collaborator's four workbooks, with the
   same sheets, columns, signs and gene order, and compared with the retained workbooks.
8. **Table S13.** Female versus male in all hepatocytes and in each cell type, positive log2
   fold change meaning higher in female, with each gene's panel reason and a README sheet
   giving the test and the cell counts. The script stops unless its count of significant
   gdg genes agrees with the statistics file.
9. **Core-level control.** The tests above take cells as units, so they count many cells of one
   mouse. As a control, the counts of all hepatocytes of a core are summed, expressed as
   log2(per 10,000 panel counts + 0.1), and compared between five female and five male cores
   with a two-sided Welch t-test, Benjamini–Hochberg over the 100 panel genes. One core is one
   mouse. This is a check; Table S13 and the figures keep the cell-level tests.

### Sheet signs

The long table names every contrast for its direction: `female_vs_male` has positive log
fold changes for female-biased genes. The workbooks keep the collaborator's signs, which
follow the swapped labels:

| Workbook | Sheets | Positive log fold change means |
| --- | --- | --- |
| `DGE_sex_per_celltype_results.xlsx` (Table S13) | one per cell type | higher in female |
| `Doublets_and_Sex_DEG_results_all_hepatocytes.xlsx` | `*_Sex`, `All_Hepatocytes_Sex` | higher in male (Figures 2D and 4A) |
| same | `*_Doublets` | higher in single cells; the five non-hepatocyte sheets are placeholders (score 0, p = 1), because only hepatocytes were merged |
| `DGE_hepatocytes_results.xlsx` (Table S25) | `A_vs_B` | higher in zone A |
| `DGE_Doublets_results.xlsx` | `*_Doublets` | higher in merged cells |

Adjusted p values of 0 are shown in `-log10(pvals_adj)` as 10 above the smallest non-zero
value in the sheet, as in the retained workbooks.

## Outputs

All under `--output`, which must be new or empty:

| Path | Content |
| --- | --- |
| `02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/*.xlsx` | The four workbooks, laid out as in `results/current/` so the saved-panel renderer can read the run |
| `02_gonadal_sex_and_hepatocyte_gene_expression/xenium/TableS13_xenium_sex_by_cell_type.xlsx` | Table S13 |
| `xenium_differential_expression.csv.gz` | Every contrast in one long table, with group sizes |
| `xenium_cells.csv.gz` | Per cell: merged partner, cell type, core, sex, centroid and summed counts |
| `xenium_manuscript_statistics.csv` | Cell and nucleus counts and the numbers behind Figures 2D, 4A and 4C |
| `checks/retained_workbooks_vs_rerun.csv` | Sheet-by-sheet comparison with the retained workbooks |
| `checks/sex_by_core_xist.csv` | Xist in the hepatocytes of each core |
| `checks/sex_by_core_level_control.csv` | Female versus male hepatocytes with the core as the replicate, beside the cell-level result, for all 100 panel genes; published copy in `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/checks/` |
| `run_info.json` | Input and annotation SHA-256, run time, peak memory and package versions |

## Commands

```bash
conda env create -f scripts/core/xenium/environment.yml      # once
conda activate fcgl-xenium
python -s scripts/workflows/10_xenium_analysis.py --fetch=XENIUM_DIR
python -s scripts/workflows/10_xenium_analysis.py --bundle=XENIUM_DIR --validate-only
python -s scripts/workflows/10_xenium_analysis.py --bundle=XENIUM_DIR --output=results/runs/workflow10_xenium_DATE
Rscript scripts/reports/render_saved_manuscript_panels.R --input-root=results/runs/workflow10_xenium_DATE \
  --panels=2D,xenium_sex_against_zonation --output=results/runs/workflow10_panels_DATE
```

`-s` keeps packages in a user site-packages folder from shadowing the environment; the
script stops if one does. `--fetch` downloads the six files, resuming partial downloads, and checks each against the
snapshot. `--validate-only` checks the bundle, the repository inputs and the Python
packages, and writes nothing.

## Image panels

Figures S13C, S13D and 4C are drawn apart from the main run, from the files in
[`data/Xenium/image_panels/`](../../data/Xenium/image_panels/README.md):

```bash
python -s scripts/core/xenium/xenium_image_panels.py                 # S13C and S13D, in results/figure_panels/FigureS13
python -s scripts/core/xenium/xenium_image_panels.py --output=DIR
```

It runs in the same environment, needs Arial, and takes seconds. Pixels come from eight Xenium
Explorer exports of the S-BIAD3448 run, unchanged except for the inversion of S13C.
`xenium_image_panels_register.py` and `xenium_image_panels_prepare.py` in the same folder located the
exports on the slide and extracted the S13D cell outlines; a redraw does not need them. They read
`cell_boundaries.parquet` and `nucleus_boundaries.parquet`, which `--fetch` does not download, and need
scikit-image and pyarrow. The images of Figure 4C are drawn from transcripts per bin instead of exports;
`xenium_marker_density.py` counts them from the deposit's `transcripts.parquet` (3 GB, pyarrow).

Figures 2E, S13E and S13F come from a second script and twelve further exports in the same folder:

```bash
python -s scripts/core/xenium/xenium_main_figure_panels.py                              # results/figure_panels/Figure2 and Figure4
python -s scripts/core/xenium/xenium_main_figure_panels.py --output=DIR
python -s scripts/core/xenium/xenium_main_figure_panels.py --check=transcripts.parquet  # needs pyarrow
```

Each page is the region the panel occupies on the artboard, drawn in artboard points, so the link goes
in at 100%. Pixels are never resampled: tiles are crops, and the 3E–F male tile is an image the PDF
turns by 155.5 degrees. `--check` stops unless over 99% of the transcripts of each drawn gene lie on a
dot (all did on 25 December 2026), and counts vessel markers around every outline.

Checked against the transcripts on 24 December 2026: the S13C vein outlines, the Aox3 colour-scale numbers and the male Aox3 bias. The
[README](../../data/Xenium/image_panels/README.md#checked-against-the-transcripts-24-december-2026) gives the numbers.

## Verification (9 December 2026)

Run with the pinned environment (scipy 1.11.4, Scanpy 1.9.8, pandas 1.5.3) on the six
files of S-BIAD3448: 41 s, peak memory 1.6 GB.

- **Workbooks:** all 36 sheets of the four workbooks reproduced: the 31 data sheets and the
  five placeholder sheets. Largest differences from the retained sheets: scores 4.4e-4,
  log fold changes 6.0e-8, adjusted p values 9.4e-5. Every call at adjusted p < 0.05 is
  the same.
- **Cells:** 237,377 cells after merging 14,694 nucleus pairs; 129,741 female, 107,636 male;
  138,665 hepatocytes. Xist separates the five female cores from the five male cores.
- **Table S13:** `TableS13_xenium_sex_by_cell_type.xlsx` and `xenium_manuscript_statistics.csv` from
  this run are published in `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/`.
  Its per-cell-type sheets match `DGE_sex_per_celltype_results.xlsx` (adjusted p within 1e-4).
- **Figure 2D:** 79 of the 81 gdg genes have adjusted p < 0.05 (Grip1 and Olfr1033 do not),
  and 66 also pass |logFC| > 0.5 (41 female-biased, 25 male-biased).
- **Figure 4A:** 41 of the 81 gdg genes pass |logFC| > 0.5 on both axes.
- **Within-sex portal versus central log fold changes:** Aox3 female −1.73, male 0.65;
  Cyp2c38 −4.14 and −5.53; C9 1.34 and 1.03.
- **Core-level control (added 25 December 2026):** with the five cores per sex as replicates, 72 of
  the 81 gdg genes have adjusted p < 0.05 (79 at cell level), all 79 keep their direction, and 65 of
  the 66 genes highlighted in Figure 2D stay significant. In 66 of the 81 the two sexes do not overlap
  at all. That rerun reproduced every other output of the 9 December run.
- **Plots:** rendering 2D and the scatter of 4A (then 4D) from the run with `--input-root`, and from the retained
  workbooks on the same machine, gives identical SVGs and identical plotted categories and
  labels. The plotted values differ by at most 0.001, and 40 PNG pixels of 2D differ.

## Limitations

- The cell-type annotation is frozen. A rerun checks it against the nucleus geometry and
  the merge rule but does not re-derive it.
- The comparison tolerances are 0.01 for scores, 1e-5 for log fold changes, 0.001 for
  adjusted p values and 0.1 for `-log10(pvals_adj)`, with identical calls at adjusted
  p < 0.05. The retained scores were stored in single precision, and summing cells in a
  different order moves tied ranks by about 1e-4.
- Gene order is reported, not required: the retained `Kuppfer` sheet of the per-cell-type
  workbook was re-sorted after export, and the placeholder sheets are all ties.
- The first Figure 2D and 4A files (then 2B and 4D) were rendered on macOS from the retained workbooks.
  Rendering the same workbooks on Linux moves the plot area by about 0.06 pt (font
  metrics), so the comparison above is between two renders on the same machine.
- The collaborator's cell-type composition plots are not reproduced.
- The fields and the vessel outlines of Figures 2E, S13E and S13F were chosen and drawn by hand. The script
  keeps them; `--check` tests that they lie on the vessels they name.

## Superseded code

The collaborator's notebook-style scripts `00_infer_doublets.py`, `01_merge_doublets.py`,
`02_compositional_analysis.py` and `03_DGE_analysis.py` are kept, unchanged, in
[`miscellaneous/older_code/xenium_collaborator_superseded_20261209/`](../../miscellaneous/older_code/xenium_collaborator_superseded_20261209/README.md).
They did not run in a fresh process: `03` uses `adata` before defining it, and `00` indexes
component sizes by row number instead of `cell_id`. This workflow replaces them.
