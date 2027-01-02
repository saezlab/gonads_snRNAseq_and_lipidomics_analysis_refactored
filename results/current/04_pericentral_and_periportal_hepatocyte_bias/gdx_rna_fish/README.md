# Whole-section RNA FISH zonation, sham and gonadectomised livers

Outputs of [Workflow 23](../../../../docs/workflow_plans/23_gdx_rna_fish_zonation.md)
for [Figure S13H](../../../current_panels.md#figs13h) and the proportions behind
[Figure S14E](../../../current_panels.md#figs14e). One Cyp2e1/Cyp2f2 RNA FISH section
from each of 17 csb177 mice (6 female sham, 6 male sham, 5 male GDX) is segmented into
pericentral and periportal tissue with a gain- and offset-invariant local rule.

Run: `results/runs/workflow23_gdx_rna_fish_20261209`, LSF, from the level-13 export of the
original analysis. `run_manifest.json` gives the repository commit and package versions,
and `input_sha256.csv` the hashes of the metadata and the 17 analysed images. The
Figure S13H artwork is in the [canonical panel folder](../../../figure_panels/FigureS13/).

| Path | Content |
| --- | --- |
| `tables/segment_per_slide.csv` | Per section: analysed area, % PC and % PP under the two-probe and single-probe rules and three synthetic distortions, tile medians |
| `tables/segment_tests.csv` | Welch t-tests (male GDX vs male sham, female sham vs male sham), all mice and pump-only |
| `tables/segment_tiles.csv`, `tables/segment_tile_summary.csv` | % PP per 1 mm tile and per-section tile summaries |
| `tables/segment_summary_stdout.txt` | Group means and the printed tests |
| `source_data/Figure4B_*.csv` | Plotted points, group means, and the % PP of each displayed 3 mm field next to its section's |
| `figures/` | Rule comparison (`fish_zone_segment`), all sections (`gdx_fish_segmentation_overview.jpg`), Figure S13H dot plot without images |
| `segment_maps/` | Label maps at 5.2 µm per pixel; input for `--from-segmentation` |
| `qc_segment/` | Per slide: raw composite, segmentation, % PP per 1 mm tile |

**Reproduction.** The rerun reproduced the original analysis in `fcgl_paper/gdx_fish`:
every table, source CSV, label map, QC image, PNG and the overview JPEG are
byte-identical; the PDFs and SVGs differ only in their embedded creation date and
matplotlib's random element IDs. `--from-segmentation` on these maps reproduces the
tables and figures byte for byte. The [import ledger](../../../../docs/provenance/gdx_rna_fish_import_20261209.csv)
lists each file's SHA-256 and its relation to the original.
