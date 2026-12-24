# Xenium image panels: Figures S18C, S18D and S24B

Xenium Explorer exports and the small tables that place them. Drawn by
[`xenium_image_panels.py`](../../../scripts/core/xenium/xenium_image_panels.py) as part of
[Workflow 10](../../../docs/workflow_plans/10_xenium_analysis.md); added 24 December 2026.

```bash
conda activate fcgl-xenium                     # scripts/core/xenium/environment.yml; Arial must be installed
python -s scripts/core/xenium/xenium_image_panels.py                 # results/figure_panels/FigureS18 and FigureS24
python -s scripts/core/xenium/xenium_image_panels.py --output=DIR    # the same panels in another folder
```

## Open: James still has to check

- **S18C, vein outlines.** The outlines are computed, and which vessel is the portal tract (PT) and
  which the central vein (CV) was chosen from the zone each lies in. Not yet confirmed by eye.
- **S24B, colour-scale numbers.** The scale ends (Cyp2f2 1–55, Aox3 1–22 transcripts per 10 µm bin) are
  inferred from the number of colour steps and the bundle's counts, not read from Xenium Explorer.
- **S24B, male Aox3.** The periportal bias in the male field is weak to the eye, as is its measured effect
  (log fold change, portal versus central: male 0.65, female −1.73).

## Files

| File | Content |
| --- | --- |
| `source_images/*.png` | Eight Xenium Explorer exports, unchanged copies; SHA-256 in `source_images.sha256` |
| `panel_data/coarse_registration.json` | Position of each export on the slide, from `xenium_image_panels_register.py` |
| `panel_data/export_registration.csv` | Per export: measured scale bar, slide field, match score, sex; from `xenium_image_panels_prepare.py` |
| `panel_data/s18d_cells.csv.gz` | Cell outlines and zonal calls in the two S18D fields; from the same script |
| `panel_data/panel_log.csv` | Outline sizes and cells per type in the drawn fields; rewritten by the panel script |

A redraw needs only this folder. The two preparation scripts also need `cell_feature_matrix.h5`,
`cells.csv.gz`, `cell_boundaries.parquet` and `nucleus_boundaries.parquet` of BioImage Archive
[S-BIAD3448](https://www.ebi.ac.uk/biostudies/BioImages/studies/S-BIAD3448), and the packages
scikit-image and pyarrow, which the Workflow 10 environment does not hold. Export folders in the
tables (`20260414/`, `20260520/`, `20260315/`) are the dates of the exports.

## Evidence

- Every export was located on the slide of S-BIAD3448 by cross-correlation. All are that one run, so
  export and deposit are the same section.
- Scale: the bars Xenium Explorer burned in, measured in pixels. A scale search (−1.5, 0, +1.5%) was best
  at the bar's own scale for every export.
- Sex: slide position, plus Xist-positive hepatocytes in that core (female 93%, male 9%). Agrees with
  the file names.
- One female core supplies S18C, S18D and the female half of S24B; one male core supplies the male half.

## How each panel was made

- **S18C.** `female_cyp2f2.png` and `female_cyp2e1.png`, same field. Inverted (255 − value), whole image,
  both tiles. A white box behind the scale bar hides a 62 × 16 µm corner, and a white halo under each
  outline covers dots along its edge. Each outline is the gap in the combined transcripts of both genes
  (3 µm blur, under 22% covered). The PT outline follows the vessel lumen on the DAPI export; only part of
  the CV is in that DAPI field.
- **S18D.** `fpc_dapi.png` and `fpp_dapi.png`, pixels unchanged. Outlines are the deposit's cell
  boundaries, colours the repository's `cell_type_annotations.csv`. A nucleus missing there because its
  pair was merged takes its partner's type (within 1 µm). The periportal field holds the portal vessel
  outlined in S18C.
- **S24B.** `*_viridisdensity.png`, pixels unchanged. Both sexes share one scale per gene: their
  discrete bin colours are identical, and the script stops if they are not.

## Verification (24 December 2026)

Rerun from this repository, the three panels equal the published files byte for byte apart from the
PDF creation date, and `panel_log.csv` is identical. Rerunning the two preparation scripts on the deposit's
files reproduced `coarse_registration.json` (every value), `export_registration.csv` and
`s18d_cells.csv.gz` (byte for byte).
