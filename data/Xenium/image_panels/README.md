# Xenium image panels: Figures S18C, S18D and S24B

Xenium Explorer exports and the small tables that place them. Drawn by
[`xenium_image_panels.py`](../../../scripts/core/xenium/xenium_image_panels.py) as part of
[Workflow 10](../../../docs/workflow_plans/10_xenium_analysis.md); added 24 December 2026.

```bash
conda activate fcgl-xenium                     # scripts/core/xenium/environment.yml; Arial must be installed
python -s scripts/core/xenium/xenium_image_panels.py                 # results/figure_panels/FigureS18 and FigureS24
python -s scripts/core/xenium/xenium_image_panels.py --output=DIR    # the same panels in another folder
```

## Checked against the transcripts, 24 December 2026

Tested on `transcripts.parquet` (quality value 20 or more) and the DAPI focus image of S-BIAD3448.

- **S18C, vein outlines: confirmed.** The CV lumen is ringed by *Glul* (24 to 27 transcripts per 100 µm²
  within 50 µm, against 3 to 5 at the portal vessels), without *Krt19*. Around the PT lumen *Cyp2f2* and
  *Hal* are high, and *Krt19*-positive bile-duct cells lie at its edge (113 *Krt19* transcripts within
  25 µm, against 0 at the CV). Both lumens hold almost no transcripts and no nuclei. The panel has no
  arterial marker, so PT is a portal tract; the hepatic artery is not shown.
- **S24B, colour-scale numbers: confirmed.** In every sampled bin of the four exports the colour step equals the
  transcripts in that 10 × 10 µm bin. The lowest step holds 0 and 1, the highest 55 or more (*Cyp2f2*) or
  22 or more (*Aox3*).
- **S24B, *Aox3*: the sex inversion holds in all ten cores.** Mean log2(periportal/pericentral) transcripts
  per hepatocyte, one value per core: female −1.42 (−1.52 to −1.35), male 0.35 (0.28 to 0.42). The male bias
  is consistent but small, about 1.3-fold. The male core drawn has the smallest bias of the five.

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
