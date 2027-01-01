# Xenium image panels: Figures 2E, 4E, S13C, S13D, S13E and S13F

Figures 2E, S13E and S13F have [their own section](#figures-2e-s13e-and-s13f). The rest of this page is about S13C, S13D and 4E.

Xenium Explorer exports and the small tables that place them. Drawn by
[`xenium_image_panels.py`](../../../scripts/core/xenium/xenium_image_panels.py) as part of
[Workflow 10](../../../docs/workflow_plans/10_xenium_analysis.md); added 24 December 2026.

```bash
conda activate fcgl-xenium                     # scripts/core/xenium/environment.yml; Arial must be installed
python -s scripts/core/xenium/xenium_image_panels.py                 # results/figure_panels/FigureS13 and FigureS17
python -s scripts/core/xenium/xenium_image_panels.py --output=DIR    # the same panels in another folder
```

## Checked against the transcripts, 24 December 2026

Tested on `transcripts.parquet` (quality value 20 or more) and the DAPI focus image of S-BIAD3448.

- **S13C, vein outlines: confirmed.** The CV lumen is ringed by *Glul* (24 to 27 transcripts per 100 µm²
  within 50 µm, against 3 to 5 at the portal vessels), without *Krt19*. Around the PT lumen *Cyp2f2* and
  *Hal* are high, and *Krt19*-positive bile-duct cells lie at its edge (113 *Krt19* transcripts within
  25 µm, against 0 at the CV). Both lumens hold almost no transcripts and no nuclei. The panel has no
  arterial marker, so PT is a portal tract; the hepatic artery is not shown.
- **4E, colour-scale numbers: confirmed.** In every sampled bin of the four exports the colour step equals the
  transcripts in that 10 × 10 µm bin. The lowest step holds 0 and 1, the highest 55 or more (*Cyp2f2*) or
  22 or more (*Aox3*).
- **4E, *Aox3*: the sex inversion holds in all ten cores.** Mean log2(periportal/pericentral) transcripts
  per hepatocyte, one value per core: female −1.42 (−1.52 to −1.35), male 0.35 (0.28 to 0.42). The male bias
  is consistent but small, about 1.3-fold. The male core drawn has the smallest bias of the five.

## Files

| File | Content |
| --- | --- |
| `source_images/*.png` | Twenty Xenium Explorer exports, unchanged copies, eight for S13C, S13D and 4E and twelve for 2E, S13E and S13F; SHA-256 in `source_images.sha256` |
| `panel_data/coarse_registration.json` | Position of each export on the slide, from `xenium_image_panels_register.py` |
| `panel_data/export_registration.csv` | Per export: measured scale bar, slide field, match score, sex; from `xenium_image_panels_prepare.py` |
| `panel_data/marker_density.csv.gz` | 4E: *Gls2* and *Aox3* transcripts (quality value 20 or more) per 10 × 10 µm bin of the two fields; from `xenium_marker_density.py` |
| `panel_data/s13d_cells.csv.gz` | Cell outlines and zonal calls in the two S13D fields; from the same script |
| `panel_data/panel_log.csv` | Outline sizes and cells per type in the drawn fields; rewritten by the panel script |
| `panel_data/main_figure_tiles.csv` | Figures 2E, S13E, S13F: one row per tile with export, gene, sex, core, scale bar, slide position, crop and rotation |
| `panel_data/main_figure_log.csv` | Figures 2E, S13E, S13F: drawn scale-bar lengths, and each outline's place and area on the slide; rewritten by the script |
| `panel_data/main_figure_check.csv` | Figures 2E, S13E, S13F: result of `--check` on the transcripts |

A redraw needs only this folder. `xenium_marker_density.py` needs `transcripts.parquet`; the other two preparation scripts need `cell_feature_matrix.h5`,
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
- One female core supplies S13C, S13D and the female half of 4E; one male core supplies the male half.

## How each panel was made

- **S13C.** `female_cyp2f2.png` and `female_cyp2e1.png`, same field. Inverted (255 − value), whole image,
  both tiles. A white box behind the scale bar hides a 62 × 16 µm corner, and a white halo under each
  outline covers dots along its edge. Each outline is the gap in the combined transcripts of both genes
  (3 µm blur, under 22% covered). The PT outline follows the vessel lumen on the DAPI export; only part of
  the CV is in that DAPI field.
- **S13D.** `fpc_dapi.png` and `fpp_dapi.png`, pixels unchanged. Outlines are the deposit's cell
  boundaries, colours the repository's `cell_type_annotations.csv`. A nucleus missing there because its
  pair was merged takes its partner's type (within 1 µm). The periportal field holds the portal vessel
  outlined in S13C.
- **4E.** The counts of `marker_density.csv.gz` as even greys, white (≤ 1) to black (≥ 22), one scale for both genes
  and both sexes. *Gls2* is periportal and has no sex bias in FCG hepatocytes (log fold change −0.016, FDR 1). The
  *Aox3* counts equal the colour steps of `*_aox3_viridisdensity.png`, the Xenium Explorer exports of the same two
  cores, in every bin of the two fields; the exports themselves are no longer drawn.

## Verification (24 December 2026)

Rerun from this repository, the three panels equal the published files byte for byte apart from the
PDF creation date, and `panel_log.csv` is identical. Rerunning the two preparation scripts on the deposit's
files reproduced `coarse_registration.json` (every value), `export_registration.csv` and
`s13d_cells.csv.gz` (byte for byte).

## Figures 2E, S13E and S13F

Drawn by [`xenium_main_figure_panels.py`](../../../scripts/core/xenium/xenium_main_figure_panels.py), added
25 December 2026. They replace images placed by hand in Illustrator; James chose the original exports.

```bash
python -s scripts/core/xenium/xenium_main_figure_panels.py                              # results/figure_panels/Figure2 and Figure4
python -s scripts/core/xenium/xenium_main_figure_panels.py --check=transcripts.parquet  # needs pyarrow and S-BIAD3448's transcripts
```

| Panel | Exports | Female tile | Male tile |
| --- | --- | --- | --- |
| 2E | `{female,male}_{cyp2b9,nipal1,c8a,slco1a1}.png`, 21 January 2026 | core 6, 163 x 163 um | core 1, 166 x 166 um |
| 3E | `cyp2c38_{female,male}.png`, 16 May 2026 | core 6, 419 x 203 um | core 1, 398 x 193 um, turned by 155.5 degrees |
| 3F | `c9_{female,male}.png`, 16 May 2026 | as 3E | as 3E |

- **Source.** Dropbox `postdoc/manuscripts/ms_fourcoregenotypesliver/FCGL_FirstSubmission/Archive/Figures/Fig4-5/`,
  folders `Xenium_Explorer_Exports/20260121` (2E) and `20260516` (3E, 3F). The SHA-256 in
  `source_images.sha256` equal those of the Dropbox files.
- **Fields.** Found by matching the images inside `FCGL_Fig2.ai` and `FCGL_Fig4.ai` of 25 December 2026 with the
  exports. The 2E tiles equal the export crops pixel for pixel, apart from a mask at the tile edge. The 3E and 3F female tiles are crops. Their male
  tiles are the exports turned and scaled; the turn was fitted on the dots (0.3 pixel error) and is the same for both genes.
- **Slide position.** Fitted on the transcripts of the sparse exports, whose dots can be told apart. Exports of one
  sex and date share one view, so the crowded ones take the fit of their sibling (`registered_on`).
- **Core and sex.** From the slide position: core 6 is female and core 1 male, by the Xist check of Workflow 10.
- **Outlines.** CV and PT outlines, labels and tile boxes are the artwork's own, read from the `.ai` files. They were
  drawn by hand. Within 25 um of every CV outline *Glul* is at 22 to 28 transcripts per 100 um2, against 3 to 5 at
  the PT outlines; *Cyp2f2* is at 26 at both PT outlines, against about 1 at the CVs; *Krt19* is at 1.5 to 2.1 against 0.
- **Windows of 2E.** Since 1 January 2027 the panel draws two of its four genes, *Cyp2b9* and *C8a*, each tile cut to an upright
  window of 713 x 1177 export pixels centred on the central vein. All four windows are at one scale. `--check` still tests the
  full fields of all four genes.
- **Pixels.** 2E unchanged. 3E and 3F are inverted (255 - value), both sexes and genes alike. The 3E and 3F exports
  carry a transparency channel that holds the soft edge of each dot, and the script applies it. Leaving it out makes
  the dots cover almost half as much area again.
- **Scale bars.** 50 um, from the bar Xenium Explorer burned into each export; it agrees with the slide position to 0.2%.
- **Check.** All transcripts of the drawn gene in each field (quality value 20 or more) lie on a dot, in all twelve tiles.
