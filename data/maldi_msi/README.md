# MALDI-MSI inputs

Inputs of [Workflow 24](../../docs/workflow_plans/24_maldi_msi.md). All files are small tables derived from, or copied unchanged from, the MALDI imaging upload of 9 December 2026 (`DO-0012/maldi_msi`, 81 files, 19.9 GB). The raw and analysed AnnData files, the ion OME-TIFFs and the FISH images are not distributed here; they are to be deposited in MetaboLights (MALDI; the manuscript gives accession MTBLS14732) and the BioImage Archive (FISH; no accession yet).

## Experiment 4 (`expt4/`): 3 female and 3 male mice, one tissue-microarray core each

| File | Content | Origin |
| --- | --- | --- |
| `samples.csv` | Core, sex | Cores 01/03/05 female, 02/04/06 male. Which two of them the on-tissue MS/MS covered is not recorded (see [Workflow 24](../../docs/workflow_plans/24_maldi_msi.md#on-tissue-msms-figure-s15d)) |
| `core_zone_means.csv` | Mean raw intensity of each of 564 ions per core and zone over tissue pixels, for FISH zones (`fish_zone`) and Leiden zones (`maldi_zone`), with pixel counts | `scripts/core/maldi_msi/derive_expt4_means.py` on `anndatas/expt4_analysed_fish_20260803.h5ad` and `..._leiden_20260803.h5ad` inside `Expt4_new/anndatas.zip` |
| `notebook_results_fish.csv`, `notebook_results_leiden.csv` | The analysis notebooks' ion tables: QC flags (blank ratio, vessel score), Moran's I and the per-sex and per-zone tests | Unchanged copies of `results/fish/expt4_var_results_fish_20260803.csv` and `results/leiden/expt4_var_results_leiden_20260803.csv` |
| `scils_annotations_readable.csv` | MS1 candidate annotations from SCiLS | `results/scils_annotations_readable.csv`, byte-order mark removed |
| `pixels.csv.gz` | Every pixel of cores 01-06: coordinates, tissue flag, FISH zone, Leiden pass-2 cluster and Leiden zone, RMS-normalised taurocholate (m/z 514.28) | `scripts/core/maldi_msi/derive_expt4_pixels.py` on both analysed AnnData files inside `Expt4_new/anndatas.zip`; checked against extracted copies (zones and clusters identical, taurocholate within float32 rounding) |
| `figure4ij_cores.npz` | Figure 5I: female core 05 and male core 02, each on a 400 x 400 MALDI-pixel square (6.0 mm): RMS-normalised intensity of the four Figure 4 lipids, core mask, tissue flag, FISH zone, the stored per-pixel FISH values of both cores' tissue by zone (display limits), and Cyp2e1/Cyp2f2 FISH resampled at 3.75 um | `scripts/core/maldi_msi/derive_expt4_fig4ij.py` on the extracted `expt4_analysed_fish_20260803.h5ad` and the FISH image of record (below); stops unless the FISH reproduces the stored `fish_Cyp2e1` and `fish_Cyp2f2` of every pixel (all 550,497 did) |
| `msms_identifications.csv` | On-tissue iPRM-PASEF MS/MS: precursor, ion form, mobility window, diagnostic fragments and errors | Transcribed from Table Sx of `validation_msms/On-tissue iPRM-PASEF MS-MS validation.docx`; the windows were checked against that report's own isolation-window plots on 24 December 2026 and agree to 0.0002 V·s/cm² ([Workflow 24](../../docs/workflow_plans/24_maldi_msi.md#on-tissue-msms-figure-s15d)) |
| `msms_report/` | The 13 plot images of the MS/MS validation report that Figure S15D is built from | [Its README](expt4/msms_report/README.md): the images embedded in the same report, unchanged |

The zones were defined in two notebooks, kept unchanged with their outputs in [`scripts/core/maldi_msi/notebooks/`](../../scripts/core/maldi_msi/notebooks/): `Cleland_expt4_fish_zones.ipynb` (FISH zones) and `Cleland_expt4_leiden_zones.ipynb` (Leiden zones). They read the SCiLS export and the FISH image, which are not distributed here, so they are a record of the zone definition and are not run by Workflow 24.

## Experiment 2 (`expt2/`): one whole section per sex

| File | Content | Origin |
| --- | --- | --- |
| `sections.csv` | Section, sex, FISH image, Affinder matrix, Cyp2f2 threshold | `Cleland_analysis_expt2_recal.ipynb` configuration |
| `section_zone_means.csv` | Mean raw intensity of each of 373 ions per section and zone over tissue pixels, FISH and Leiden zones | `derive_expt2_step1.py` on `anndatas/expt2_analysed_20260415.h5ad` |
| `notebook_results.csv` | The notebook's ion table, including the `*_combined` columns behind 54/50/55/42 | Unchanged copy of `expt2_analysed_extra_plot_var_20260518-1.csv` |
| `pixels.csv.gz` | Every pixel of both sections: coordinates, tissue flag, FISH and Leiden zone, registered Cyp2f2 FISH intensity, RMS-normalised intensity of m/z 700.56, 771.63, 861.54, 862.54 (¹³C isotope of 861.54) and 909.54 | `derive_expt2_step1.py`, then `derive_expt2_step2.py`, which re-registers the FISH with the saved matrices and stops unless every pixel's zone equals the stored zone (all 380,950 did) |

## Source files

| Source (relative to `DO-0012/maldi_msi`) | Bytes | SHA-256 |
| --- | --- | --- |
| `Expt4_new/anndatas.zip` | 7136297080 | 26d26796d47ebd0b84f5413d47400000ae7c6abd611b05db078dd2abd83e83f1 |
| `Expt2_new/anndatas/expt2_analysed_20260415.h5ad` | 1738837345 | 1dd4d6ff4ac07cb83e3c35dbbd87921a05e27d866f575e976fa483994b535c18 |
| `Expt2_new/FISH_images/slide2_section3.tif` | 168601374 | fa429b84f29dcadc0e32f500b8bd7d97eb18234b0acbef79220668cf417d64bf |
| `Expt2_new/FISH_images/slide5_section2.tif` | 244322922 | e8ddc7b3836fb32eee99a6ffbbd4912c1d9268c9d9257c5d3a6625c84f9dbf84 |
| `Expt2_new/FISH_images/affinder/slide2_sec3_female_affine_transform.txt` | 231 | 181dfa43b67fe9391b5c993d6f19ab56d62605c35af4e8a42d1eb46b1e4cf21e |
| `Expt2_new/FISH_images/affinder/slide5_sec2_male_affine_transform.txt` | 231 | 5e5179056abcc4e3f82a98748cad0867cfa10d680f2b189f8d850440ee9375f3 |
| `Expt4_new/Cleland_expt4_fish_zones.ipynb` | 3939725 | e96e87d2921fd91158dafeb46af2a6eb6f7e4ecec486d84c8bceac08e3536995 |
| `Expt4_new/Cleland_expt4_leiden_zones.ipynb` | 5378570 | c9eb354c63bf052e22bae309f0e1a376a9e2a6b7c40dfe927b8a1f3e695f6ccc |
| `Expt4_new/results/fish/expt4_var_results_fish_20260803.csv` | 318271 | 2aa568e5f3920f95dbbab3b8daac477033cdb90b377dd2bf6360169cce038bec |
| `Expt4_new/results/leiden/expt4_var_results_leiden_20260803.csv` | 318403 | 9e1a106d415c64abd00df5493b843199b03b929aae0f35dd20162b5dcb47939d |
| `Expt4_new/results/scils_annotations_readable.csv` | 27691 | d17fe160edd2a50d2d25136dea159340c2f963fb65bfb503c4e85cc10fa289c2 |
| `Expt2_new/expt2_analysed_extra_plot_var_20260518-1.csv` | 114271 | 493db53caf0612afda6fb933c994d7e29ae52f16fdee8e724c84342fdde3c776 |
| `Expt4_new/validation_msms/On-tissue iPRM-PASEF MS-MS validation.docx` | 580046 | c0799a4d74d3e0ff26762d567ec19e3fab53046bab067660082411be8314d9f6 |

The copied CSV files are stored with LF line endings (the repository normalises text files), so their bytes differ from the CRLF originals hashed above; the content is unchanged.

The Experiment 4 FISH image of record is the copy inside `James_Expt4_update.tar` (`James_Expt4_update/FISH_images/Image_20260612_FISH_postMALDI_15.tif`, 209,198,702 bytes, SHA-256 1748c37efbadce554a4f51da8f782a4494549929262710f0be0c6b56e7d0df2e). It reproduces the per-pixel FISH values stored in the analysed AnnData exactly. The copy in `Expt4_new/FISH_images/` (209,152,850 bytes) is not the same image: its Cyp2f2 channel is about a third as bright, and it does not reproduce the stored values. Only `figure4ij_cores.npz` reads the FISH image; the other tables use the stored per-pixel values and zones.

## `expt2/derived/` (added 12 December 2026)

The Experiment 2 tables the figure scripts read from the local `fcgl_paper/maldimsi/`
folder: `expt2_analysed_extra_plot_var_20260518-1.csv` (read by `figure_4.R` and the
sorted-hepatocyte isotope check; same values as `expt2/notebook_results.csv` to
5 × 10⁻⁷), the labelled-point exports `figure_4.R` writes, and
`zonation_sex_diff_spatially_variable*.csv`. Origins and SHA-256 are in
`docs/provenance/offrepo_data_import_20261212.csv`.

## `expt2/affinder/` (added 25 December 2026)

The two affine matrices (napari-affinder) that register the RNA FISH images to the MALDI images of Experiment 2, one
female and one male section (Figure S15B–C). Origin and SHA-256 are in `docs/provenance/source_data_import_20261225.csv`.
