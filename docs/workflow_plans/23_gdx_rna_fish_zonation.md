# Workflow 23: whole-section RNA FISH zonation in sham and gonadectomised livers

**Script:** `scripts/workflows/23_gdx_rna_fish_zonation.sh`  
**Code:** `scripts/core/gdx_rna_fish/` (Python; environment in `environment.yml`)  
**Purpose:** Segment each Cyp2e1/Cyp2f2 RNA FISH section of the csb177 gonadectomy cohort into pericentral (PC) and periportal (PP) tissue with a rule that does not depend on staining intensity, compare the share of each between female sham, male sham and male GDX livers, and render Figure S13H.

**Runtime status:** Executable. A full run needs the raw slides or their level-13
export, about 15 GB and 7 minutes per slide, and preferably LSF. `--from-segmentation`
re-runs the statistics and figures from a saved segmentation on any machine with the
environment, without the images.

## Manuscript

| Reference | Role |
| --- | --- |
| [Figure S13H](../../results/current_panels.md#figs13h) | Producer. Segmented 3 mm field of every section above the % PC and % PP per mouse; Welch test of male GDX against male sham. |
| [Figure S14E](../../results/current_panels.md#figs14e) | Producer (`--cohort=cyp2c38ko`). Male Cyp2c38 hetKO versus wild type, drawn as Figure S13H. |
| Results, section 04 | Female versus male sham: no difference. Male GDX versus male sham: % PP 52.8 versus 49.7, p = 0.051. |
| Methods, whole-section zonation | Describes this segmentation. |

## Data

- **Raw:** 18 Olympus VS200 `.vsi` scans, 10×, 0.65 µm per pixel, scanned on 24 and
  25 November and 4 December 2026, on the DKFZ analysis share (see
  [the data README](../../data/RNA_FISH/gdx_csb177/README.md)). Not distributed.
- **Channels:** FITC = Cyp2e1 (pericentral), Cy3 = Cyp2f2 (periportal). No nuclear stain.
- **Figure S13H heading row:** `data/RNA_FISH/gdx_csb177/artwork/rna_fish_slide.png` and
  `slide_scanner.png`, the two pictures of the cartoon above the panel. Drawings, not data; see
  [the data README](../../data/RNA_FISH/gdx_csb177/README.md) for where they came from.
- **Mice:** one section each from 17 csb177 mice. Groups are from the csb177
  sci-RNA-seq metadata, the same cohort as [Workflow 00c](00c_gdx_zonation_preprocessing.md).

  | Group | n | Mice (csb177_) |
  | --- | --- | --- |
  | Female sham (`f_s_v`) | 6 | 7, 11, 20, 24, 34, 42 |
  | Male sham (`m_s_v`) | 6 | 1, 19, 23, 26, 33, 41 |
  | Male GDX (`m_g_v`) | 5 | 6, 8, 13, 27, 35 |

  Mice 19, 26 and 35 had no pump; the tests are repeated without them.
- **Excluded:** the 24 November scan of CSB177_41 (low contrast, tile shading, an
  out-of-section bead). Its 4 December rescan is used.

## Method

Code: `fish_zone_segment.py`. Per slide, at 2.6 µm per pixel:

1. **Tissue:** Otsu threshold on smoothed log(Cyp2e1 + Cyp2f2), sinusoid holes
   filled and larger lumens left out. Slide and coverslip edges and scan-frame bands
   along the image border are removed (at most 5.6% of tissue per slide; % PP moved
   by at most 0.3 points). A 40 µm band at the section edge and the brightest 0.5%
   of pixels in each channel (folds, vessel walls, debris) are excluded.
2. **Local standardisation:** each probe is smoothed (8 µm, about one hepatocyte)
   and standardised against its local mean and SD over 200 µm, from linear
   intensities inside tissue.
3. **Call:** a pixel is PC if z(Cyp2e1) > z(Cyp2f2), otherwise PP.

Any change I' = a·I + b leaves z unchanged, so gain, exposure, background and lower
expression over a constant background do not move the boundary. Two single-probe
rules are reported as well: Cyp2e1-only (PC if z(Cyp2e1) > 0; never sees Cyp2f2) and
Cyp2f2-only (PP if z(Cyp2f2) > 0). Each slide is also cut into 1 mm tiles, and each
slide is re-segmented after three synthetic distortions: per-channel gain and
offset, Cyp2f2 log-contrast halved, and noise added to Cyp2f2.

Statistics (`fish_zone_segment_summary.py`): one section per mouse, two-sided Welch
t-test, for all mice and for mice with a pump. `gdx_zone_shares.py` recomputes the
Figure S13H p value with SciPy and stops if it disagrees with `segment_tests.csv`; it
and `fish_overview_figure.py` also check every map against `segment_per_slide.csv`.

## Cyp2c38 hetKO arm (`--cohort=cyp2c38ko`)

Male wild type (csb327-3, 7, 15, 23, 27, 31) versus male hetKO (4, 8, 11, 16, 28, 32), one section each, scanned on
17 December 2026 ([data README](../../data/RNA_FISH/cyp2c38ko_csb327/README.md)). Segmentation and parameters are those of
the csb177 arm. These scans carry DAPI as channel 0, so the probes are selected by name through the `plane0` and `plane1`
columns of `acquisition.tsv`. `hetko_zone_summary.py` runs the Welch tests and draws `panels/FigureS14E.pdf`.

| % periportal, mean ± SD | Wild type | hetKO | hetKO − wild type (95% CI) | Welch p |
| --- | --- | --- | --- | --- |
| Two-probe | 53.8 ± 2.8 | 53.1 ± 1.5 | −0.7 (−3.7 to 2.3) | 0.61 |
| Cyp2e1-only | 64.3 ± 3.5 | 62.7 ± 1.8 | −1.6 (−5.4 to 2.1) | 0.34 |
| Cyp2f2-only | 44.4 ± 3.2 | 44.2 ± 1.6 | −0.3 (−3.7 to 3.2) | 0.86 |
| Median of 1 mm tiles | 53.9 ± 3.1 | 53.4 ± 2.1 | −0.5 (−4.0 to 3.0) | 0.74 |

No difference was detected. The interval does not exclude a shift of up to about 3 to 4 points. Sections are smaller than
in csb177 (16 to 35 mm² analysed, 18 to 37 tiles).

Adding this arm changed channel selection, the sample-name pattern and the section count in the shared code. One csb177
slide (CSB177_26), re-exported and re-segmented with the changed code, reproduced its published label map and table row
exactly, and `--from-segmentation` reproduced the published csb177 test tables byte for byte.

## Commands

Run from the repository root with the environment in
`scripts/core/gdx_rna_fish/environment.yml` (or `--python=PATH`).

```sh
# check the inputs only
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --validate-only --vsi=/path/to/20261204_gdx_fish

# Cyp2c38 hetKO arm, full run
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --cohort=cyp2c38ko \
  --vsi=/path/to/20261217_cyp2c38ko_fish --scheduler=lsf --output=results/runs/workflow23_hetko_rna_fish_<date>

# full run from the raw slides, one LSF job per slide
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --vsi=/path/to/20261204_gdx_fish \
  --scheduler=lsf --output=results/runs/workflow23_gdx_rna_fish_<date>

# statistics and figures only, from the published segmentation
bash scripts/workflows/23_gdx_rna_fish_zonation.sh \
  --from-segmentation=results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish \
  --output=results/runs/workflow23_figures_<date>
```

`--level-dir=DIR` reuses an existing level-13 OME-TIFF export. The output directory
must be new and outside `results/current`, `results/figure_panels`, `data` and
`scripts`. The run copies its code into `code/` first, and LSF jobs use that copy.

## Outputs

| Path in the run | Content |
| --- | --- |
| `panels/Figure3B.pdf` | Figure S13H, as promoted to `results/figure_panels/FigureS13/`. Since 23 December 2026 with the RNA-FISH heading row, on a transparent page of 152 × 223 pt at the size used in Figure 4. The heading row is complete: later the same day the slide, its two probe squares and the slide scanner, which had been added by hand in Illustrator, became part of the panel, so nothing in Figure S13H is assembled outside the repository |
| `source_data/Figure4B_{points,summary,fields}.csv` | Plotted values, group means, and each displayed field's % PP next to its section's |
| `tables/segment_per_slide.csv` | Per section: analysed area, % PC and % PP under each rule and distortion, tile medians |
| `tables/segment_tests.csv` | Welch tests for every metric, all mice and pump-only |
| `tables/segment_tiles.csv`, `tables/segment_tile_summary.csv` | % PP per 1 mm tile and per-section tile summaries |
| `tables/segment_summary_stdout.txt` | Group means and the printed test tables |
| `figures/fish_zone_segment.pdf` | % PP under the three rules, and tile distributions per mouse |
| `figures/gdx_fish_segmentation_overview.jpg` | All 17 segmented sections at one scale |
| `figures/Figure4B_dotplot_only.pdf` | The Figure S13H dot plot without the image fields |
| `segment_maps/*.map.npz` | Label maps (5.2 µm per pixel): input for `--from-segmentation` |
| `qc_segment/*.png` | Per slide: raw composite, segmentation and % PP per tile (full runs only) |
| `input_sha256.csv`, `run_manifest.json` | Input hashes, repository commit, scheduler and package versions |

`work/` (export, per-slide parts) and `logs/` are run-local.

## Published results

`results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/` holds
the outputs of the 9 December 2026 run (`results/runs/workflow23_gdx_rna_fish_20261209`,
repository commit `05bc313`), apart from `panels/`, which is promoted to the canonical
panel folder. Its `README.md` records the run and the comparison with the original
analysis. `05bc313`, which the frozen `run_manifest.json` also records, was rewritten
before publication. Its Workflow 23 code and inputs are identical to those of the
published commit `eec297b`.

% periportal tissue, mean ± SD (Welch t-test, two-sided):

| Rule | Female sham | Male sham | Male GDX | GDX − male sham | Pump only (4 v 4) |
| --- | --- | --- | --- | --- | --- |
| Two-probe (Figure S13H) | 51.2 ± 1.1 | 52.8 ± 2.9 | 49.7 ± 1.3 | −3.1, p = 0.051 | −4.2, p = 0.08 |
| Cyp2e1-only | 64.5 ± 2.0 | 63.4 ± 2.4 | 65.7 ± 0.9 | +2.3, p = 0.06 | +1.7, p = 0.34 |
| Cyp2f2-only | 42.8 ± 1.2 | 42.5 ± 1.1 | 40.0 ± 1.2 | −2.5, p = 0.006 | −2.9, p = 0.02 |
| Median of 1 mm tiles | | | | −2.8, p = 0.08 | |

Female sham versus male sham: no difference under any rule (p ≥ 0.25).

## Vulnerabilities and decisions

- **Autoexposure: never compare absolute intensity between sections.** All slide-scanner images were acquired with
  autoexposure (James, 17 December 2026).
- **csb327: Cy3 exposure is fully confounded with genotype.** All wild-type sections were imaged at 0.445 s and all hetKO
  sections at 0.726 s, so a Cyp2f2 intensity difference cannot be attributed to genotype, and no statistical adjustment
  can separate the two. The local standardisation cancels gain and offset, but not differences in noise or saturation.
  FITC exposure was 1.0 s on every slide, so the Cyp2e1-only rule, which never reads Cy3, is the check that does not
  depend on the confounded channel: it also shows no difference (p = 0.34).
  `hetko_exposure_check.py` re-segments every section, tissue mask included, after normalising both channels to counts per
  second or to their tissue median, and after adding the shot noise of the shorter exposure to the hetKO sections. No
  section moved by more than 0.55 points and the comparison stayed null (p = 0.49 to 0.61). The camera offset (100 counts)
  and gain used are nominal values, not measured. Tables: `results/current/04_pericentral_and_periportal_hepatocyte_bias/cyp2c38ko_rna_fish/tables/`.
- **csb327 section quality.** csb327-7 (wild type) has large tears, csb327-31 and -32 smaller ones, and csb327-15 (wild
  type) is small and runs into the slide edge. All are kept. Leaving out 7, 15 or all four keeps the result null
  (p = 0.18 to 1.00).
- **No positive control yet.** Centring each probe on its local mean pulls the
  two-probe rule towards 50%. Synthetic shrinkage of the periportal domain in sham
  sections, to show that a real change of a few points would be detected, has not
  been run. Run it before presenting the result as negative.
- **Scan day and sex are confounded.** All six female shams were scanned on
  4 December; the males on 24 and 25 November, except the CSB177_41 rescan. The
  segmentation is gain- and offset-invariant, but the female versus male comparison
  cannot exclude other scan-day effects. Male GDX and male sham share scan days.
- **Rules disagree in direction.** Only the Cyp2f2-only rule gives a significant GDX
  difference; the Cyp2e1-only rule goes the other way. The two-probe difference rests
  mainly on two male shams with high % PP (csb177_1 and csb177_41).
- **Pumps.** Three mice had no pump; the pump-only tests have four per group.
- **Superseded readouts.** An Otsu threshold area and a lobular-profile readout both
  depend on staining intensity and were replaced. Their code and results at the time
  are in `miscellaneous/older_code/gdx_rna_fish_superseded_20261209/`.
- **Provenance.** Until 17 December 2026 the code in `scripts/core/gdx_rna_fish/` was byte-identical to the
  original `fcgl_paper/gdx_fish/scripts/`; `export_level.sh` keeps that folder's
  default bftools path, which the workflow always overrides. The
  [import ledger](../provenance/gdx_rna_fish_import_20261209.csv) lists every
  imported and regenerated file with its SHA-256.
- **Supersedes** the six-core female/male RNA FISH panel formerly rendered by
  [Workflow 19](19_manuscript_cohort_panels.md#cyp2c38-organ-weights).
