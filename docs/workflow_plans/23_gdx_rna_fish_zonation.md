# Workflow 23: whole-section RNA FISH zonation in sham and gonadectomised livers

**Script:** `scripts/workflows/23_gdx_rna_fish_zonation.sh`  
**Code:** `scripts/core/gdx_rna_fish/` (Python; environment in `environment.yml`)  
**Purpose:** Segment each Cyp2e1/Cyp2f2 RNA FISH section of the csb177 gonadectomy cohort into pericentral (PC) and periportal (PP) tissue with a rule that does not depend on staining intensity, compare the share of each between female sham, male sham and male GDX livers, and render Figure 4B.

**Runtime status:** Executable. A full run needs the raw slides or their level-13
export, about 15 GB and 7 minutes per slide, and preferably LSF. `--from-segmentation`
re-runs the statistics and figures from a saved segmentation on any machine with the
environment, without the images.

## Manuscript

| Reference | Role |
| --- | --- |
| [Figure 4B](../../results/current_panels.md#fig4b) | Producer. Segmented 3 mm field of every section above the % PC and % PP per mouse; Welch test of male GDX against male sham. |
| [Figure S20B](../../results/current_panels.md#figs20b) | Partial. Supplies the female versus male and gonadectomy versus sham proportions. The legend also names a Cyp2c38 hetKO versus wild-type arm; no imaging for that arm exists. |
| Results, section 04 | Female versus male sham: no difference. Male GDX versus male sham: % PP 52.8 versus 49.7, p = 0.051. |
| Methods, whole-section zonation | Describes this segmentation. |

## Data

- **Raw:** 18 Olympus VS200 `.vsi` scans, 10×, 0.65 µm per pixel, scanned on 24 and
  25 November and 4 December 2026, on the DKFZ analysis share (see
  [the data README](../../data/RNA_FISH/gdx_csb177/README.md)). Not distributed.
- **Channels:** FITC = Cyp2e1 (pericentral), Cy3 = Cyp2f2 (periportal). No nuclear stain.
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
t-test, for all mice and for mice with a pump. `figure_4b_gdx.py` recomputes the
Figure 4B p value with SciPy and stops if it disagrees with `segment_tests.csv`; it
and `fish_overview_figure.py` also check every map against `segment_per_slide.csv`.

## Commands

Run from the repository root with the environment in
`scripts/core/gdx_rna_fish/environment.yml` (or `--python=PATH`).

```sh
# check the inputs only
bash scripts/workflows/23_gdx_rna_fish_zonation.sh --validate-only --vsi=/path/to/20261204_gdx_fish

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
| `panels/Figure4B.{pdf,svg,png}` | Figure 4B, as promoted to `results/figure_panels/Figure4/` |
| `source_data/Figure4B_{points,summary,fields}.csv` | Plotted values, group means, and each displayed field's % PP next to its section's |
| `tables/segment_per_slide.csv` | Per section: analysed area, % PC and % PP under each rule and distortion, tile medians |
| `tables/segment_tests.csv` | Welch tests for every metric, all mice and pump-only |
| `tables/segment_tiles.csv`, `tables/segment_tile_summary.csv` | % PP per 1 mm tile and per-section tile summaries |
| `tables/segment_summary_stdout.txt` | Group means and the printed test tables |
| `figures/fish_zone_segment.{pdf,png}` | % PP under the three rules, and tile distributions per mouse |
| `figures/gdx_fish_segmentation_overview.jpg` | All 17 segmented sections at one scale |
| `figures/Figure4B_dotplot_only.{pdf,svg,png}` | The Figure 4B dot plot without the image fields |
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
| Two-probe (Figure 4B) | 51.2 ± 1.1 | 52.8 ± 2.9 | 49.7 ± 1.3 | −3.1, p = 0.051 | −4.2, p = 0.08 |
| Cyp2e1-only | 64.5 ± 2.0 | 63.4 ± 2.4 | 65.7 ± 0.9 | +2.3, p = 0.06 | +1.7, p = 0.34 |
| Cyp2f2-only | 42.8 ± 1.2 | 42.5 ± 1.1 | 40.0 ± 1.2 | −2.5, p = 0.006 | −2.9, p = 0.02 |
| Median of 1 mm tiles | | | | −2.8, p = 0.08 | |

Female sham versus male sham: no difference under any rule (p ≥ 0.25).

## Vulnerabilities and decisions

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
- **Provenance.** The code in `scripts/core/gdx_rna_fish/` is byte-identical to the
  original `fcgl_paper/gdx_fish/scripts/`; `export_level.sh` keeps that folder's
  default bftools path, which the workflow always overrides. The
  [import ledger](../provenance/gdx_rna_fish_import_20261209.csv) lists every
  imported and regenerated file with its SHA-256.
- **Supersedes** the six-core female/male RNA FISH Figure 4B formerly rendered by
  [Workflow 19](19_manuscript_cohort_panels.md#cyp2c38-organ-weights).
