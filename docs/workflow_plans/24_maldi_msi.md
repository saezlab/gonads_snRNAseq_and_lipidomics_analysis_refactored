# Workflow 24: MALDI-MSI lipid zonation by sex

**Script:** `scripts/workflows/24_maldi_msi.R`<br>
**Code:** `scripts/core/maldi_msi/` (R analysis; Python scripts that derive the committed inputs once)<br>
**Purpose:** Test whether lipid zonation differs between female and male livers with MALDI mass spectrometry imaging and same-section Cyp2f2 RNA FISH, and render Figure 4H–J, Figure S22A and S22E–G and Table S26.

**Runtime status:** Executable. It reads only the derived tables in `data/maldi_msi/` (about 9 MB) and runs in under a minute. The tables were derived once from the analysed AnnData files (see [Deriving the inputs](#deriving-the-inputs)).

## Experiments

| | Experiment 4 (primary) | Experiment 2 (independent experiment) |
| --- | --- | --- |
| Tissue | Tissue microarray, one 3 mm core per mouse | One whole left lateral lobe section per sex |
| Animals | 3 female, 3 male (cores 01/03/05 female, 02/04/06 male) | 1 female, 1 male |
| Ions | 564 detected, 497 after the blank and vessel flags | 373 |
| Mass accuracy | Not recalibrated, ±10 mDa | Recalibrated, ±10 ppm |
| Zones | Cyp2f2/Cyp2e1 FISH registered to MALDI pixels (primary); Leiden zones as a check | Cyp2f2 FISH registered to MALDI pixels (primary); Leiden zones as a check |
| Unit of replication | Mouse | None: one section per sex, so effects are descriptive |
| Analysis notebook | `Cleland_expt4_fish_zones.ipynb`, `Cleland_expt4_leiden_zones.ipynb` | `Cleland_analysis_expt2_recal.ipynb` |

The on-tissue MS/MS identifications (Figure S22B) were acquired on Experiment 4 core 04 (male). Both experiments were analysed by the MALDI imaging collaborator; this workflow reproduces those analyses from their outputs and adds the tests below.

Experiment 4 leads the Figure 4H counts because it has the mouse as the unit of replication and because its sexes share one slide. In Experiment 2 every sex comparison is also a comparison between two slides. Figure 4I–J (zoomed crops) and S22H–I (whole sections) use Experiment 2, whose sections show the lobular pattern better than 3 mm cores.

## Manuscript

| Reference | Role |
| --- | --- |
| [Figure 4H](../../results/current_panels.md#fig4h) | Producer. Experiment 4 zonation × sex scatter of the 497 unflagged ions; 115 / 57 / 22 / 41 female-pericentral / female-periportal / male-pericentral / male-periportal ions. |
| [Figure S22H–I](../../results/current_panels.md#figs22i) | Producer. Entire Experiment 2 sections: registered Cyp2f2 FISH and ion images, female and male section. S22H: CerP 40:1;O2 (m/z 700.56) and SM 40:1;O2 (771.64). S22I: PI 36:2 (861.55) and PI 40:6 (909.55). Until 13 December 2026 these were Figure 4I–J; the main figure now shows zoomed crops assembled outside this workflow. |
| [Figure S22A](../../results/current_panels.md#figs22a) | Producer. Experiment 2 FISH zone assignment and Leiden zones on both sections. |
| Figure S22E | Producer (new panel). Experiment 4 per-mouse log2 PC / PP of the four Figure 4 lipids and the sex × zone interaction test. |
| Figure S22F | Producer (new panel). Experiment 2 zonation × sex scatter, 373 ions; reproduces 54 / 50 / 55 / 42. |
| Figure S22G | Producer (new panel). Agreement between the experiments on 283 one-to-one matched, unflagged ions. |
| [Table S26](../../results/current_panels.md#tables26) | Producer. Ion statistics for both experiments, with MS1 candidate annotations, MS/MS status and the cross-experiment match. |
| Table SXYZ (MS/MS) | Producer. `msms_identifications_linked.csv`: each fragment with its Experiment 4 ion and matched Experiment 2 ion. |
| Figure S22B | Not produced. S22B is the MS/MS report figure (spectra and mobilograms; no raw export). The positive-ion panel (former S22C) was dropped on 15 December 2026 because zones cannot be assigned by FISH/IF after positive-mode MALDI-MSI. |

## Statistics

**Experiment 4.** One mean raw intensity per ion, mouse and zone over the tissue pixels. Per sex, zonation is log2 of the mean over mice of the PC means against the PP means, tested by paired t-test across the three mice. Per zone, the sex effect is log2 F / M, tested by Welch t-test. BH across all 564 ions. This is the notebook's analysis and the workflow stops if it differs from the notebook's saved results (log2FC to 1e-4; p-values within 0.05 on the log10 scale, because the notebook averaged float32 intensities and paired tests on three mice amplify that rounding).

The sex × zone interaction is new to this workflow: for each mouse, d = log2 (PC mean / PP mean); the female and male d are compared by a pooled-variance t-test (as for the sorted hepatocytes, S22D), BH across the 497 unflagged ions. With 3 versus 3 the exact relabelling test has 20 labellings and cannot go below p = 0.10, so the t-test is reported; `complete_separation` records whether every female d lies above (or below) every male d.

**Experiment 2.** log2 ratios of the section × zone mean intensities. The notebook reported the mean of 1,000 pixel bootstraps; the exact ratios differ by at most 0.005 and no ion changes category. With one section per sex, the effects describe effect size only.

**Categories (both experiments; the text rule).** Combined zonation = mean of the female and male log2 PC / PP; combined sex = mean of the pericentral and periportal log2 F / M. An ion is sex- and zone-biased if |combined zonation| > 0.05 and |combined sex| > 0.2, and is coloured by the sign of each. Note that the Experiment 4 notebook's own `*_combined` columns pool the per-mouse means instead; this workflow uses the mean of the two effects in both experiments so that the rule is the same. Experiment 4 flagged ions (blank ratio < 3 or vessel score > 0.4, from the notebook) are excluded.

**Matching.** An Experiment 2 ion is matched to the nearest Experiment 4 ion if they differ by < 5 mDa and no other Experiment 4 ion lies within 10 mDa: 297 matches, 283 with an unflagged Experiment 4 ion.

## Results (run of 10 December 2026)

| | Experiment 4, FISH zones | Experiment 4, Leiden zones | Experiment 2, FISH zones |
| --- | --- | --- | --- |
| Ions | 497 | 497 | 373 |
| F-PC / F-PP / M-PC / M-PP | 115 / 57 / 22 / 41 | 108 / 66 / 25 / 41 | 54 / 50 / 55 / 42 |

Sex × zone interaction in Experiment 4 (FISH zones; Leiden zones in brackets), per-mouse log2 PC / PP:

| Lipid (m/z) | Female mean | Male mean | p |
| --- | --- | --- | --- |
| CerP 40:1;O2 (700.56) | +0.17 | +0.42 | 0.0055 (0.0016) |
| SM 40:1;O2 (771.64) | +0.17 | +0.44 | 0.0038 (0.0020) |
| PI 36:2 (861.55) | +0.25 | −0.34 | 0.0023 (0.00018) |
| PI 40:6 (909.55) | +0.68 | +0.08 | 0.0072 (0.00033) |

Only PI 36:2 changes sign between the sexes; PI 40:6 is zonated in females only, and CerP and SM are pericentral in both sexes, about twice as strongly in males. Lipidome-wide, 224 of 497 ions have an interaction at BH < 0.1. Agreement on matched ions: zonation r = 0.91 in each sex, sex effect r = 0.74–0.75.

## Images

Figure S22H–I show RMS-normalised intensities from the analysed AnnData (`layers/RMS_intensities`) of the Experiment 2 sections at the 15 µm MALDI pixel, with each section scaled from 0 to its 99.5th percentile so that the zonal pattern is visible in both sexes; abundance differences between the sexes are read from Figure 4H and S22E, not from colour. The FISH row is the Cyp2f2 channel resampled to the MALDI grid with the notebook's Affinder matrix and nearest-neighbour interpolation; scale bars are 500 µm. PI 36:2 is shown at m/z 861.55; the earlier panel and the Experiment 4 notebook's showcase list used the 862.55 ¹³C isotope. Their source data (`FigureS22H_display.csv`, `FigureS22I_display.csv`) give, per section and channel, the pixel column read from `data/maldi_msi/expt2/pixels.csv.gz` and the display limits; `FigureS22A_zone_pixels.csv` gives the plotted pixel count per section, method and zone. The per-pixel values stay in the tracked pixel table rather than being copied per panel.

## Commands

```sh
Rscript scripts/workflows/24_maldi_msi.R --validate-only
Rscript scripts/workflows/24_maldi_msi.R --output=results/runs/workflow24_maldi_<date>
```

`--validate-only` recomputes every statistic, checks it against both notebooks and the 54 / 50 / 55 / 42 counts, and writes nothing. The output directory must not exist and must not lie under `results/current`, `results/figure_panels`, `data` or `scripts`.

## Deriving the inputs

Run once from the MALDI upload (`DO-0012/maldi_msi`), on LSF because the AnnData files are 1.7–4.3 GB. Not part of the default run.

```sh
# Experiment 4: per mouse x zone means for FISH and Leiden zones, read inside anndatas.zip without extracting it
python3 -I scripts/core/maldi_msi/derive_expt4_means.py <maldi_msi>/Expt4_new/anndatas.zip \
  anndatas/expt4_analysed_fish_20260803.h5ad expt4_core_zone_means_fish.csv scripts/core/maldi_msi
# Experiment 2 step 1 (h5py): section x zone means and the per-pixel values of the Figure 4 ions
python3 -I scripts/core/maldi_msi/derive_expt2_step1.py <maldi_msi>/Expt2_new/anndatas/expt2_analysed_20260415.h5ad OUTDIR
# Experiment 2 step 2 (tifffile): register the Cyp2f2 FISH; stops unless every pixel's zone matches the stored zone
python3 -I scripts/core/maldi_msi/derive_expt2_step2.py OUTDIR/expt2_pixels_step1.npz <maldi_msi>/Expt2_new/FISH_images OUTDIR/expt2_pixels.csv.gz
```

The registration in step 2 reproduced the stored FISH zone of all 380,950 pixels. See [the data README](../../data/maldi_msi/README.md) for the source files and their hashes.

## Vulnerabilities

- Experiment 2 has one section per sex; its sex effects are confounded with slide.
- Experiment 4 cores cover fewer lobules per mouse than a whole section, and the data were not recalibrated (±10 mDa); ions within 10 mDa of each other are not matched across experiments.
- The QC flags, tissue masks and zone calls are the collaborator's and are taken as given.
- The interaction test and the Experiment 4 text-rule categories are additions to the collaborator's analysis; the collaborator should review them.
- The raw AnnData/OME-TIFF files still need public deposition (MetaboLights; FISH images to the BioImage Archive).
