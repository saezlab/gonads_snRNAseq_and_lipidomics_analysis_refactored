# Workflow 24: MALDI-MSI lipid zonation by sex

**Script:** `scripts/workflows/24_maldi_msi.R`<br>
**Code:** `scripts/core/maldi_msi/` (R analysis; Python scripts that derive the committed inputs once)<br>
**Purpose:** Test whether lipid zonation differs between female and male livers with MALDI mass spectrometry imaging and same-section Cyp2f2 RNA FISH, and render Figures 4H and 4I, S16A–D and S15B–D and Table S26.

**Runtime status:** Executable. It reads only the derived inputs in `data/maldi_msi/` (about 26 MB) and runs in under a minute. Figure 4I is drawn by a Python script the workflow calls (`MALDI_PY`, default `python3`, with numpy and matplotlib); `scripts/core/maldi_msi/environment.yml` pins that environment, and its matplotlib pin is the one the committed 3I and 3J reproduce under. The tables were derived once from the analysed AnnData files (see [Deriving the inputs](#deriving-the-inputs)).

## Experiments

| | Experiment 4 (primary) | Experiment 2 (independent experiment) |
| --- | --- | --- |
| Tissue | Tissue microarray, one 6 mm core per mouse (about 5 mm of tissue at the 15 µm MALDI pitch) | One whole left lateral lobe section per sex |
| Animals | 3 female, 3 male (cores 01/03/05 female, 02/04/06 male) | 1 female, 1 male |
| Ions | 564 detected, 497 after the blank and vessel flags | 373 |
| Mass accuracy | Not recalibrated, ±10 mDa | Recalibrated, ±10 ppm |
| Zones | Cyp2f2/Cyp2e1 FISH registered to MALDI pixels (primary); Leiden zones as a check | Cyp2f2 FISH registered to MALDI pixels (primary); Leiden zones as a check |
| Unit of replication | Mouse | None: one section per sex, so effects are descriptive |
| Analysis notebook | [`Cleland_expt4_fish_zones.ipynb`](../../scripts/core/maldi_msi/notebooks/Cleland_expt4_fish_zones.ipynb), [`Cleland_expt4_leiden_zones.ipynb`](../../scripts/core/maldi_msi/notebooks/Cleland_expt4_leiden_zones.ipynb) | `Cleland_analysis_expt2_recal.ipynb` |

The on-tissue MS/MS identifications (Figure S15D) were acquired on two tissue-microarray cores of Experiment 4; core identity not recorded. See [On-tissue MS/MS (Figure S15D)](#on-tissue-msms-figure-s15d). Both experiments were analysed by the MALDI imaging collaborator; this workflow reproduces those analyses from their outputs and adds the tests below.

Experiment 4 leads the Figure 4E counts because it has the mouse as the unit of replication and because its sexes share one slide. In Experiment 2 every sex comparison is also a comparison between two slides. Figures 4F and 4G show one Experiment 4 core per sex on shared scales (since 19 December 2026; before that, zoomed crops of the Experiment 2 sections); S15B–C show the whole Experiment 2 sections.

## Manuscript

| Reference | Role |
| --- | --- |
| [Figure 4E](../../results/current_panels.md#fig4e) (4H until 1 January 2027) | Producer. Experiment 4 zonation × sex scatter of the 497 unflagged ions; 115 / 57 / 22 / 41 female-pericentral / female-periportal / male-pericentral / male-periportal ions (mouse-level bootstrap 95% intervals 104-126 / 41-78 / 15-34 / 30-62; see [Workflow 42](42_maldi_resampled_contrasts.md)). |
| [Figures 4F](../../results/current_panels.md#fig4f) and [4G](../../results/current_panels.md#fig4g) (4I until 1 January 2027) | Producer (19 December 2026; the ions shown changed on 1 January 2027: PE 38:6, SM 40:1;O2 and CerP 40:1;O2 in 4F, PI 36:2 and PI 34:2 in 4G). Female core 05 and male core 02 of Experiment 4: same-section Cyp2e1/Cyp2f2 RNA FISH, then SM 40:1;O2 and PI 36:2, every scale shared between the sexes. See [Figure 4I](#figure-4i). |
| [Figure S15B–C](../../results/current_panels.md#figs15b) | Producer. Entire Experiment 2 sections: registered Cyp2f2 FISH and ion images, female and male section. S15B: CerP 40:1;O2 (m/z 700.56) and SM 40:1;O2 (771.64). S15C: PI 36:2 (861.55) and PI 40:6 (909.55). |
| [Figure S16A–B](../../results/current_panels.md#figs16a) | Producer (18 December 2026). Experiment 4 zoned without Cyp2f2: zone maps (A), ion effects under both zonings (B). The bile-duct orientation and per-mouse FISH–Leiden agreement are drawn in `maldi_zoning_agreement`, which is in no figure, and saved in `S16A_taurocholate_orientation.csv` and `maldi_zoning_agreement_by_zone.csv`. See [Cyp2f2-free zoning check](#cyp2f2-free-zoning-check). |
| `maldi_whole_section_zones` | Producer, in no figure. Experiment 2 FISH zone assignment and Leiden zones on both sections. |
| Figure S16D | Producer (new panel). Experiment 4 per-mouse log2 PC / PP of the four Figure 4 lipids and the sex × zone interaction test. |
| `maldi_whole_section_ions` | Producer, in no figure. Experiment 2 zonation × sex scatter, 373 ions; reproduces 54 / 50 / 55 / 42. |
| Figure S16C | Producer (new panel). Agreement between the experiments on 283 one-to-one matched, unflagged ions. |
| [Table S26](../../results/current_panels.md#tables26) | Producer. Ion statistics for both experiments, with MS1 candidate annotations, MS/MS status and the cross-experiment match. |
| [Table S26](../../results/current_panels.md#tables26) (MS/MS) | Producer. `msms_identifications_linked.csv`: each fragment with its Experiment 4 ion and matched Experiment 2 ion. |
| Figure S15D | Producer (24 December 2026). On-tissue iPRM-PASEF MS/MS of CerP 40:1;O2, SM 40:1;O2, PI 36:2 and PI 40:6, set from the validation report's own images because no raw export exists. See [On-tissue MS/MS (Figure S15D)](#on-tissue-msms-figure-s15d). The positive-ion panel was dropped on 15 December 2026 because zones cannot be assigned by FISH/IF after positive-mode MALDI-MSI. |

## Statistics

**Experiment 4.** One mean raw intensity per ion, mouse and zone over the tissue pixels. Per sex, zonation is log2 of the mean over mice of the PC means against the PP means, tested by paired t-test across the three mice. Per zone, the sex effect is log2 F / M, tested by Welch t-test. BH across all 564 ions. This is the notebook's analysis and the workflow stops if it differs from the notebook's saved results (log2FC to 1e-4; p-values within 0.05 on the log10 scale, because the notebook averaged float32 intensities and paired tests on three mice amplify that rounding).

The sex × zone interaction is new to this workflow: for each mouse, d = log2 (PC mean / PP mean); the female and male d are compared by a pooled-variance t-test (as for the sorted hepatocytes, S15E), BH across the 497 unflagged ions. With 3 versus 3 the exact relabelling test has 20 labellings and cannot go below p = 0.10, so the t-test is reported; `complete_separation` records whether every female d lies above (or below) every male d.

**Experiment 2.** log2 ratios of the section × zone mean intensities. The notebook reported the mean of 1,000 pixel bootstraps; the exact ratios differ by at most 0.005 and no ion changes category. With one section per sex, the effects describe effect size only.

**Categories (both experiments; the text rule).** Combined zonation = mean of the female and male log2 PC / PP; combined sex = mean of the pericentral and periportal log2 F / M. An ion is sex- and zone-biased if |combined zonation| > 0.05 and |combined sex| > 0.2, and is coloured by the sign of each. Note that the Experiment 4 notebook's own `*_combined` columns pool the per-mouse means instead; this workflow uses the mean of the two effects in both experiments so that the rule is the same. Experiment 4 flagged ions (blank ratio < 3 or vessel score > 0.4, from the notebook) are excluded.

**Matching.** An Experiment 2 ion is matched to the nearest Experiment 4 ion if they differ by < 5 mDa and no other Experiment 4 ion lies within 10 mDa: 297 matches, 283 with an unflagged Experiment 4 ion.

## Results (run of 10 December 2026)

| | Experiment 4, FISH zones | Experiment 4, Leiden zones | Experiment 2, FISH zones |
| --- | --- | --- | --- |
| Ions | 497 | 497 | 373 |
| F-PC / F-PP / M-PC / M-PP | 115 / 57 / 22 / 41 | 108 / 66 / 25 / 41 | 54 / 50 / 55 / 42 |
| Bootstrap 95% interval over mice (Workflow 42) | 104-126 / 41-78 / 15-34 / 30-62 | 95-114 / 47-94 / 15-39 / 38-62 | not resampled (1 mouse per sex) |

Sex × zone interaction in Experiment 4 (FISH zones; Leiden zones in brackets), per-mouse log2 PC / PP:

| Lipid (m/z) | Female mean | Male mean | p |
| --- | --- | --- | --- |
| CerP 40:1;O2 (700.56) | +0.17 | +0.42 | 0.0055 (0.0016) |
| SM 40:1;O2 (771.64) | +0.17 | +0.44 | 0.0038 (0.0020) |
| PI 36:2 (861.55) | +0.25 | −0.34 | 0.0023 (0.00018) |
| PI 40:6 (909.55) | +0.68 | +0.08 | 0.0072 (0.00033) |

Only PI 36:2 changes sign between the sexes; PI 40:6 is zonated in females only, and CerP and SM are pericentral in both sexes, about twice as strongly in males. Lipidome-wide, 224 of 497 ions have an interaction at BH < 0.1. Agreement on matched ions: zonation r = 0.91 in each sex, sex effect r = 0.74–0.75.

## Cyp2f2-free zoning check

Reviewer concern: Cyp2f2 is male-biased, so a FISH-defined boundary may sit differently in the two sexes. Experiment 4 zones are not a Cyp2f2 threshold: each pixel goes to the stronger of Cyp2e1 (pericentral) and Cyp2f2 (periportal), each scaled to its median over all six cores of the slide. The check re-zones every core from the lipid images alone. The notebook's Leiden pass-2 clusters (all ions, Harmony-integrated across cores, resolution 0.2) are oriented by bile-duct proximity: the brightest 0.5, 1 or 2% of taurocholate pixels (m/z 514.28) of each core are bile-duct seeds, and the cluster lying farther from them (AUC of the per-pixel distance, cluster 1 against cluster 2) is pericentral. Clusters 3–5 stay unassigned. No FISH signal enters the zones or their orientation. Inputs: `data/maldi_msi/expt4/pixels.csv.gz` (per pixel: core, coordinates, tissue flag, FISH zone, Leiden cluster and zone, RMS taurocholate), made by `derive_expt4_pixels.py`.

Taurocholate display (S16A, 24 and 25 December 2026): the top row uses the inverted grey scale of Figure 4I, white = 0 and black = each core's 98th percentile, in place of the inferno map it carried before. The limit is recorded per core as `taurocholate_display_max` in the S16A source data (core 01 13,779; core 05 13,058). The distribution is steeply right-skewed — the median tissue pixel sits at 6–14% of its core's 99.5th percentile (core 01 2,979 against 20,907; core 05 1,406 against 22,059), because the brightest taurocholate lies in the bile ducts and vessels that the tissue mask excludes — so on inferno almost every pixel read as near-black and the ducts as a few bright specks. Inverting the ramp puts that same mass of pixels at near-white and leaves the ducts as the only ink. On 24 December the limit was left at the 99.5th percentile, and lowering it was recorded here as tried and rejected for darkening the parenchyma. That judgement was reversed on 25 December, when James read the taurocholate row as "rather weak": at the 98th percentile the duct cores saturate and the portal network reads in all six tiles instead of three, and the parenchyma stays light enough for the ducts to stand out. Gamma and a square-root ramp were tried again on the same day and are still rejected, for the reason recorded before. The limit is display only — the orientation seeds are quantiles of the raw values (MALDI_TAUROCHOLATE_TOP_PERCENT) — so every table and every number of S16A–B, Figure 4H, S16C–D, S15B–C and Table S26 is byte-identical across the change; only `taurocholate_display_max` moves. The alternatives to taurocholate were measured on 25 December and none is better: m/z 514.28 has the highest mean Moran's I of all 564 Experiment 4 ions (0.705) and of all 373 Experiment 2 ions (0.876 female, 0.771 male), the highest vessel score of any ion (0.997), and the largest zonation log2FC that holds in all six cores (−0.75). No pericentral metabolite is available as an alternative: the peak list starts at m/z 239, so glutamine, glutamate and taurine were never acquired.

Results (18 December 2026):

- Cluster 1 is farther from bile ducts in all 18 core × threshold combinations (AUC 0.52–0.77). The resulting zones equal the notebook's stored Leiden zone for every tissue pixel; the workflow stops otherwise.
- Agreement with the FISH zones is lower in every male core: pixel agreement 0.855, 0.870 and 0.833 (κ 0.706, 0.725, 0.653) in the female cores, 0.753, 0.761 and 0.770 (κ 0.517, 0.517, 0.522) in the male cores (Welch p = 0.006 for agreement, 0.014 for κ). Leiden calls 71–74% of male zoned tissue periportal (FISH 47–53%) and 35–45% of female tissue (FISH 40–42%). The male disagreement runs one way: FISH-pericentral pixels that Leiden calls periportal.
- Ion effects (497 unflagged ions, FISH against Leiden): zonation r = 0.963 (female) and 0.978 (male), sex r = 0.976 (pericentral) and 0.997 (periportal). 62 ions change text-rule category, every one by crossing a threshold; none moves between opposite zones or sexes. Figure 4H counts: 108 / 66 / 25 / 41 with Leiden zones.
- The four Figure 4 lipids keep their pattern; their interaction p values are smaller with Leiden zones (table above).

So the sex differences do not depend on Cyp2f2, and the Leiden zones, if anything, place the male boundary further towards the central vein than the FISH does.

## Images

Figure 4I, PI 36:2 row (18 December 2026): the hand-made crops were exported from the ¹³C isotope (m/z 862.55; located on the 862.55 image at r = 0.87 female and 0.97 male, against 0.49 and 0.78 at 861.55). `scripts/core/maldi_msi/export_fig4j_pi362_tiles.py` writes replacement tiles at the MS/MS-confirmed m/z 861.55 for the same fields, with the crops' inverted grey scale reproduced as a look-up from section quantile, to `results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/figure4_artwork/`. Not part of the workflow run, and superseded on 19 December 2026 when 3I–J moved to Experiment 4; kept as the record of the earlier panel.

Figure S15B–C show RMS-normalised intensities from the analysed AnnData (`layers/RMS_intensities`) of the Experiment 2 sections at the 15 µm MALDI pixel, with each section scaled from 0 to its 99.5th percentile so that the zonal pattern is visible in both sexes; abundance differences between the sexes are read from Figure 4H and S16D, not from colour. The FISH row is the Cyp2f2 channel resampled to the MALDI grid with the notebook's Affinder matrix and nearest-neighbour interpolation; scale bars are 500 µm. PI 36:2 is shown at m/z 861.55; the earlier panel and the Experiment 4 notebook's showcase list used the 862.55 ¹³C isotope. Their source data (`FigureS15B_display.csv`, `FigureS15C_display.csv`) give, per section and channel, the pixel column read from `data/maldi_msi/expt2/pixels.csv.gz` and the display limits; `maldi_whole_section_zones_pixels.csv` gives the plotted pixel count per section, method and zone. The per-pixel values stay in the tracked pixel table rather than being copied per panel.

### Figure 4I

One core per sex from Experiment 4: female core 05 and male core 02, the cores closest to their sex's mean per-mouse log2 PC / PP over the four lipids named in Figure 4H (Euclidean distance; female 0.07 for core 05, male 0.11 for core 02 and 0.10 for core 04, whose FISH has a fibre across it). Each tile is the same 400 × 400 MALDI-pixel square (6.0 mm) centred on the core's tissue; scale bars are 500 µm.

- **FISH row.** Cyp2e1 (pericentral) in the dark and Cyp2f2 (periportal) in the light Figure 4 colour of each sex, added on black, resampled at 3.75 µm onto the MALDI square with the notebook's Affinder matrix. Display only: each channel runs from the 90th percentile of its stored per-pixel value in the opposite zone to the 90th percentile in its own zone, over the tissue of both cores, with gamma 0.45, and Cyp2e1 is drawn at 65% brightness so that pericentral reads darker than periportal. The zones of record are the pixel calls used for every statistic. The gamma was 0.7 until 25 December 2026, when James asked for the red FISH to be brighter; it is one constant over both sexes' channels and the end points are still taken over both cores together, so the female and the male tile are brightened by exactly the same transform. The gamma and the per-channel brightness are recorded with the limits in source_data/Figure4I_display.csv.
- **Lipid rows.** RMS-normalised intensities (`layers/RMS_intensities`) in an inverted grey scale, black high, from 0 to the 99.5th percentile over both cores. PI 36:2 is m/z 861.55.
- **Shared scales.** All six cores are on one slide, one MALDI run and one FISH scan, so the sexes share every scale (unlike S15B–C, whose two sections are on different slides). The male bias of SM 40:1;O2 (about 2.5-fold in every core) and of PI 36:2 is therefore visible in the grey level.
- **FISH image of record.** The copy of `Image_20260612_FISH_postMALDI_15.tif` inside `James_Expt4_update.tar` reproduces the stored `fish_Cyp2e1` and `fish_Cyp2f2` of every pixel exactly. The copy in `Expt4_new/FISH_images/` differs (its Cyp2f2 channel is about a third as bright) and does not; `derive_expt4_fig4ij.py` stops unless the FISH it reads reproduces the stored values.
- **Pixel grid.** Rows and columns are (spatial − minimum) / 15 rounded. The notebook floors the same quotient, which leaves empty rows wherever floating point puts a pixel a hair under an integer; rounding removes them without moving any pixel by more than its own width.
- **Core size.** At the 15 µm pitch each core holds about 5 mm of tissue across (6 mm punch).
- **Crop.** Each tile shows the 181 × 193 MALDI-pixel rectangle (2.7 × 2.9 mm) about its core's centroid, which lies wholly inside both cores, at 70.2 × 74.9 pt.

Source data: `Figure4I_display.csv` gives, per core and row, the display limits and the square cut from the core; the pixels are in `data/maldi_msi/expt4/figure4ij_cores.npz`.

### On-tissue MS/MS (Figure S15D)

Checked 24 December 2026 against the collaborator's report itself (`validation_msms/On-tissue iPRM-PASEF MS-MS validation.docx`), by measuring its figure PNGs on their own axes. Working: `misc/maldiwindow_20261224/`.

- **Table S26's mobility windows are the acquisition's.** The four windows match the isolation rectangles drawn in the report's panel C to 0.0002 V·s/cm² (1.3300–1.3500, 1.3998–1.4199, 1.4409–1.4610, 1.4844–1.5045 measured, against 1.330–1.350, 1.400–1.420, 1.441–1.461, 1.485–1.505 as tabulated). Nothing to correct.
- **The precursor apex sits about 0.004 below each window's midpoint, and that is a two-run artefact.** In the heat maps the windows were drawn on, the features are centred in their windows to 0.0008. In the targeted run's own mobilogram (`Cleland_expt4_iprmPASEF_extra_mass.d`, report panel A) the apexes are 1.3354, 1.4053, 1.4486 and 1.4909, i.e. 0.0024–0.0047 lower. Like for like (half-maximum midpoint in both), the targeted run reads 0.0014–0.0032 lower than the run the windows were set on; peak tailing covers the rest, the peaks being right-skewed by 0.0002–0.0016. The Methods state the design: a TIMS-on MS1 survey defined the windows in SCiLS Lab, then the same region was acquired by iPRM-PASEF with a 50 µm offset in x and y. The Experiment 4 imaging run of record is a third acquisition and carries no mobility at all (`20260605_VS_Cleland_Expt4_timsOFF_neg.slx`). The two runs were calibrated separately, weeks apart (James, 24 December 2026), which explains the 0.002–0.005 offset. Table S26 stands.
- **It costs nothing.** The windows are 0.020 wide and the peaks 0.012–0.014 at half maximum, so the quoted windows still pass 89–93% of each precursor's mobility profile (an apex-centred ±0.010 window would pass 91–96%). The identifications rest on the diagnostic fragments.
- **The report's ion images use apex-centred windows,** 1/K₀ 1.3382, 1.4064, 1.4492 and 1.4911 ± 0.010, measured in the targeted run. Display only; not a second isolation window, and not the Table S26 values.
- **The ion images show two tissue-microarray cores and one small square region.** The cores are two TMA cores of Experiment 4; core identity not recorded (James, 24 December 2026; the report says only "Sample 4 from Experiment 4"). Until that day `samples.csv` and Table S30 read this as core 04. The 1.7 mm square is a tissue-free area used for background subtraction.
- **The panel** (`scripts/core/maldi_msi/figure_s15d_msms.py`, 174 × 84 mm) embeds the report's images as pixels; nothing is digitised or redrawn. The images are in [`data/maldi_msi/expt4/msms_report/`](../../data/maldi_msi/expt4/msms_report/README.md). Each is cropped to its plot area, and the ion images to the two cores, which leaves out the square. The mobilograms and spectra are mapped to grey and lose the acquisition software's own labels; peaks that are not in the fragment table keep their trace and have no label. The spectra are the report's fragment-scale ones, so the precursor peak runs off scale; its full-scale spectra are not shown. Lipids, ion forms and fragment m/z are type from `msms_identifications.csv`; the axis values are the report's own ticks. The build stops if a labelled fragment has no peak under it or a label touches another label or a trace. Figure S15 is one page with this panel in its own row under the whole-section images.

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
# Experiment 4: per-pixel table for the Cyp2f2-free check (S16A-B)
python3 -I scripts/core/maldi_msi/derive_expt4_pixels.py <maldi_msi>/Expt4_new/anndatas.zip data/maldi_msi/expt4/pixels.csv.gz scripts/core/maldi_msi
# Experiment 4: the two Figure 4I cores (lipids, zones, Cyp2e1/Cyp2f2 FISH) on one square each; needs the extracted
# AnnData and the FISH image of record from James_Expt4_update.tar (tifffile, scipy); stops unless the FISH reproduces obs
python3 -I scripts/core/maldi_msi/derive_expt4_fig4ij.py expt4_analysed_fish_20260803.h5ad \
  James_Expt4_update/FISH_images/Image_20260612_FISH_postMALDI_15.tif James_Expt4_update/FISH_images/affine_FISH_global.txt \
  data/maldi_msi/expt4/figure4ij_cores.npz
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
- Figure S15D rests on images from a report: no raw file, spectrum export or pixel table exists for that acquisition, and the identity of its two cores is not recorded.
- The raw AnnData/OME-TIFF files still need public deposition (MetaboLights, for which the manuscript gives accession MTBLS14732; FISH images to the BioImage Archive, no accession yet).
