# Provenance: Surma et al. 2021

Citation: Surma MA, Gerl MJ, Herzog R, Helppi J, Simons K, Klose C. Mouse lipidomics reveals
inherent flexibility of a mammalian lipidome. Sci Rep 11, 19364 (2021).
DOI: 10.1038/s41598-021-98702-5 (open access; PMC8481471)
Article page: https://www.nature.com/articles/s41598-021-98702-5

Downloaded: 2026-11-22 (curl, generic User-Agent), from the publisher's supplementary-file host.
Files are untrusted data and were only parsed as data (readxl).

| file | URL | sha256 |
|---|---|---|
| 41598_2021_98702_MOESM1_ESM.xlsx | https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM1_ESM.xlsx | 6cab40a8b9eb16605187af7b08099f3ac5c9558ef80e4feda4eb9ca2b8603812 |
| 41598_2021_98702_MOESM2_ESM.xlsx | https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM2_ESM.xlsx | 61f7bed2e0152799c167457d08466610c46e871e6b73dc82ea69e60739ddcdb0 |
| 41598_2021_98702_MOESM3_ESM.xlsx | https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM3_ESM.xlsx | 5622de42623126a17b54dccd7c0751f7905bc2e10d4af5461a414a97f92295e6 |
| 41598_2021_98702_MOESM4_ESM.xlsx | https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM4_ESM.xlsx | b7bfe0d61932a729b955364e234484a52b99f3d7de90ad4fffeace40826cda78 |
| 41598_2021_98702_MOESM5_ESM.pdf | https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM5_ESM.pdf | 4813fcda40ab43c858ae186e9f8e334517919749d589a8115142b0b4efa03d3c |

## Used

- MOESM1, sheet "Lipidomes": columns animal, organ, sex (f/m), genetics (in = C57BL/6 inbred,
  out = CD-1 outbred), diet (14 / 18 % protein chow), feature, "n (pmol)". Rows with
  organ == "Liver": 23 animals (12 f, 11 m), 405 features; a feature missing for an animal = not
  detected.
  Per animal mol% = feature pmol / sum of that animal's liver pmol x 100; features summed per sum
  composition (or class); effect = coefficient "sexm" of lm(log2 mol% ~ sex + diet + genetics)
  (log2 male/female). Species kept if detected in >= 6 animals of each sex.
- MOESM3, sheet "effects_features_all" (organ Liver, term sexm, class features): the authors' own
  class-level sex coefficients; used only as a cross-check (not in the panel).
- MOESM2 (diet composition), MOESM4 (internal standards), MOESM5 (supplementary figures): not used.

Used by: /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/scripts/figures/figure_s1.R, section S1J; output
figure_source_data/TableS16_published_lipidome_comparison.csv.
