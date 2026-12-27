# Provenance: Beyene et al. 2020

Citation: Beyene HB, Olshansky G, Smith AAT, Giles C, Huynh K, Cinel M, Mellett NA, Cadby G, Hung J,
Hui J, Beilby J, Watts GF, Shaw JS, Moses EK, Magliano DJ, Meikle PJ. High-coverage plasma lipidomics
reveals novel sex-specific lipidomic fingerprints of age and BMI: Evidence from two large population
cohort studies. PLoS Biol 18(9): e3000870 (2020). Correction: doi:10.1371/journal.pbio.3001049.
DOI: 10.1371/journal.pbio.3000870 (open access, CC BY 4.0)
Article page: https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3000870

Downloaded: 2026-11-22 (curl, generic User-Agent) from
https://journals.plos.org/plosbiology/article/file?type=supplementary&id=10.1371/journal.pbio.3000870.sNNN
Files are untrusted data and were only parsed as data (readxl / read.csv). Individual-level data are not
public (available on request to the AusDiab Study Committee).

| file | supplement | sha256 |
|---|---|---|
| journal.pbio.3000870.s024.xlsx | S5 Table: validation of sex - lipid species association | 33683749a3a22ca5e7d3b52be088d3a17005d96debf2a57d27f0c371c6009a41 |
| journal.pbio.3000870.s025.xlsx | S6 Table: characteristics of women (menopause analysis) | f9241d7e43cd327c4a51dedda97978ddbd9818c4777a201aa03faadb1e8e4532 |
| journal.pbio.3000870.s030.csv | S11 Table: sex association of lipid ratios | 25dc1ec57ed97948cbcdaee513f5aa401793b4f8bff7104c05d1aaf01fc28896 |
| journal.pbio.3000870.s034.xlsx | S15 Table: SwissLipids identifiers | 58df6d360ee2b73a08fd703358b79394b83991377f0d3dc6ad0a573486ac6ed5 |
| journal.pbio.3000870.s035.xlsx | S16 Table: participant characteristics | cbf6650f195f257c51c7a6b2c1dabe16807125ee67cfdc5088806b3a6ee8472b |
| journal.pbio.3000870.s037.xlsx | S1 Data: numerical data underlying figures | 03e5178339cf6c491e25b140d85e87decdfd85b09a74286df888767e18acf8db |

## Used

**AusDiab only, 27 December 2026.** Busselton is no longer used at all, as a species filter or as a
source of effects, and neither is the meta-analysis. The human side of the comparison is now every
species AusDiab measured - the 746 of the S1 Data "Fig 1B-D" sheets plus PC(28:0), which only the S5
Table carries, 747 in all - and the donor count to quote is **10,339**, AusDiab's own. It was 14,546
until that day. The match grew from 270 sum compositions in 21 classes to 305 in 22, the extra class
being TG O-.

- s024 (S5 Table), single sheet "Table S5", header on row 3: col 2 "Lipid species" (563 species measured in
  both AusDiab and Busselton); cols 3-7 AusDiab "Percent difference (men relative to women)", 95% CL, p,
  BH p; cols 8-12 Busselton (same); cols 13-17 meta-analysis; cols 18-19 heterogeneity Q, p. Only the
  AusDiab columns are read, and only for PC(28:0) and as a check; cols 8-19 are not read at all.
  Model (Fig. 1/2 legends): linear regression of log10 lipid on sex adjusted for age, BMI, total
  cholesterol, HDL-C and triglycerides; AusDiab n = 10,339, Busselton n = 4,207. AusDiab columns equal
  the S1 Data "Fig 1B-D" values for the 562 shared names (checked in the script).

  **Two Busselton n, 24 December 2026**, kept here because the archived artwork and the first
  submission rest on it. The sex-versus-lipid model has n = 4,207 (Fig. 1/2 legends),
  but s035 (S16 Table), which is in this folder, counts the *characterised* Busselton participants as
  1,976 men + 2,516 women = 4,492. AusDiab agrees in both (5,110 + 5,229 = 10,339). When both cohorts
  were used the number to quote was **10,339 + 4,207 = 14,546 donors**, not 10,339 + 4,492 = 14,831;
  `FCGL_Fig1.ai` printed 14,831 until James corrected it by hand the same day. Panel 1I stopped being
  hand-made that evening: `scripts/reports/figure_1i_design_schematic.R` draws it, and since
  27 December 2026 it prints AusDiab's 10,339 alone.
- cohort_model_n.csv (written here, not downloaded): the two cohorts' characterised participants and
  the sample of the sex-versus-lipid model, with the supplement or legend each is taken from. Both
  rows are kept, so the superseded 14,546 can still be traced, but only the AusDiab row is read. The
  characterised counts are the S16 Table's own and the schematic checks AusDiab's against s035 on every
  run. Busselton's model n of 4,207 is given only in the Fig. 1 and Fig. 2 legends of the paper and
  cannot be recomputed from any file here.
- s037 (S1 Data), sheet "Fig 6": association of lipid species with menopause in women (post relative to
  pre), adjusted for age, BMI, smoking and diabetes (no clinical-lipid adjustment); HRT users (n = 981)
  and women unsure of status (n = 192) excluded. Cols 3-7 "Women 25-91 years old" (2,253 post / 2,383
  pre); cols 8-12 "Women 40-60 years old" (n = 1,920, per text). 747 rows.
- s037 sheets "Fig 1B", "Fig 1C", "Fig 1D": AusDiab sex effects for all 746 species, with 95% CL, p and
  BH p. These are the sex effects the comparison uses since 27 December 2026; until then they were read
  only as a check on the S5 Table.

Not tabulated in the supplement: per-species sex effects without lipoprotein adjustment (the age + BMI
model is mentioned in Methods only); sex effects restricted to pre-menopausal ages. s025, s030 and s034
were downloaded for reference and are not used (s030 lipid betas are on a different scale). s035 was
reference only until 24 December 2026, when Figure 1I's schematic began checking its characterised
counts.

Used by: /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/scripts/figures/figure_s1.R, section S1L; output
figure_source_data/TableS15b_human_plasma_lipidome_comparison.csv.
