# External validation of sex-biased zonation in an independent young mouse liver multiome

Produced by `scripts/reports/ncb_young_multiome_crossval.R` on 21 December 2026.

## Source

Sarker et al. 2026, *Nature Cell Biology*, doi:10.1038/s41556-026-02138-w (CC BY 4.0);
GEO GSE328206. **Young animals only** — the eight 3-month multiome samples
(GSM9674958–65, four female and four male), which match our 12-week FCG cohorts.
The ageing arm of that paper is deliberately out of scope (James, 21 December:
"leave the ageing out, let's focus on up to 12 weeks of age"). Checksums of the
downloaded h5 files are in `data/external/ncb_liver_multiome/geo_young_h5_sha256.txt`;
provenance in `docs/provenance/ncb_liver_multiome_import_20261221.csv`.

## What was done

Hepatocyte nuclei were re-called from the raw matrices, zoned with this repository's
own zonation workflow (the tracked marker panel, UCell per pole, `zonation_score =
PC_z − PP_z`), and pseudobulked per sample and zone — 16 profiles, 8 per zone, with
3,800–6,200 nuclei per sample per zone. Sex contrasts were fitted overall and within
each zone, then compared against our FCG zonation t-statistics in
`TableS10_zonation_all_gene_t_statistics.csv`.

## Result

| Comparison | genes | ρ (all) | our strong genes | agree in direction | p | their significant genes | agree |
|---|---|---|---|---|---|---|---|
| Hepatocytes, both zones | 13,644 | 0.458 | 993 | **92.1%** | 6.0 × 10⁻¹⁸² | 1,741 | 86.2% (ρ 0.76) |
| Pericentral | 13,797 | 0.447 | 1,033 | **91.0%** | 6.0 × 10⁻¹⁷⁷ | 93 | 100% (ρ 0.80) |
| Periportal | 13,357 | 0.443 | 787 | **92.5%** | 1.5 × 10⁻¹⁴⁷ | 140 | 98.6% (ρ 0.82) |

The sex-biased zonation signature reproduces in an independent cohort, independent
laboratory and independent assay (multiome rather than sci-RNA-seq), in both zones.

## The limit that matters

**Their mice are gonadally intact.** A wild-type male-versus-female comparison
confounds gonadal and chromosomal sex, which is the distinction this paper exists to
draw. These data therefore corroborate **that the sex-biased zonation pattern is real
and reproducible**; they say nothing about whether it is gonadally or chromosomally
driven, and must not be cited as support for the gonadal attribution. The same caveat
applies to the Figure 3 TF-layer validation in
`03_gonadal_sex_biased_regulatory_circuitry/external_validation/ncb_liver_multiome/`.
