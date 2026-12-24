# Transcription-factor activity by sex, ours against an independent cohort's own re-analysis

Produced by `scripts/reports/ncb_tf_activity_sex_concordance.R`.
External cohort: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,
GEO GSE328206, the eight 3-month multiome libraries. Their hepatocytes were re-called, zoned
with our workflow and contrasted male versus female by
`scripts/reports/ncb_young_multiome_crossval.R`; the sex-by-zone interaction is fitted here on
the same pseudobulk, with mouse as a blocking factor, the same way round as our
`testes_effect_zonation`.

## What is compared
The same inference, unchanged, on both sides: decoupleR ULM over the regulon prior of the
manuscript (CollecTRI with the curated ESR1 and AR target sets), minsize 20, 367 TFs scored
in our data and 270 of them also scorable in theirs.
Ours is testes minus ovaries, theirs is male minus female; positive means more active in males
on both sides (`sign_convention_check.csv`).

## Directional agreement
Figure 3 hepatocyte TF layer: Spearman rho 0.55 (p = 3.7e-23, 270 TFs); of the 40 factors we
call strongly active, 39 (98%) move the same way in their cohort (binomial p = 7.5e-11).
Figure 5, zone-matched: pericentral rho 0.54 (p = 6.9e-22), 37 of 38 strong factors agree;
periportal rho 0.56 (p = 8.3e-24), 45 of 47 agree.
Restricted to the TF nodes of the four sex-and-zone networks: rho 0.54 (p = 2.3e-14, 174 TFs).
The sex-by-zone interaction, which is the harder test, is weaker but in the same
direction: rho 0.32 (p = 7e-08), 25 of 31 strong factors agree (binomial p = 0.00088).

## eRegulon membership, the Figure 3 test extended to the zonal layers
Independent of the above: do the TFs in our networks carry a hepatocyte eRegulon defined from
paired snRNA and snATAC (their Supplementary Table 5), against the background of the TFs we
score, adjusted for regulon size?
Figure 3 strong layer: 14 of 51 (27%) versus 13% of the rest, Fisher OR 2.60, p = 0.0097;
  size-adjusted p = 0.018, size-matched permutation p = 0.0022.
Figure 5 networks (union, 221 TF nodes): 41 with an eRegulon (19% versus 9%),
  Fisher OR 2.33, p = 0.011; size-adjusted p = 0.045; permutation p = 0.0001.
Target-set agreement for the 41 network TFs with an eRegulon: 129 shared targets against
  36.0 expected; 13 significant at FDR < 0.05.

## The limit that matters
Their mice are gonadally intact, so their male-versus-female contrast mixes gonadal and
chromosomal sex; in wild-type mice the two coincide, which is what makes the comparison
meaningful at all. Agreement corroborates the TF-activity inference and nothing about the
gonadal attribution, which only the FCG design separates. Both sides also use the same
regulon prior, so this tests reproducibility of the inference across cohorts and platforms,
not independence from the prior; that is what the eRegulon test above and the chromatin arm
in `README_atac_tf_activity.md` are for.

## Files
`tf_activity_sex_concordance.csv`, `tf_activity_sex_per_tf.csv`, `sign_convention_check.csv`,
`figure5_tf_layer_vs_ncb_eregulons.csv`, `figure5_shared_tf_target_overlap.csv`.
