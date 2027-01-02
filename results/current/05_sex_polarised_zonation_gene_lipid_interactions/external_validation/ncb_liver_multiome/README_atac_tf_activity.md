# Transcription-factor activity from CHROMATIN in an independent liver multiome

Produced by `scripts/reports/ncb_atac_tf_activity_validation.R` from the accessibility
contrasts of `scripts/reports/ncb_multiome_atac_sex_contrast.R`.
External data: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,
GEO GSE328206; motifs from JASPAR 2024 CORE vertebrates
(docs/provenance/jaspar_core_vertebrates_import_20261223.csv); sex-specific liver DHS from
Rampersaud, Connerney and Waxman, eLife 2023;12:RP91367.

## Design
80272 consensus peaks tested for male-versus-female accessibility. Peak sets per factor are
defined two ways: by motif (329 JASPAR matrices covering 290 of our 367 scored TFs,
match at >= 80% of score range), and by their eRegulon regions mapped onto the same peaks
(5377 of 8526 regions mapped, 54 TFs). Peak width and GC content explain 1.2% of the
variance in the overall sex statistic, so results are given both raw and after regressing
them out ('adj'); the adjusted figures are the ones to quote.

## The chromatin layer itself is sound
Of the consensus peaks that lift onto a published male-specific liver DHS (1415 peaks),
97.6% are more accessible in their males; of those on a female-specific DHS (952 peaks),
92.0% are more accessible in their females (Wilcoxon p below double precision). Sex-independent DHS sit
between them (median statistic 0.14 against 5.15 and -3.01). The STAT5 motifs, whose
sites are male-enriched in mouse liver, score male here as they should (Stat5a 12.9, Stat5b 12.3).

## Chromatin does NOT reproduce the expression-inferred activities - in anyone's data
Motif arm against our FCG gonadal activities, hepatocytes overall: Spearman rho -0.10
(p = 0.099) across 272 factors; Figure 3 strong layer rho 0.11 (45 factors); Figure 5 network
TFs rho -0.15 (169 factors). The eRegulon-region arm behaves the same way (rho -0.33).

The control settles how to read that. Scored on the SAME nuclei of the SAME animals, their own
RNA-inferred activities and these chromatin activities are uncorrelated (motif rho -0.005,
p = 0.95, 203 factors; eRegulon-region arm rho -0.057). So motif accessibility and regulon
activity inferred from expression are not measuring the same quantity in these data, within one
cohort or across two. The chromatin arm therefore neither supports nor contradicts the inferred
TF layers: it cannot adjudicate them. It is reported as a limit on what accessibility can test,
not as evidence against the layer, whose support comes from the independent-cohort expression
concordance and the eRegulon membership tests in `README_tf_activity_sex_concordance.md`.
Two reasons are visible in the data and neither is fixed by a covariate: a motif match at
80% of score range puts a factor in 7200 peaks on average, most of which it does not bind,
and sex-biased accessible sites are about twice as often male as female, while the factors our
inference calls strongly active are predominantly on the female side.
Per zone and per network, see `atac_vs_inferred_tf_activity.csv`.

## The limit that matters
Their mice are gonadally intact, so every sex contrast here mixes gonadal and chromosomal sex.
In wild-type mice the two coincide, which is what makes the comparison with our gonadal
contrast meaningful; nothing here supports the gonadal attribution, which only the FCG design
separates. De novo motif discovery was not attempted and no motif package was installed:
the scan uses published matrices and base Biostrings only.

## Files
`atac_tf_activity_{motif,eregulon}_{raw,adj}.csv`, `atac_vs_inferred_tf_activity.csv`,
`atac_motif_peak_counts.csv`, `atac_motif_positive_control_stat5.csv`,
`atac_gc_width_variance_explained.csv`, `atac_vs_waxman_sex_dhs.csv`,
`consensus_peak_dhs_class.csv.gz`.
