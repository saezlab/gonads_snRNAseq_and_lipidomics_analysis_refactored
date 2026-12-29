# Workflow 52 - protein versus RNA sex bias on the lipid-enzyme panel, on one universe

## The claim under test

The Results of the enzyme section, and the Discussion, state that the gonadal
sex bias on the lipid-metabolic enzyme panel is carried more clearly by protein
than by RNA: an enrichment among sex-biased proteins, none among sex-biased
transcripts. James has asked for this as a main-figure panel (Figure 3), so it
needs a committed source and a defence against the obvious objection.

## Why it could be an artefact

The two odds ratios were first computed on different gene universes. The
fractionated TMT run detects 6,724 proteins; the hepatocyte transcriptome fit
carries 13,827 genes through `filterByExpr`. Lipid-metabolic enzymes are
abundant, so they are over-represented among *detected* proteins before sex
bias enters at all. A contrast built that way would be detection, not biology.

## The decisive test

Recompute the **RNA** enrichment restricted to the genes detected in the
proteome, so both arms share one universe, one panel definition and one calling
rule (BH FDR < 0.05, as `EP_FDR` in Workflow 26).

- If the RNA odds ratio stays near 1 on the matched subset, the contrast is
  real and earns a main panel.
- If it climbs, the effect was detection and the claim must come out of both
  the Results and the Discussion.

Decided by `decision_rule.csv`: an RNA odds ratio above 1.4 with p < 0.05 on the
shared universe is called a detection artefact.

## Controls and adjustments

1. **Control first.** The published RNA odds ratio must reproduce from its own
   committed background (`enzyme_sex_bias_by_group_background.csv`, conditional
   MLE 1.0122). The run stops if it does not, because nothing downstream would
   mean anything.
2. **Abundance.** Panel enzymes are abundant proteins, so each arm is also
   reported as a Mantel-Haenszel common odds ratio across ten deciles of the
   TMT `AveExpr` - the same strata on both arms, so the adjustment is shared.
3. **Arm as a factor.** A stacked logistic fit, `hit ~ in_panel * arm`, gives
   the ratio of the two odds ratios with a p value, so the protein-versus-RNA
   difference is tested rather than eyeballed from two separate tests.
4. **Gene level.** All 61 panel enzymes present in both arms, with both t
   statistics, both FDRs and whether the two arms agree in sign.

## Two asymmetries that are reported, not removed

Recorded in `confounds.csv`, and a panel legend should carry them.

- **Contrast.** The RNA arm is gonadal sex in the FCG cross, where gonads are
  decoupled from sex chromosomes. The protein arm is intact WT male versus
  intact WT female, so gonadal and chromosomal sex are confounded there. A
  protein-side enrichment is sex bias; it is not gonadal sex bias specifically.
- **Compartment.** The RNA arm is hepatocyte pseudobulk; the protein arm is
  whole liver, so non-parenchymal cells contribute to the protein arm only.

Two further differences run *against* the claim rather than for it, and so need
no defence: the RNA arm has 43 samples to the protein arm's 12, and the RNA arm
calls a larger share of its universe (33.1 % against 24.1 % on the shared
universe), so the protein enrichment is not a global sensitivity difference.

## Result, 29 December 2026

| Arm | Universe | Panel calls | Background calls | OR (conditional MLE) | p |
| --- | --- | --- | --- | --- | --- |
| RNA | 13,827 filterByExpr | 26/89 | 3,979/13,738 | 1.012 | 1.00 |
| Protein | 6,724 detected | 31/61 | 1,613/6,663 | 3.234 | 7.9e-06 |
| **RNA** | **6,306 shared** | **23/61** | **2,070/6,245** | **1.221** | **0.49** |
| **Protein** | **6,306 shared** | **31/61** | **1,507/6,245** | **3.248** | **7.5e-06** |
| RNA | shared, abundance-matched | 23/61 | 2,070/6,245 | 1.064 | 0.92 |
| Protein | shared, abundance-matched | 31/61 | 1,507/6,245 | 2.518 | 4.2e-04 |

Ratio of the two odds ratios on the shared universe, from the interaction:
2.661 (95 % CI 1.29-5.50, p = 0.0082).

**Verdict: real, not detection.** On one universe and one panel the RNA odds
ratio stays at 1.22 (p = 0.49) and falls to 1.06 once protein abundance is held
fixed, while the protein odds ratio is 3.25 (p = 7.5e-06) and 2.52 after the
same adjustment. The published figures of 1.05 and 1.67 are both superseded:
1.05 does not match the committed RNA background either (which gives 1.012,
p = 1.00), and 1.67 understates the protein arm.

Of the 31 panel enzymes called by protein, 23 move the same way as their
transcript. Gene for gene the two arms do not differ significantly over the 61
shared enzymes (McNemar p = 0.22); the enrichment contrast comes from the
background, which protein separates the panel from and RNA does not.
