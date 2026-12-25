# Lipids counted more than once, and matched between experiments by name

- **Found:** 2026-12-21.
- **Fixed in:** this branch (Workflows 49 and 50, and the re-run of every
  workflow that reads lipids).
- **Present on `main`:** yes, since the first submission.

## What was wrong

1. **Duplicates.** The curated exports keep one row per lipid *name*. One
   compound can have several names, for example `DG 34:1` as `[M+Na]+` and
   `DG 16:0_18:1` as `[M+NH4]+`, 0.01 min apart. The FCG matrix of 1,254 lipids
   held 185 such or non-lipid rows; it now has 1,069.
2. **Matching.** Lipids were matched between experiments by name. In each
   experiment 11 to 39 lipids shared a name with a different FCG peak, and 75
   to 118 were the same peak under another name.

The facility's peak detection, identification, normalisation and names are
unchanged. The rules are in the plans of
[Workflow 49](../workflow_plans/49_lipid_feature_dedup.md) and
[Workflow 50](../workflow_plans/50_lipid_crosswalk.md).

## Effect

Conclusions that changed:

| Result | Before | After |
| --- | --- | --- |
| *Cyp2d9* knockdown is specific to its own network (Workflow 35) | yes, p = 0.0012 | no, p = 0.061 |
| *Cyp2b9* knockdown is specific to its own network (Workflow 35) | no, p = 0.095 | yes, p = 0.0061 |

Main numbers:

| Result | Before | After |
| --- | --- | --- |
| FCG liver lipids | 1,254 | 1,069 |
| Sparse MOFA network (Figure S14A): nodes, edges | 112, 267 | 98, 231 |
| Figure 3F, *Cyp2d9* ULM | -0.37, p = 0.71 | 0.72, p = 0.47 |
| Figure 3G, *Cyp2c38* ULM | -4.27, p = 3.0e-05 | -3.39, p = 8.3e-04 |
| Figure 3K, male *Cyp2c38* hetKO ULM (matched lipids) | -5.71 (856) | -5.12 (755) |
| Figure 5F, *Mtmr11* ULM (matched lipids) | -6.79, p = 2.5e-11 (345) | -6.65, p = 7.2e-11 (325) |
| *Pnpla3* knockout: lipids at FDR 5%, knockout and sex | 0 and 402 of 934 | 0 and 354 of 811 |
| Western diet: lipids with a sex-by-diet effect, q < 0.05 | 267 of 1,129 | 249 of 966 |
| XX versus XO, correlation with FCG | 0.418 (698) | 0.420 (609) |

The 173 zonation genes of Table S13 are unchanged. MOFA Factor 1 is the same
factor (|r| = 0.9997 with the earlier model). The in vivo *Cyp2c38* knockout
tests stay null.

In Figure 3G the labels PS(16:0_20:3) and PI(38:3) are replaced by
PC(16:0_16:1) and PE(16:0_16:1): in the transfection run those two names belong
to different peaks from the FCG ones. In Figure 3K, SM(18:1;O2/21:0) takes its FCG
name, SM(17:1;O2/22:0).

## Not covered by this fix

- The COSMOS/MOON panels (Figure S14B, Figure S15A, Table S17) still show the
  fits on the 1,254-lipid model. A refit on the deduplicated model is in
  [factor1_current](../../results/causal_modelling/factor1_current/README.md): the
  Rxra-Pld1-PA route remains with two of its three PA lipids, the *Pla2g4a*-LPC
  branch does not, and the network is much smaller.
- Workflow 41 (internal-standard renormalisation) reads the curated exports,
  not the deduplicated tables, and has not been re-run.
- The `bubbles_DBC` exports of Workflow 03 use an older table of fold changes.
  They are not manuscript panels.
