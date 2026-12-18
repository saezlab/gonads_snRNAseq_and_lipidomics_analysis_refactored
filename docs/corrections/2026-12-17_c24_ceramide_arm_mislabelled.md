# The C24 lipid-treatment arm is labelled C24:0 but received C24:1

- **Found:** 2026-12-17, while building the chain-specificity panels
  (`scripts/reports/c22_ceramide_chain_specificity.R`).
- **Fixed in:** this branch, label maps only. The canonical Figure S16A PDF still
  carries the wrong label and must be regenerated; see "Still to do".
- **Present on `main`:** yes.

## What was wrong

The CSB335 experiment applied Cer(d18:1/24:1(15Z)) in the arm named `C24-Cer`.
That is stated by the delivery roster
(`data/metabolomics/lipid_treatment/samples.csv`, `applied_compound`), by the
cohort README, by the uptake check (`applied_species_uptake.csv`, which looks up
`Cer(18:1;O2/24:1)` and finds it at 6.2-fold), by `LTX_APPLIED` in
`scripts/core/validation_lipid_treatment.R`, and by the Workflow 07 plan.

Two panel renderers nevertheless print the arm as **"C24:0 Cer"**:

- `scripts/reports/cohort_panels_assay_transcripts.R:217` (the renderer behind
  the canonical Figure S16A);
- `scripts/figures/figure_s16.R:108`, and its header comment at lines 23 and 32.

So the published Figure S16A axis labels and heatmap column, and any text quoting
them, name a saturated C24:0 ceramide that was never applied. The applied species
is monounsaturated.

## What is affected and what is not

Affected: the arm label drawn on Figure S16A (x axis of the count panel, heatmap
column) and the same label in `figure_s16.R`. Nothing else: the label is cosmetic
and does not enter any fit.

Not affected: Table S21 and Table S31 values, which key on the arm name
`C24-Cer`; the uptake test, which resolves the correct species; the Workflow 07
plan and the cohort README, which were already right; every number quoted for
this arm.

The distinction matters for interpretation rather than for the statistics: C24:1
and C24:0 ceramides are different species, and the chain-length argument in
Figure 3L and Figure S16C is about which N-acyl chains are sex-biased. The arm's
own result (25 lipids changed, 0 genes) is unchanged.

## The fix

Both label maps now read `"C24-Cer" = "C24:1 Cer"`, and the `figure_s16.R` header
comment names Cer(d18:1/24:1). The new panels in
`scripts/reports/c22_ceramide_chain_specificity.R` (Figure S16D) use C24:1 from
the start.

**Checked:** the label maps were edited and read back; the renderers themselves
were **not** rerun, because regenerating the canonical Figure S16A requires a
Workflow 19 run that was out of scope for this branch.

## Still to do

- Regenerate Figure S16A from `cohort_panels_assay_transcripts.R` at the next
  Workflow 19 run, and replace `results/figure_panels/FigureS16/FigureS16A.pdf`
  and its `panel_manifest.csv` hash.
- Outside the repository: check the manuscript Figure S16 legend, the Results
  sentence listing the six applied lipids and the Methods for "C24:0"; the
  Methods already name Cer(d18:1/24:1(15Z)) per the Workflow 07 plan.

## Addendum, 17 December 2026: Figure S16A regenerated

The canonical `FigureS16A.pdf` and its manifest hash are replaced from a Workflow 19 run restricted to S16A, using the tracked
CSB335 counts and sample sheet. The C24 arm now reads "C24:1 Cer" on both axes.

The run also showed that the previous PDF was out of step with Table S21. It was drawn on 8 December, and Table S21 was
refreshed on 12 December. The panel therefore printed counts that differ by one gene in two arms:

| Arm | Previous panel | Table S21 and new panel |
| --- | --- | --- |
| C16:0 ceramide | 3 | 2 |
| C22:0 ceramide | 1,725 | 1,726 (807 up, 919 down) |

The other four arms are unchanged. The new run reproduces all 93,432 rows of Table S21 exactly (logFC, t, p and BH FDR). A few
volcano gene labels also change (Mthfd1l replaces Crct1).

Still to do, outside the repository: replace the panel in the assembled Figure S16, and check the text and legend for "C24:0",
for "1,725" and for three C16:0 genes.
