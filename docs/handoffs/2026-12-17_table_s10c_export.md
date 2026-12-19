# Table S10c exported, and the supplementary-table map corrected

**Date:** 17 December 2026
**Branch:** `james/first-submission-style`
**Previous handoff:** [2026-12-17_figure3l_to_s14f.md](2026-12-17_figure3l_to_s14f.md) (`34f2e4b`)

## Why

The audit found that the manuscript cites **Table S10c** twice — at the Figure 5G/5H
result and in the Methods — for the hormone-replacement zonation statistics, but no
file carried that number. The analysis existed and was tracked; only its published
identity was missing. James asked for it to be fixed.

## What changed

**Table S10c now exists.** Workflow 33's per-gene zonation contrast table is written
under its published name:

`results/current/05_sex_polarised_zonation_gene_lipid_interactions/hormone_zonation/tables/TableS10c_hormone_replacement_zonation.csv`

It is the same file as before, renamed, not a new fit: 99,043 rows, one per gene per
contrast — 14,149 genes across the seven zonation contrasts (`zon_sham_sex`,
`zon_m_gdx`, `zon_f_gdx`, `zon_m_testo`, `zon_m_e2`, `zon_f_testo`, `zon_f_e2`) with
`logFC`, `t` and `adj.P.Val`. Workflow 33 writes it under the new name from now on;
every record that pointed at `zonation_contrast_statistics.csv` was updated.

Table S10 therefore now has three parts, matching the a/b/c pattern of Table S3:
(a) hepatocyte genes, (b) lipids, both from Workflow 19; (c) zonation, from Workflow 33.

## Two other corrections to `docs/SUPPLEMENTARY_TABLE_FILES.md`

Both were found by the same audit and are bookkeeping errors in that map, not in the data:

- **Table S26** was listed as `data/maldi_msi/README.md`, i.e. "no export". The real
  exports exist and are tracked: `TableS26_expt2_ion_statistics.csv`,
  `TableS26_expt4_ion_statistics.csv` and `msms_identifications_linked.csv`. The row
  now lists them, and its description now covers the on-tissue MS/MS identifications,
  which the Methods cite Table S26 for.
- **Table S32** had no row at all, although its export is tracked. Added, pointing at
  `TableS32_gh_stat5_public_reanalysis.csv` from Workflow 25.

## Checks run

- `build_workflow_documentation.py --check-shared` → exit 0
- both documentation tests → exit 0
- `verify_repository_organization.py` → 0 byte mismatches
- `30_table_s30.py` rerun and diffed: the only change is the new filename in the
  Figure 5G/5H source lists; 155 panel rows and 32 table rows as before

## Still open in the manuscript

The Table S10 legend declares no sub-parts, so a reader is never told what a, b and c
are. A tracked suggestion lettering the legend is going into the Doc with the rest of
the audit batch.
