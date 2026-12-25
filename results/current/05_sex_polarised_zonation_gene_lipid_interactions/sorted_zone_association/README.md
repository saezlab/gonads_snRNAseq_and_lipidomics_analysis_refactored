# Inferred versus measured lipid zone in sorted hepatocytes (reviewer letter)

> **Superseded, 25 December 2026. Do not quote a number from this folder.** The
> result of record is the Workflow 19 copy that Figure S22D draws,
> `results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS22D_inferred_zone_*.csv`,
> written on 24 December 2026. The tables here are from the 22 December run and
> were never redone after the BMP-into-PG repair of 24 December
> ([docs/corrections/2026-12-24_bmp_merged_into_pg.md](../../../../docs/corrections/2026-12-24_bmp_merged_into_pg.md)),
> so two copies of one result disagree. Counted directly on both sets of files:
>
> | | this folder (22 Dec) | Figure S22D (24 Dec) |
> | --- | --- | --- |
> | sorted lipidome | 764 lipids | **774** |
> | partner lipids matched, of 520 | 287 | **292** |
> | edges | 650 | **671** |
> | genes agreeing, of 107 | 38 (35.5%) | **37 (34.58%)** |
> | permutation p | 0.471 | **0.371** |
> | by gene class | TPC 18/52, TPP 12/28, OPC 2/10, OPP 6/17 | **TPP 11/28**, the other three unchanged |
>
> **Root cause.** This folder is written by
> `scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py`
> over `scripts/core/sorted_hepatocytes/sorted_lipidomics_clean.py`, a **second,
> independent deduplication implementation**, derived on 5 December 2026 by
> diffing the raw FCG export against the 1,254-lipid matrix. It is not
> `scripts/core/lipid_feature_dedup.py` (Workflow 49), so it never received the
> 24 December `ISOMERIC_CLASS_PAIRS = ({"BMP", "PG"},)` and `ANCHOR_TOL_MIN`
> fix, and it will not receive the next one either. Figure S22D reads the
> canonical Workflow 49 table,
> `data/lipidomics/sorted_hepatocytes_exp1_20261106/` (807 features), through the
> Workflow 50 crosswalk.
>
> Nothing reads this folder: it appears in no entry of
> `docs/manuscript_index.json`, in no row of `results/current_panels.md` and in
> no supplementary table, and no manuscript or letter sentence quotes it. It
> stays on disk because `docs/provenance/result_layout_20261120.csv` records its
> bytes and `verify_repository_organization.py` requires them.
>
> **The second deduplication implementation is the thing to retire**, and that is
> James's call rather than a maintenance step. The two honest options are to
> repoint `tier4_inferred_vs_sorted_zone_association.py` at the canonical
> Workflow 49 table and delete `sorted_lipidomics_clean.py`, or to retire the
> Python check altogether now that `scripts/reports/cohort_panels_sorted_inferred.R`
> has replaced it for the figure.

Does the zone inferred for a lipid from its Figure 5C partner genes match the
zone measured in magnetically sorted pericentral/periportal hepatocytes? It does
not, in either copy. In the result of record, 34.58% of the 107 sex-polarised
zonation genes with matched partner lipids have most partners enriched in the
gene's own zone, against 40.18% expected by chance (permutation p = 0.371). The
superseded numbers below are 35.5% against 40.1%, p = 0.47 (`tier4_summary.csv`,
first row).

Produced by `scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py`
(ported on 12 December 2026 from the local backlog `sorted_hepatocytes/`, where it
read the facility tar), run from the repository root as

```sh
python3 -I scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py \
  data/metabolomics/spatial_sorting/20261106_Lipidomics_Hepatocytes_Exp1 . OUTPUT_DIRECTORY
```

on the tracked curated tables and the tracked Tables S27/S28 (old file names
TableS13/TableS14). The outputs are those of the 22 December 2026 rerun on
the deduplicated lipids (the 8 December run gave 41.1% of 112 genes, p = 0.93). Seed 20261205, 10,000 permutations.
