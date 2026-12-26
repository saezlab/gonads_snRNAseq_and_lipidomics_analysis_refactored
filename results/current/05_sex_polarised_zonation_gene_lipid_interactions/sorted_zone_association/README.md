# Inferred versus measured lipid zone in sorted hepatocytes (reviewer letter)

> **Re-run on 25 December 2026; the two copies of this result now agree.** The
> tables here had been left at their 22 December run and were never redone after
> the BMP-into-PG repair of 24 December
> ([docs/corrections/2026-12-24_bmp_merged_into_pg.md](../../../../docs/corrections/2026-12-24_bmp_merged_into_pg.md)),
> so they disagreed with the Workflow 19 copy that Figure S22D draws,
> `results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS22D_inferred_zone_*.csv`.
> Re-running `tier4_inferred_vs_sorted_zone_association.py` unchanged reproduces
> every deterministic quantity of the Figure S22D copy:
>
> | | 22 Dec (superseded) | now, and Figure S22D |
> | --- | --- | --- |
> | sorted lipidome | 764 lipids | **774** |
> | partner lipids matched, of 520 | 287 | **292** |
> | edges | 650 | **671** |
> | genes agreeing, of 107 | 38 (35.5%) | **37 (34.58%)** |
> | by gene class | TPC 18/52, TPP 12/28, OPC 2/10, OPP 6/17 | **TPP 11/28**, the other three unchanged |
>
> The permutation p-values still differ between the two copies because the two
> scripts draw their own permutations: the primary gene-level p is 0.328 here and
> 0.371 in the Figure S22D summary, and the edge-level p is 0.146 against 0.150.
> Neither is significant and the verdict is the same.
>
> **The audit lead that this folder came from a second deduplication
> implementation is wrong.** `scripts/core/sorted_hepatocytes/sorted_lipidomics_clean.py`
> was a second implementation until 22 December 2026; since then its steps 3, 4
> and 7 read the Workflow 49 feature ledger
> (`data/metabolomics/sorted_hepatocytes_exp1_20261106/sorted_hepatocytes_exp1_20261106_feature_ledger.csv`) and the
> Workflow 50 crosswalk, exactly as Figure S22D does. The disagreement was one of
> vintage, not of method: the files were two days old. Nothing needs retiring; the
> folder does need re-running whenever the Workflow 49 ledger moves, and the
> numbers above are the check that it has been.
>
> Nothing downstream reads this folder: it appears in no entry of
> `docs/manuscript_index.json`, in no row of `results/current_panels.md` and in
> no supplementary table, and no manuscript or letter sentence quotes it.

Does the zone inferred for a lipid from its Figure 6C partner genes match the
zone measured in magnetically sorted pericentral/periportal hepatocytes? It does
not. 34.6% of the 107 sex-polarised zonation genes with matched partner lipids
have most partners enriched in the gene's own zone, against 40.3% expected by
chance (permutation p = 0.328; `tier4_summary.csv`, first row). Figure S22D's
copy of the same comparison reads 34.58% against 40.18% at p = 0.371. Before the
25 December re-run these tables read 35.5% against 40.1% at p = 0.47.

Produced by `scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py`
(ported on 12 December 2026 from the local backlog `sorted_hepatocytes/`, where it
read the facility tar), run from the repository root as

```sh
python3 -I scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py \
  data/metabolomics/sorted_hepatocytes_exp1_20261106/raw . OUTPUT_DIRECTORY
```

on the tracked curated tables and the tracked Tables S27/S28 (old file names
TableS13/TableS14). The outputs are those of the 25 December 2026 rerun on
the deduplicated lipids as the Workflow 49 ledger has stood since the 24 December
BMP-into-PG repair (the 8 December run gave 41.1% of 112 genes, p = 0.93). Seed 20261205, 10,000 permutations.
