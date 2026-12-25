# Table S18 sheet b refreshed to its own source, 25 December 2026

The same fault as [Table S29 two days earlier](table_s29_refresh_20261223.md), in a
table that had already been exported for submission.

`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS9_global_knockdown_ULM.csv`
(file name S9, manuscript number S18, sheet `S18b`) is a copy of the Workflow 07
result
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/global_network_validation_scores.csv`,
which `scripts/core/engines/07_validation_experiments_legacy.R:278` writes. Nothing
in the repository writes the copy; it is a hand-promoted snapshot, "Shipped in Git"
in the dependency table.

The source was re-run on the deduplicated panel at `5ba65bd` on 22 December 2026.
The copy was not: it was last written at `e64194c4` on 20 December 23:18, before
Workflow 49 existed. At the two commits where both files exist before the
deduplication they agree to fourteen significant digits, so the copy is the same
export of the same object and nothing but the re-run separates them.

## Why this is not an export-pipeline bug

`fcgl_paper/misc/supp_tables_export_20261225/export_supp_tables.py` copies each
tracked file byte for byte and asserts the hash. Re-checked here against this
checkout: of the 71 rows of `export_manifest.csv`, every byte-for-byte row still
matches its tracked source except the two Table S30 rows, which changed after the
12:27 export. **The exporter copied exactly what the repository held. The
repository held a stale file.** A guard that only re-exported this workbook would
have shipped the same numbers again.

The audit note that prompted this read `docs/SUPPLEMENTARY_TABLE_FILES.md:32`'s
"⚠ old number" as a staleness warning that was overridden. It is not: that mark
means the *file name* carries the earlier supplement numbering, as the document's
own preamble says and as the identical marks on `TableS3_FCG_sciRNAseq_as_run.csv`
(Table S6) and `TableS4_GDX_sciRNAseq.csv` (Table S11) show. Nothing in the
repository flagged this file as stale before today.

## What was done

The source was copied over the shipped copy. Headers unchanged
(`statistic,source,condition,score,p_value`).

| | before | after |
| --- | --- | --- |
| sha256 | `ecf83c14a0dba2f7126c5d964b0bf8619eb9941c9b5448cc5515c1e67fc174f9` | `f55ebaa64d3dc6da437e5528a9efbc9eb5fcaebd5f4bb2df2904b65fefe31e16` |
| bytes | 208,588 | 231,291 |
| rows | 3,845 | 3,830 |

## What moved

Measured directly on the two files, joined on (`source`, `condition`):

- 3,800 (source, condition) pairs are in both; 45 only in the old file (nine genes:
  Abhd12b, Alg12, Ctdnep1, Dgkh, Inpp5e, Pi4k2b, Pld1, Ppard, Rdh11) and 30 only in
  the new (six genes: Dgka, Mblac2, Pigw, Prkab2, Serinc1, Slc27a2) — the network
  went from 769 to 766 genes with the deduplication;
- **all 3,800 shared scores differ**;
- 376 change sign; 689 cross p = 0.05; nominally significant rows **2,121 to 1,960**;
- largest move `ulm / St8sia1 / cyp2d9`, −0.167 to +2.249 (Δ 2.416);
- the three on-target global rows, old → new:

  | arm | before | after |
  | --- | --- | --- |
  | Cyp2d9 | **−0.4605** (p 0.645) | **+0.5145** (p 0.607) — sign flip |
  | Cyp2b9 | −2.4311 (p 0.0153) | −3.1176 (p 0.00192) |
  | Cyp2c38 | −4.0001 (p 7.05e−5) | −3.1259 (p 0.00187) |

No sentence of the manuscript or the response letter quotes a value from this file.
The letter's Cyp2c38 (−5.07, −3.39), Cyp2b9 (−3.16, −3.46), Cyp2d9 (+0.719),
Sult3a1 (−4.10) and Esco2 (+3.16) are the **matched-lipid** convention of Table S19
and are current. Figure 5F's Mtmr11 −6.65 is the whole-matrix convention and comes
from Table S29's file, which was refreshed on 23 December. The new Cyp2b9 and
Cyp2c38 values here are the ones Workflow 35's
`results/revision_controls/task01_knockdown_cross_scoring/all_statistics.csv`
already reports against the "global (766-gene Figure 3 network)".

Workflow 19's siRNA cohort (`scripts/reports/cohort_panels_sirna.R:359`) reads this
file, but only as a roster: `sirna_efficiency_table()` asserts that its `condition`
values are exactly the April on-target set and takes no value from it. Both files
carry the same five conditions (cyp2b9, cyp2c38, cyp2d9, mtmr11, sult3a1), checked,
so Table S19 is unaffected.

## Ledger entry

`docs/provenance/result_layout_20261120.csv` line 288: `role` `verified replay
addition` to `refreshed from its Workflow 07 source (2026-12-25)`, `bytes` 208,588
to 231,291, `sha256` to `f55ebaa6...`. `prior_sha256` is **left at
`ecf83c14...`**, the frozen record of the bytes at the prior path, as for Table S29.
`docs/provenance/current_release_artifacts.csv` carries no row for this file.

## The export

The workbook was rebuilt after the refresh. The copy is now byte-identical to the
Workflow 07 result that sheet `S18a` already carried, so shipping both would put the
same 3,830 rows in a workbook twice. `export_supp_tables.py` now skips it for Table
S18 as well as for Table S19, and `TableS18.xlsx` has two sheets:

| sheet | source |
| --- | --- |
| `S18a` | `in_vitro_validation/global_network_validation_scores.csv`, 3,830 rows |
| `S18b` | `in_vitro_validation/fig3fg_matched/Fig3FG_matched_ULM.csv`, 2 rows (was `S18c`) |

The two have genuinely distinct analysis backgrounds — whole-matrix and
matched-lipid — which is what `results/current_panels.md` means by "distinct
analysis backgrounds". **James must re-upload `TableS18.xlsx`: its sheet names have
changed as well as its numbers.**

## The guard

`tests/test_supplementary_table_copies.py` fails whenever a supplementary-table file
that is a copy of a workflow result stops matching that result. It covers the three
pairs of this kind in the repository: Table S18's file against its Workflow 07
source, Table S29's against its `fcg07` source, and Table S2's `gdxhr_t_table.csv`
against `TableS2_GDX_lipids.csv`. Had it existed on 22 December, the re-run that
refreshed one side of each pair would have failed the suite that evening.
