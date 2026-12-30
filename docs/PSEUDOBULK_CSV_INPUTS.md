# Pseudobulk CSV inputs

## Commit policy

RNA input data are distributed as **CSV parts strictly smaller than 50,000,000 bytes**. Single-cell/Seurat input objects are not included in the commit. The original RDS objects stay local as source/provenance records; fitted model and causal-network states are a separate artifact category.

Each exported profile is a mouse-by-zone or mouse-by-cell-type pseudobulk. Figure 5A, Figures S13B and S14A, and Table S22 require per-nucleus assignments and composition QC from the original data.

The default readers prefer the verified CSV manifests even when local original objects exist. An original RDS can still be supplied explicitly for local source verification or historical replay. A fresh scientific checkout does not need those RNA RDS objects.

## Where to find them

All five exports live under `data/RNA/pseudobulk_csv/`. The release registry maps each `<role>_transport` key to that export's `manifest.json`.

| Role / folder | Aggregated profiles | Scientific use |
| --- | --- | --- |
| `current_fcg_zonation` | 86 | Expanded-marker FCG, 43 paired mice; current Figure6/zonation branch |
| `current_gdx_zonation` | 44 | Expanded-marker sham/GDX, 22 paired mice; supporting analysis |
| `current_wdsd_zonation` | 56 | Standard/Western-diet cohort, hepatocytes selected from the counts (16 December 2026); current Figure 6 |
| `wdsd_hepatocytes` | 28 | Whole-hepatocyte profiles of the same nuclei |
| `historical_wdsd_zonation` | 56 | Original zone definition, retained for frozen comparison workflows |

The current and historical diet-cohort zonation exports are different inputs. Never substitute one for the other to satisfy a missing-file check. All five source objects have 20,123 genes; retained genes in a downstream model are determined by that model's documented eligibility rules.

## Counts-only cell-type exports

The exports below carry **only the raw counts
layer** of cell-type or zone pseudobulks, so that edgeR filtering, TMM and voom can
be rerun. They live under `data/RNA/cell_type_counts/` and are written and
verified by `scripts/maintenance/export_cell_type_counts.R`
(reader: `scripts/core/cell_type_counts.R`).

| Role / folder | Aggregated profiles | Source object (local, `$FCGL_ROOT`) | Use |
| --- | --- | --- | --- |
| `fcg_cell_types` | 215 (43 mice × 5 cell types) | `fcg_sci/fcg_pseudobulks.rds` | FCG hepatocyte voom fit and expression across cell types |
| `gdx_cell_types` | 110 (22 vehicle mice × 5 cell types) | `gdx_sci/gdx_pseudobulks.rds` | Male-gonadectomy voom fit |
| `gdx_hormone_cell_types` | 190 (38 mice × 5 cell types) | `gdx_sci/hormone_arms/gdx_pseudobulks_8group.rds` | Hormone replacement, whole cell types ([Workflow 33](workflow_plans/33_gdx_hormone_zonation.md), Figures 6G-H, S5E) |
| `gdx_hormone_zonation` | 76 (38 mice × 2 zones) | `gdx_sci/hormone_arms/gdx_zonation_pseudobulks_score_8group.rds` | Hormone replacement, zone level; the same workflow |
| `gdx_zonation` | 44 (22 vehicle mice × 2 zones) | `gdx_sci/gdx_zonation_pseudobulks_score.rds` | Gonadectomy zonation contrasts (Figure S17C) |
| `fcg_two_marker_zonation` | 86 (43 mice × 2 zones) | `fcg_sci/fcg_zonation_pseudobulks.rds` | Zones assigned by Cyp2e1 and Cyp2f2 (Figure S14B, Table S23) |
| `gdx_two_marker_zonation` | 44 (22 vehicle mice × 2 zones) | `gdx_sci/gdx_zonation_pseudobulks.rds` | The same comparison in the gonadectomy cohort |
| `p14_cell_types` | 30 (6 mice × 5 cell types) | `p14_sci/p14_pseudobulks.rds` | Postnatal day 14 (Figures S5A–B, Table S9) |
| `ploidy_cell_types` | 63 | `ploidy_sci/ploidy_pseudobulks.rds` | Sorted 2n and 4n nuclei, per cell type |
| `ploidy_zonation` | 32 (8 mice × 2 fractions × 2 zones) | `ploidy_sci/ploidy_zonation_pseudobulks_score.rds` | Sorted 2n and 4n nuclei, per zone |

`gdx_hormone_zonation` (zone level) and `gdx_hormone_cell_types` (cell-type level) come from different
objects and are never interchangeable.

Each folder has `counts.csv` (genes × profiles, integers), `profiles.csv` (profile
metadata in column order) and `manifest.json` (source SHA256, a digest of the
integer matrix and per-file hashes). Export requires the read-back matrix,
dimnames and metadata to be identical to the source object. The `data` and
`scale.data` layers are not exported; they derive from the counts.

## Contents and matrix orientation

Each export has a JSON manifest, a CSV file index, ordered CSV parts for the supplied `counts`, normalized `data`, and `scale.data` layers, and aggregate-profile metadata/identity CSVs. The manifests specify filenames, dimensions, ordering, types and hashes; use them rather than globbing and guessing part order.

Numeric matrices are genes × profiles. The first column identifies the gene and the remaining columns identify profiles. Parts partition profiles/columns, retaining the same ordered gene list. Small layers can have a single numbered part; larger layers are split as needed to meet the strict byte limit. Full metadata is preserved at the aggregate-profile level.

Export is a format conversion, not preprocessing. Counts, supplied normalization, scaling, gene/profile identifiers and pairing are retained. The pipeline does not recalculate zonation assignments or normalize the RNA again merely because CSV is used.

## Provenance and verification

The original source RDS path, size and SHA256 remain distinct from the CSV manifest/payload hashes. Numerical round-trip checks establish the export's relation to that source. The source RDS's hash is never relabelled as a CSV file hash.

New analyses record the actual CSV manifest and payload files they read. Approved older caches retain their original input identities. Where a frozen cache names an excluded RDS, the reader can use a verified export bridge: the source SHA256 must match the recorded original identity, and every CSV payload must pass verification. This does not rewrite the approved cache or assert that the old analysis was originally run from CSV.

Use [the public input index](provenance/current_input_manifest.csv) for current distributed files and [the original local input ledger](provenance/current_input_manifest_20261116.csv) for the previous local-object staging record. Detailed source identity and content checks are in each export manifest. Source objects and approved scientific results remain unchanged.

Run these checks from the repository root:

```sh
python3 scripts/maintenance/verify_repository_organization.py
python3 scripts/maintenance/audit_github_readiness.py --strict
Rscript scripts/workflows/17_expanded_marker_zonation_update.R --validate-only
```

The commit audit rejects serialized RNA input objects, incomplete/hash-inconsistent CSV exports, and RNA CSV files at or above 50,000,000 bytes. Maintenance checks do not stage, commit or push.

[Final distribution and Git-only checkout verification](provenance/pseudobulk_csv_distribution_20261118.json) records the policy gates and source-RDS-free smoke test.

## Local re-export and direct reading

`Rscript scripts/maintenance/export_pseudobulk_csv.R --validate-only` compares the exports of the five declared roles against their original local objects without modifying them or running scientific models. Re-exporting or this source comparison requires the local originals; ordinary CSV reading and scientific default validation do not.

```r
source("scripts/config/analysis_release.R")
source("scripts/core/pseudobulk_csv.R")
x <- pb_components(analysis_path("current_wdsd_zonation_transport"))
# x$layers contains the three ordered gene-by-profile matrices.
# x$meta.data contains aggregate-profile metadata.
```

The exporter tests forced multi-part splits and difficult floating-point/metadata cases in addition to the actual datasets. CSV values were checked against source objects, and an independent Python audit checks numerical content hashes, file hashes, order, dimensions and metadata joins. See `docs/provenance/pseudobulk_csv_roundtrip.json` and the GitHub-readiness audit outputs.
