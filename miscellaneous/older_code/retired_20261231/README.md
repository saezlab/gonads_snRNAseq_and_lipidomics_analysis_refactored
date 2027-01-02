# Retired script sources

These files moved unchanged from `scripts/workflows/` and `tests/` on 31 December 2026.
The [relocation ledger](../../../docs/provenance/script_relocations_20261231.csv) records
the original and current paths, sizes and SHA256 hashes. The release resolver looks up
each archived file by its original path.

| Source | Purpose |
| --- | --- |
| [Workflow 12](workflows/12_wdsd_network_comparison.R) | Pooled and zonal comparison of the FCG networks with the CF453 diet cohort, on the original two-marker zone definition. [Plan](../../../docs/workflow_plans/12_wdsd_network_comparison.md) |
| [Workflow 05b](workflows/05b_wdsd_network_comparison.R) | Zonation and diet phase of Workflow 12. [Plan](../../../docs/workflow_plans/05b_wdsd_network_comparison.md) |
| [Workflow 05c](workflows/05c_wdsd_lipid_overlap_and_pooled_network.R) | Pooled and lipid annotation phase of Workflow 12. [Plan](../../../docs/workflow_plans/05c_wdsd_lipid_overlap_and_pooled_network.md) |
| [`tests/`](tests/) | Checks of the original zone matrices against the saved comparison |

The saved results are in `miscellaneous/comparisons/wdsd_network_comparison/`. No manuscript
figure or table reads them; Figure 7 uses [Workflow 14](../../../docs/workflow_plans/14_cf453_standalone_figure6.md).
The CF453 zone counts have since been replaced by the reprocessed hepatocytes, so these
scripts no longer reproduce the saved results exactly. The functions they call remain in
`scripts/core/`, where the maintained tests cover them. The scripts keep their original
paths in comments; run them from the repository root.
