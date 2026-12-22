# The two zonal rows of `validation_summary.csv` come from the retired zonation release

- **Found:** 2026-12-22, while reproducing Aurelien's results from his own commit (95c2d62).
- **Fixed in:** not fixed; this note records the defect and how to see it.
- **Present on `main`:** yes.

## What is wrong

`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/validation_summary.csv`
has six rows. Four describe the global knockdown validation and are current. The
other two do not:

| Metric | Saved value | Current release |
| --- | --- | --- |
| Genes validated (zonation network) | 2 | 2 |
| Gene-lipid edges (zonation-specific) | 97,578 | 216,423 |

97,578 is the number of lipid-target edges in the **two-marker** zonation
networks kept at `misc/data/primary_heps_lipidomics/cormat_*_full_SIF.csv`
(31,275 + 37,530 + 15,012 + 13,761). The expanded-marker release in
`results/current/05_.../fcg05/networks/` gives 216,423 under the same filter
(48,789 + 116,343 + 30,024 + 21,267). The saved row therefore describes a
zonation release that the paper no longer uses.

## Why no current entry regenerates it

Only the legacy engine `scripts/core/engines/07_validation_experiments_legacy.R`
writes this file, from a single session in which both its global and its zonal
sections had run. The maintained entry point does not reproduce that:
`validation_global_run()` extracts sections 1-7 and 10-11 of the engine,
deliberately leaving out sections 8-9 (the zonal validation), and injects

```r
available_zonation <- character(0) # Prevent inherited interactive zonation state.
```

so that an interactive leftover cannot leak into a global run. Section 10 then
writes 0 for both zonal rows. Running `--global-only` today gives:

```
Genes validated (zonation network),0
Gene-lipid edges (zonation-specific),0
```

The four global rows match the saved file exactly (661, 5, 3 and 635,963), so
the global half reproduces and only these two rows are stale.

## What to do

The file is not cited in the manuscript; the zonal validation is reported from
`fcg07/` (Figure 5F and Table S29), which is current. Either drop the two rows
from the promoted file, or have the maintained zonal entry write its own
summary and promote that. Until then, do not quote 97,578.
