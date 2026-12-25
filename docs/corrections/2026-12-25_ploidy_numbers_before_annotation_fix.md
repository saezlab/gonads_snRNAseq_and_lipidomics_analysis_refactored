# The index kept the ploidy numbers of the run that `7ba95b5` corrected

- **Found:** 2026-12-25, while drawing Figure S19E.
- **Fixed in:** script `7ba95b5`; index, dependency map and plan in the commit that adds Figure S19E.
- **Present on `main`:** no.

## What was wrong

The first run of Workflow 00g (`0afcc76`, 25 December 2026) discarded most
hepatocytes of the sorted 2n and 4n nuclei, so four of its sixteen libraries held
fewer than 100. Commit `7ba95b5` corrected the cell-type rule the same day, but
`docs/manuscript_index.json` and `docs/workflow_dependencies.json` kept the first
run's numbers, and one of its statements is reversed by the corrected run.

| Statement | First run | Corrected run |
| --- | --- | --- |
| Pericentral share, 4n minus 2n | +0.186 (+0.044 to +0.329) | +0.289 (+0.243 to +0.336) |
| Female minus male, 2n nuclei | +0.247, p = 0.052 | +0.112, p = 0.041 |
| Female minus male, 4n nuclei | +0.133, "holds inside each fraction" | +0.023, p = 0.59: no female excess |
| Female excess of 4n nuclei needed to give Figure 4A's difference | 34 to 82 points | 24 to 44 points |

The push note `docs/handoffs/2026-12-25_push_revision_20261225.md` also carries the
first run's numbers. It records a push that happened and is left as written; the
resume note of the same day corrects it.

## What it affected

No panel, table or manuscript sentence used these numbers.

## How the fix was checked

Workflow 29 `--nuclear-ploidy` counts the corrected shares again from the 115,800
per-nucleus calls and stops unless they equal Workflow 00g's own table.
