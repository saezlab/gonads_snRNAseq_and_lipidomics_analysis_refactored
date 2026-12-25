# Push note: the Figure 3 split, and its reversal (20 December 2026, late)

For Aurélien, and for whoever reviews **pull request #7** (head branch
`james/first-submission-style`). This note covers the commits from `c12e9f1`, the end of the
previous note, to `e64194c`.

**Read this first, because the history is misleading on its own.** On 20 December the manuscript
was split from six main figures to seven: a new Figure 3 on lipids, with everything after it
renumbered. That split is in the history, in several commits, with its own push note. The same
evening James reversed it. **The net effect of the whole day is six main figures and one new
supplementary figure.** Nothing in the paper went from six figures to seven; only the repository
did, for a few hours.

## The map now

| Figure | Panels | |
|---|---|---|
| 1 | A–K | 1K, the sphingolipid sex bias by N-acyl chain length (mouse liver against human plasma), is back at the end of Figure 1 |
| 2 | A–K | unchanged |
| 3 | A–K | the Cyp figure: A MOFA, B network, C Cyp subnetwork, **D siRNA design (Illustrator)**, E Cyp2d9 and Cyp2c38 knockdown depth, F Cyp2d9, G Cyp2c38, **H hetKO design (Illustrator)**, I CYP2C38 protein, J and K concordance |
| 4 | A–J | zonation |
| 5 | A–H | sex-polarised zonation |
| 6 | A–K | Western diet |
| **S10** | A–K | **new**, and the reason every later supplementary figure moved |
| S11–S26 | — | the old S10–S25, each one higher |

Figure S10 is the lipid material: **A** Pnpla3 knockout mouse design (Illustrator), **B** Pnpla3
expression per mouse, **C** Pnpla3 knockout liver lipidome, **D** Pnpla3 by zone, **E** Cers6 and
Elovl1 sex bias, **F** their knockdown depth, **G** each enzyme's effect on the chain axis,
**H** lipid-treatment design (Illustrator), **I** applied-ceramide specificity, **J** genes changed,
**K** hallmark enrichment.

The one deliberate difference from the state of 19 December: **Figure 3 keeps Cyp2d9** (restored
from the supplement) and loses the lipid-treatment panel, which is now S10H.

**S10 was chosen for the new figure by citation order.** Folding the defunct Results section back
into the one before it puts the Pnpla3 paragraph first, so the new figure is cited before the old
S10 was. It is not an insertion of convenience.

## What changed in the repository

Three commits, in this order.

- **`4e1e4e0` — panels.** Every panel PDF moved with `git mv`; **nothing plotted changed**. The
  manifest was rebuilt and rehashed (154 rows, no hash mismatches, no missing files) and the
  one-page supplementary proofs were reassembled. S10 is the first supplementary figure with
  Illustrator schematics, so `assemble_supplementary_figures.py` now draws a `schematic` entry as a
  labelled placeholder, as it already did for external artwork and pending data.
- **`6713d84` — scripts and tests.** Producers retargeted; the backticked panel names in the
  zonation, network, CF453 and siRNA helpers restored; `saved_panels_common.R` put back on section
  ids 03–06.
- **`e64194c` — index, result sections and generated documents.** `docs/manuscript_index.json`
  remapped (45 entries, 103 nested section lists), the `results/current/` section folders renamed
  back to `03_…`–`06_…`, 1,949 path references updated across 145 files including
  `docs/provenance/`, and Table S30 rebuilt.

## Three things found on the way that were not caused by this work

1. **Workflow 48** (added in `e3bfec3`) had no manuscript role in the index, which had been
   breaking `build_analysis_index.py` since before this session. A `support` entry was added.
2. **`saved_panels_common.R` was broken by the split itself**: it had been moved to section ids
   04–07, and the saved-panel readers failed on a missing `07`. Fixed in `6713d84`.
3. **The Figure S3 proof page was stale.** It still printed "Testes / ovaries" and the old chain
   axis title, which the S3A panel itself lost earlier on 20 December. Rebuilding the proofs picked
   it up, so that page changes in `4e1e4e0` for a reason unrelated to the renumber.

The split had also never renumbered every figure reference, so a straight reverse pass would have
moved tokens that were already wrong. Each file's figure-reference stream was instead aligned
against the pre-split commit `df7b351` and repaired positionally.

## Checks at `e64194c`

- `verify_repository_organization.py`: **passes**, 1,051 files hashed, **0 byte mismatches**,
  missing payloads 3,015 — the pre-restructure baseline.
- `audit_github_readiness.py --strict`: ready, 0 files above 100 MiB.
- `tests/test_workflow_documentation.py`, `tests/test_catalog_promotion.py`,
  `tests/test_github_readiness_links.py`: pass.
- `tests/test_saved_manuscript_panels.R`, `tests/test_manuscript_cohort_panels.R`: pass.
- `build_analysis_index.py` and `build_workflow_documentation.py`: both build.
- Table S30: 172 panel rows, 32 table rows, confidence {verified-from-data 161, from-legend-only 4,
  from-repo-doc 6, unknown 1}, 12 discrepancies, 19 XYZ — the pre-split numbers.

## Not done here, and why

- **Workflow 19 was not re-run.** Its inputs for the `assays` and `plasma` cohorts are off-repo
  original datasets that are not on this machine. Its panel keys are covered by
  `tests/test_manuscript_cohort_panels.R`, which passes.
- **The saved manuscript panels were not re-rendered.** 22 of them have not matched their tracked
  PDF since the 18 December restyle; that is an open question for James, not part of this change.
- **Both Google Docs still carry the seven-figure numbering.** The manuscript and
  reviewer-responses documents are being brought back in step separately.
