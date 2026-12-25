# Resume point, 25 December 2026 (afternoon)

Eleven commits sit on `james/revision-20261223` **unpushed**, `e216729`…`2397c55`.
Working tree clean, no cluster jobs running, all validators green:
38 tests OK, `verify_repository_organization.py` passed (992 files, 0 byte mismatches),
`build_workflow_documentation.py --check` passes.

## What changed

Nine of the ten open items from
[the morning push note](2026-12-25_push_revision_20261225.md) are closed. **Two of
them were errors in that note, not in the repository** — recorded here because the note
itself is the record of a push that happened and must not be rewritten:

- Its **item 3** said the estradiol/testosterone triglyceride ρ was unreproducible and
  possibly swapped. It is neither. The published 0.68 / 0.72 reproduce exactly (estradiol
  0.6810, testosterone 0.7250) when each hormone contrast is correlated against **its own
  fit's** `sham_sex` axis. The 0.675 / 0.536 in that note came from correlating the
  38-mouse hormone arms against the **22-mouse vehicle** axis — the cross-fit comparison
  the `fit` column exists to forbid. The axis is now written out (`f9d85d5`, `3717fa9`)
  with an assertion, so it is reproducible from tracked files.
- Its **item 5** called `figure_s22.R`'s `FigS22D_` filenames a reletter lag. They are
  keys into the deliberately frozen `scripts/figures/fcgl_ported_paths.csv`, which already
  maps them to the `FigS22C_` files. Renaming would have sent writes outside the
  repository. Documented instead (`085faaf`).

Still open from that note: **Table S10a's gene-level axis** cannot be regenerated
(`gdx_pseudobulks_8group.rds` is an external handoff), and the `origin/main` merge
decision — `main` is still at `71613a8`, now 632 commits behind.

## Workflow 00G was wrong, and is fixed (`7ba95b5`)

It annotated cell types with 00F's rule verbatim: z-score markers across clusters, discard
below z = 0.5. That cut assumes whole-liver composition. In a FACS-sorted hepatocyte prep
most clusters are hepatocytes, so the hepatocyte score is pinned near zero by its own
ubiquity while the rare types trivially reach z = 4. It left **nine of eighteen clusters
unassigned and kept 47,000 of 143,422 nuclei**, and because the clustering is unintegrated
and tracks libraries, the loss fell on whole animals — four libraries retained 4, 8, 21,
22, 66 and 74 hepatocytes, three of them female. Those animals still produced a per-animal
proportion, which went into the sex comparison looking like a measurement.

Clusters are now matched on absolute marker detection. **115,800 nuclei kept**, smallest
library 3,774. Checked against the sort, which is independent of the markers: hepatocyte
share 4n 96.1–99.9%, 2n 60.6–88.9%, with 96.3% of non-parenchymal nuclei in a 2n gate.

| | before | after |
|---|---|---|
| δ(4n − 2n), primary | +0.186 (0.044–0.329), p 0.018 | **+0.289 (0.243–0.336), p 1.6e-06** |
| depth-matched | +0.199 | +0.291 (0.244–0.337) |
| within-fraction | +0.100 (spans 0) | +0.188 (0.122–0.253) |
| composition needed to fake Fig 4A | 34–82 pp | 23.6–43.6 pp |

Goldfarb's objection needs 2n to be the more pericentral fraction. It is firmly the less,
in all three score spaces and in both sexes separately.

**Correction to the push note's claim that the female excess "holds inside each
fraction".** It does not. It is confined to 2n (+0.112, CI 0.006–0.217, Welch p 0.041) and
absent at 4n (+0.023, CI −0.078 to +0.124, p 0.59). The earlier version rested on the three
animals with 21, 22 and 66 nuclei. At four animals per sex across three score spaces these
p-values are marginal and uncorrected.

## cf453 is a within-animal reference (`2397c55`)

The eight sorted animals are the standard-diet arm of cf453 — `mouseN` = `cf453_N`. Scored
by 00G's rule over 74,189 unsorted hepatocytes from the same livers:
**female 0.4487, male 0.4841, difference −0.0353 (CI −0.145 to +0.074), p 0.45.**
No female pericentral excess unsorted. Limits that belong with it, not after it: four
animals per sex, 85–93% assignable, and every cf453 animal is a **B6 × CAST_EiJ F1**, not
the FCG background.

## The repo audit was started and stopped

Five agents (`lipids`, `expression`, `networks`, `spatial`, `seam`) were launched and
stopped minutes later when the session was closed. **No audit findings exist.** The
scaffolding is kept and a restart costs only the re-cloning:

`james_misc/scratch/repo_audit_20261225/` — `PROTOCOL.md`, `sections.tsv` (a four-way cut
by script family, 0 files unassigned), `out/` (11,209 edges, 504 seams, 689 stale
candidates) and `briefs/` (per-section seam and stale lists). Re-clone into `clones/`
with `git clone --shared`, **never into /tmp**.

Known targets nobody has explained yet: **four published panels do not sum to 100%** —
Fig1J 99.7%, Fig2I 104.2%, Fig2J 102.4%, Fig5G 96.4%.

## For James

- **Reject** the ρ = 0.74 suggestion in the manuscript; **accept** the other 25; **decide**
  on the one adding Carsten Hopf to the acknowledgements. Verified by diffing the Doc with
  all suggestions accepted against all rejected — accepting it installs 0.74, and 0.76 is
  canonical (the Figure S3 legend says 368 matched lipids).
- **Re-export Table S3c** (491 → 460 rows, new `metabolite_name` and `alignment_id`
  columns) **and Table S19** (new 20th column `ulm_convention`). Note
  `Resubmission/Supp_Tables/` in Dropbox is **empty** — there is no current export to
  update. **Format decided 25 December: one CSV per table part** (`TableS3a.csv`,
  `TableS3b.csv`, …), **not** an xlsx workbook, because Excel silently coerces lipid and
  gene names into dates. Prefer a byte-for-byte copy of each tracked CSV under its export
  name over re-writing it through pandas; only the two xlsx-sourced tables, S13 and S25,
  need real conversion. James drops the files into Dropbox himself.
- **Figure 6D histology** has no deposit and no accession. `data/cohorts/cf453/README.md`
  says the same images appear in the companion CF453 manuscript, so they may belong in that
  study's deposit. Only figure crops exist here; the 40× scans are with the pathology core.
- **Key Resources Table**: Harmony's package and version, the Alzet pump model, the
  Platinum II master mix and **all RRIDs** cannot be established from the repository.
