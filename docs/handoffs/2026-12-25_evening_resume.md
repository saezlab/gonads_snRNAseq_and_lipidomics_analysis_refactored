# Resume point, 25 December 2026 (afternoon)

Eleven commits sit on `james/revision-20261223` **unpushed**, `e216729`…`2397c55`.
Working tree clean, no cluster jobs running, all validators green:
38 tests OK, `verify_repository_organization.py` passed (992 files, 0 byte mismatches),
`build_workflow_documentation.py --check` passes.

*Corrected later the same day:* "all validators green" covered only the three checks named
here. `check_lipid_consumer_uniformity.py` was failing: four figure scripts read a lipidomics
sample sheet without a row in `docs/provenance/lipid_raw_read_allowlist.csv`. None of them
reads a raw lipid value, and the rows have been added. The commit count is also as of
writing; use `git log origin/james/revision-20261223..` for the current list.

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

**Superseded later on 25 December (`b7df88e`, `8a22466`, `ab3b82d`).** This table counts all
hepatocyte nuclei, and most of its difference comes from 2n nuclei being left unassigned more
often. The measure to quote is the pericentral share of the **zone-assigned** nuclei: 65.1% of
4n against 45.7% of 2n, +19.4 points (CI +8.7 to +30.2, p = 0.0036, eight mice, paired).
It is clear in males (+29.7, p = 0.0018) and not established in females (+9.2, CI −4.3 to +22.6,
p = 0.12). Glul-high nuclei go the other way (5.6% of 2n, 2.8% of 4n). Compare only
percentages within one fraction of one mouse: sorting was stopped by hand per sample, and 2n
and 4n were loaded 8:4 on purpose, so numbers of nuclei and 2n:4n ratios mean nothing here.

Goldfarb's objection needs 2n to be the more pericentral fraction. It is firmly the less,
in all three score spaces. (In females alone this holds for all nuclei, not for the
zone-assigned ones; see above.)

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
stopped minutes later when the session was closed. No agent delivered a report; the only
findings are four lines the `spatial` agent left in `BOARD.md` (Table S30 out of date, and
Figure S19D missing from Workflow 30's panel list), not acted on yet. The scaffolding
is kept and a restart costs only the re-cloning:

`james_misc/scratch/repo_audit_20261225/` — `PROTOCOL.md`, `sections.tsv` (a four-way cut
by script family, 0 files unassigned), `out/` (11,209 edges, 504 seams, 689 stale
candidates) and `briefs/` (per-section seam and stale lists). Re-clone into `clones/`
with `git clone --shared`, **never into /tmp**.

**Correction: there are no "panels that do not sum to 100%".** An earlier version of this
note said so of Figures 1J, 2I, 2J and 5G. That was a mistake: the percentages are the
**placement scale** of the linked panels in the Illustrator files, and say nothing about the
data. Re-measured on 25 December with `aicheck.py` on fresh copies of the `.ai` files: 1J
99.71%, 2I 104.17%, 2J 102.42%, 5G 96.42%. What is left is a layout point: at 100% the
printed type is the size the script drew.

## For James

- **Closed 25 December:** James rejected the ρ = 0.74 suggestion in the manuscript; **0.76
  stands**. He also wants Carsten Hopf acknowledged for his role in the MALDI-MSI platform;
  the wording is a tracked suggestion in the manuscript Doc. The other 25 suggestions were
  recommended for acceptance. The ρ was verified by diffing the Doc with
  all suggestions accepted against all rejected — accepting it installs 0.74, and 0.76 is
  canonical (the Figure S3 legend says 368 matched lipids).
- **Re-export Table S3c** (491 → 460 rows, new `metabolite_name` and `alignment_id`
  columns) **and Table S19** (new 20th column `ulm_convention`). Note
  `Resubmission/Supp_Tables/` in Dropbox is **empty** — there is no current export to
  update. **Format decided 25 December, second decision:** a table with
  one part is a CSV; a table with parts a, b, c is one xlsx workbook with a sheet per part.
  This replaces the earlier "one CSV per part". Text cells are written as text, so Excel does
  not turn lipid or gene names into dates. James copies the files into Dropbox. They are
  in `fcgl_paper/misc/supp_tables_export_20261225/final/` (12 CSV, 21 xlsx, Tables S1–S33).
  After any table changes, run there: `refresh.py <repo>`, `build_xlsx.py . <table number>`,
  `assemble_final.py`. `refresh.py` covers the byte-for-byte copies only; S13a and S25
  come from xlsx sources and need `export_supp_tables.py`.
- **Figure 6D histology — decision closed 25 December:** James decided that the H&E, Sirius
  Red and whole-liver images go into **this paper's** deposit, not the companion CF453
  manuscript's, although the same images appear there too. Recorded in
  `data/cohorts/cf453/README.md`. Still to do: the deposit itself; there is no accession yet.
  Only figure crops exist here; the 40× scans are with the pathology core.
- **Key Resources Table**: Harmony's package and version, the Alzet pump model, the
  Platinum II master mix and **all RRIDs** cannot be established from the repository.

## Decided or done later on 25 December

- **Ploidy** is Figure S19E and Table S30, with text in the manuscript and the letter. All
  sorting for the comparison was done on the BD FACSDiscover S8; the Aria was used only for
  pre-experiments. Diana Ordoñez (DKFZ Flow Cytometry Core Facility) is a co-author. The sorted
  reads will be added to an existing ArrayExpress accession if that is possible, otherwise they
  get their own; there is no accession yet.
- **Xenium:** the mice were 12 weeks old. Figures 2G, 4E and 4F are drawn by Workflow 10 from the
  original exports (`4db20234`). The sex comparison was repeated with the tissue core as the
  replicate (`cbadd470`).
- **Figure 3F** is 15% wider (`c5c5416`, page now 98 × 119 pt), so it must be placed again.
- **Repo check:** the restart described above is replaced by the `repo-check` skill
  (`~/.claude/skills/repo-check/`; findings James has accepted are in
  `james_misc/repo_check/KNOWN.md`).
