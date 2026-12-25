# Push note: the figure batch of 20 December 2026 (evening)

For Aurélien, and for whoever reviews **pull request #7** (head branch
`james/first-submission-style`). This note covers every commit from `38ea27d`, the remote head
at the last push, to `bb22c02`: **37 commits, all made on 20 December 2026**, and all about the
main figures. No analysis result changes in this batch except where a panel's underlying set of
species or mice was deliberately changed; those are named below with their numbers.

The batch is one evening's work on **Figure 1's bottom row, a new Figure 3, and the knock-on
relettering of Figure 4 and Figure S11**. Figure 3 was rebuilt twice in the same evening, so the
lettering below is the final one; intermediate letters appear in the commit messages and in
`docs/provenance/figure_renumber_20261220.md`.

## 1. Figure 1's bottom row (`d9f4507` … `39368fb`, `58045e6`, `64aa150`, `24a2803`)

- Old 1J was dropped and its width given to the two remaining panels; the lipid-class panel is
  now **1J** and the chain panel keeps **1K**.
- 1J is redrawn in the style of 1D and ordered by the mouse effect.
- **1K is now computed over all sphingolipids, not sphingomyelins alone** — that is a change of
  content, not of style, and is the panel the Figure 3 chain-axis story rests on.
- Bars became points in 1K; mean markers and grey bands were dropped from both.
- **S1I** is new: the lipid classes Figure 1D cannot show. It is deliberately **not** in the
  Illustrator assembler — Figure S1 has no room — and is sized to the S1 page.

## 2. Figure 3, rebuilt (`b2bc34b`, `b4d893b`, `796f7db`, `4a6f4b1` … `bb22c02`)

Figure 3 was split out of the old figure so that the paper tests the **obvious candidate first**
and the data-driven network second. Its Results section is new (`796f7db`), and sections 03–06
of `results/current/` shifted to 04–07 as a consequence.

The final lettering, A–J:

| Panel | Content | Producer |
|---|---|---|
| A | Pnpla3 expression per mouse: gonadal sex, gonadectomy in each sex, testosterone and estradiol add-back in males | `scripts/reports/pnpla3_candidate_panels.R` |
| B | Pnpla3 knockout liver lipidome, with the sex difference of the same run beside it | `scripts/reports/pnpla3_ko_lipidomics.R` |
| C | Sphingolipid sex bias by N-acyl chain length, mouse liver against human plasma | saved panels |
| D | Schematic of the siRNA design (moved in from Figure 4D; **James draws it in Illustrator**, no PDF in the repository) | — |
| E | Cers6 and Elovl1 knockdown depth, by RNA-seq | Workflow 19, cohort csb334 |
| F | Knockdown effect by N-acyl chain length, five arms | `scripts/reports/c22_ceramide_chain_specificity.R` |
| G | Schematic of the lipid treatment (no PDF) | — |
| H | Applied ceramide against each ceramide arm | same |
| I | Genes changed per applied chain length | same |
| J | Hallmark gene set enrichment of the C22:0 response | same |

Changes of content inside that rebuild, each with its reason:

- **Pnpla3 was added to the paper at all** (`4a6f4b1`). The field's first question is PNPLA3, and
  the answer here is that it is strongly gonadally regulated but **does not explain the lipid
  phenotype**: both knockout arms are null, which is what the published description of the
  Basantani allele predicts. The new Figure 3B shows that null against the sex difference
  measured in the same experiment (0 of 934 lipids move in the knockout, smallest BH q = 0.72;
  402 of the same 934 differ by sex). The Pnpla3 knockout lipidomics is **new data in the
  repository**, ingested with provenance under `data/metabolomics/pnpla3ko/` (`eb42e3c`,
  `60b357f`).
- **Figure 3A was redrawn twice** (`4eea573`, `d2bd4fb`, `bb22c02`). It began as seven limma t
  statistics from four fits. Two defects were found while recolouring it: the rows were not all
  drawn in the same direction (the gonadectomy and estradiol arms were plotted as the effect of
  the intervention, so the same biology pointed opposite ways), and the testosterone arm was the
  female one. It is now **five two-group comparisons with one point per mouse**, from two cohorts
  (43 FCG mice; the 38-mouse csb177 hormone replacement cohort). Chromosomal sex and the P14
  cohort were dropped from the panel and remain in Tables S3 and S9. **Nothing is refitted**: the
  printed p-values are the saved fits' (7.5 × 10⁻⁴ from the fit behind Table S3; 0.051, 0.040,
  0.62 and 0.022 from Table S10a, all uncorrected). The per-mouse values are written to
  `results/current/03_…/pnpla3/tables/pnpla3_per_mouse_expression.csv`.
  Worth knowing for the text: **testosterone add-back does not lower Pnpla3** (t = +0.50), which
  the earlier panel implied only because it used the female arm.
- **C18:0 ceramide and the dihydrosphingomyelin left Figure 3** (`1fae449`). They are the two
  Cyp2c38-associated species and belong to Figure 4's material. They are kept in every source
  table this script writes, flagged `in_figure`, so the arms are saved rather than dropped. The
  cost was the delivery-versus-response panel, which is deleted; its claim now rests on Tables
  S21 and S31, cited in the Results.
- **The Elovl1 arm is tested against the chains Elovl1 actually makes** (`df7b351`).
- **A new 3E** reports how deep the two knockdowns went (Cers6 to 27%, Elovl1 to 25%), because
  the chain-axis claim depends on it (`9c3e497`).
- The FCG + wild-type chain-axis panel moved to **Figure S11C**, beside the acyl-chain
  decomposition panels, since Figure 3C already makes its point (`9c3e497`).

## 3. Figure 4 and Figure S11 (`1f351b6`, `9c3e497`)

- Figure 4's schematic became Figure 3D, so **4E–4K moved up one letter to 4D–4J**. The Doc's
  Figure 4 image was replaced by James on 20 December and matches this lettering.
- `1f351b6` restored the Cyp2d9 middle row and repaired an earlier renumber. The saved-panel
  reader now maps figure letters to data letters explicitly
  (`scripts/reports/saved_panels_networks.R`), because the two parted company at this reletter;
  `tests/test_saved_manuscript_panels.R` asserts the new map.

## 4. Conventions settled in this batch

- **Red and blue are reserved for female and male.** Every other scale is greyscale. Three panels
  earn the colours: 3A (the whole panel red, because Pnpla3 is a female-biased gene), 3E and 3F
  (Cers6 female-biased, Elovl1 male-biased, from Table S3).
- **No figure says testes or ovaries** (`5487af3`); panels say gonadal male and female.
- **Estradiol, never oestradiol**, in panels, scripts and both Docs.

## 5. What a reviewer should check

- `results/figure_panels/panel_manifest.csv` — 153 rows, every file present, **0 hash mismatches**
  as of `bb22c02`.
- `scripts/maintenance/verify_repository_organization.py` — passes (21 groups, 1,051 files hashed,
  0 byte mismatches).
- `tests/test_saved_manuscript_panels.R`, `tests/test_manuscript_cohort_panels.R`,
  `tests/test_workflow_documentation.py`, `tests/test_catalog_promotion.py`,
  `tests/test_github_readiness_links.py` — all pass.
- `scripts/workflows/30_table_s30.py` rebuilds to 170 panel rows and 32 table rows. Two fields of
  the Pnpla3 knockout cohort are **XYZ**: the delivery records neither the allele nor the age of
  the mice. Both are flagged rather than guessed.

## 6. Still open on our side

- Figure 3D is James's Illustrator cartoon; the repository reserves the slot and the legend.
- The manuscript Doc carries the matching legend and cross-reference changes as **tracked
  suggestions** (Figure 3 A–J rewritten, Figure 4's D paragraph deleted and E–K relettered,
  Figure S11C added, 37 cross-references and prose edits). Nothing is accepted yet.
- Dropbox has the four changed panels of this evening (3A, 3E, 3F, 3I); the Illustrator links for
  the relettered panels need redoing, because several file names changed meaning.
