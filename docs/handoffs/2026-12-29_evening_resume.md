# Resume note — 29 December 2026, evening

Read this first. It replaces `2026-12-25_evening_resume.md` as the newest resume note.

**Budget constraint, James, 29 December 2026 evening: 19% of the weekly limit left, so be
conservative until tomorrow 07:00.** Take the cheapest route to every answer, do not start an agent
without asking, and do not re-derive anything written down here.

Repo: `gonads_snRNAseq_and_lipidomics_analysis_refactored`, branch `james/revision-20261223`,
working tree **clean**, **31 commits unpushed**. James pushes himself — never push.

---

## 1. The one thing that is half-finished: Figure 3

The Figure 3 agent was killed by the 5-hour limit **immediately before the Doc push**. Its repo work
is complete and committed; the Doc work is not started. Commits `70361096`, `b4a79efa`, `e5e872b2`,
`399f75ab`.

**What landed in the repo.** James asked (29 Dec): *"we have two proteomics datasets that we can use
to solidify this point - the second is the Astral Cyp2c38KO experiment (consider only the control
males and females!). please add 1-2 panels to figure 3 on this"*, and for the layout: *"all the
current mouse data ---> 1-2 new mouse protein panels ---> whatever human validation I can assemble;
spread over 3 rows"*.

- **Workflow 53** (`scripts/workflows/53_enzyme_protein_second_proteome.R`, plan in
  `docs/workflow_plans/`). P4562's wild-type arm (8 female, 7 male) **replicates the TMT result**: on
  the 6,008 genes detected in all three layers the enzyme panel enriches among sex-biased proteins at
  **OR 2.15 (p 0.0036)**, **1.83 abundance-matched (p 0.029)**, against the RNA arm's **1.26
  (p 0.41)**. The two proteomes agree per enzyme at **r = +0.82** over the 60 shared panel enzymes,
  49 of 60 on sign and 37 of 39 among those either calls. Outputs under
  `results/revision_controls/enzyme_protein_second_proteome/`.
- **Figure 3 is now three rows, A–I.** `3A` is the mouse half of the old chain-length panel alone
  (166 × 199); `3G` and `3H` are the two new protein panels (190 × 250 each); **`3I` is the human
  plasma half, split out of the old 3A and moved to the end of row 3** (165 × 250, row top 495.55).
  Panel sources committed as `Figure3G_enzyme_enrichment_three_layers_source.csv` and
  `Figure3H_panel_enzyme_two_proteomes_source.csv`.

**What is still owed, in this order, in one sitting** (the standing rule: figure → legend → Results,
never interleaved, manuscript Doc only):

1. Push the Figure 3 image. `refresh_doc_figures.py plan --doc <saved json> --figure 3 --force
   --resize` (the aspect ratio changed), then `verify --before --after --commit-record`.
2. The Figure 3 legend, as tracked suggestions, describing A–I as they now are.
3. The Results text: the new panel citations, **and fix two wrong printed numbers** — the manuscript
   says the enzyme enrichment is "odds ratio 1.05, Fisher p = 0.71" and "1.67"; the true conditional
   values are **1.01** and **3.25**.
4. The reference sweep for the reletter. The old `3A` meant mouse + human together and there is now a
   separate `3I`; check `3A` citations that meant the human half. **Confirm whether the agent already
   swept `scripts/` and the manuscript Doc** — commit `399f75ab` ("Point the plasma panel's own
   comments at both halves of the chain panel") suggests only source comments were done.
5. Style scripts on the manuscript Doc: `fmtfix.py` (to 0), `legbold.py`, `figrefs.py`,
   `linkbleed.py`, `refstyle.py`, `panelrefs.py`.
6. A dated Done entry in `misc/status/FIGURE_CHANGES.md` — the agent never wrote one for Figure 3.
   Its existing "Figure 3 protein-vs-RNA" queue entry is the one to close.

The agent can be resumed with its context intact rather than restarted — ask James first, given the
weekly limit.

**The two follower Docs are out of date and must not be touched by a figure run.** The next `sync`
has to bring the reviewer responses and the cover letter into line: both still describe Figure 5D as
the *Cyp2c38* images, the cover letter now promises Figure 5D is the Xenium panel, and neither knows
about Figure 3G–I.

---

## 2. Finished today

- **Discussion edits** from the pasted handoff: 16 of 23 applied; the rest were stale or refuted.
  Item 5 (retract the compartment-size claim) was **not** applied — James: *"the party line should be
  a modest but significant difference in % PC"*, and the whole-section imaging was the large
  sham + sham + GDX cohort, not one section per sex.
- **Conservation sentences** for sections 01–05, condensed, no specific results, each pointing at a
  supplementary panel.
- **Aox3 moved** from the Figure 6 paragraph to the Figure 5 zonation paragraph.
- **Aox3 in humans** settled and landed as a one-liner: humans have one functional aldehyde oxidase;
  one-to-one ortholog resolution assigns AOX1 to mouse *Aox1*, and *Aox3* is absent from Table S14
  entirely, so the inversion **cannot** be tested in human data by construction. Human AOX1 keeps
  *Aox1*'s pericentral zonation (q = 0.011 at ≤50 y, 9.5e−07 at >50) with no sex bias in either zone.
- **Figure S13H** (`63b6f144`): all four sex-inverted zonated genes — *Aox3*, *Spred1*, *Gstt3*,
  *Eda* — against the 20,123 tested. Figure, legend and Results all landed and verified; details and
  the one open question are in the `FIGURE_CHANGES.md` Done entry.
- **Table S30** corrected (`9f356ffd`): S16G is the sorted-fraction inversion scatter.
- **Cover letter**: the sex-inverted zonation point added as a fifth contribution (James asked
  explicitly; a figure run would not otherwise touch that Doc).
- **PI 40:6 is not an inversion** — pericentral in both sexes in sorted fractions, drawn grey; only
  PI 36:2 is genuine (p = 0.002).

---

## 3. Open decisions waiting on James

1. **The P4562 sample key is wrong for two mice** (found 29 Dec, nothing changed yet). Tested against
   the paired lipidomics of the same 32 mice, within condition so group means contribute nothing:
   PLIN2 protein against triglyceride fraction gives r = 0.81, 0.81, 0.90 and permutation p = 0.010,
   0.0068, 0.0054 in female hetKO, female WT and male WT — the key is right wherever the facility's
   two numbering schemes agree. Male hetKO alone fails (r = 0.59, p = 0.051), and **swapping
   `REP3` → Cyp-12 with `REP3_2` → Cyp-11 takes it to p = 0.00052**, within 0.12 of the global
   optimum over all 362,880 permutations; that transposition appears in all five top permutations.
   Independent confirmation: 30 TG-correlated proteins learned on the three validated conditions
   only, PLIN2 excluded, give p = 0.26 stated versus p = 0.022 swapped.
   *Does not affect* the Figure 3 WT panels or Figure 4I (both group-level). *Does affect* workflow 11
   phase 4, the per-mouse protein–lipid pairing. Correcting it rewrites a committed analysis and makes
   `wp1_pairing_key()`'s `replicate_order` check fail by design, and the workflow plan's own
   "Vulnerabilities" section claims the data cannot check the order — all three would need updating.
   Script: `/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/scratch/p4562_order/match.py`.
2. **Figure S20, five dangling `S20A–E` references.** Distribute those panels into each section's
   existing supplementary figure (recommended — numbering a single S20 already breaks first-citation
   order) or keep one new figure. The cross-cohort numbers were never committed as repo results, so
   either way it is a new workflow plus five panels. Not started.
3. **`00h_pnpla3_zonation_preprocessing.R` is unregistered** in `docs/workflow_dependencies.json`
   (committed this morning in `1e84f0f6`), so `build_workflow_documentation.py --check` fails and
   `docs/WORKFLOW_REFERENCE.md` cannot be regenerated. Needs its input/output contract written.
4. **"gonadal sex bias" → "sex bias" in the protein clause** of the enzyme section, or state the
   asymmetry: the proteome is intact WT whole liver, the transcriptome is FCG gonadal sex in
   hepatocytes, so the protein arm cannot separate gonadal from chromosomal sex.
5. **S17C** reletter or move into Figure S13 — `S17A is first cited after S17C` cannot be fixed by
   text now that S17C is cited from the Figure 5 section.
6. **S16 reletter** — first citation order is D, F, A, B, C, E, G. Carried forward.
7. **Does *Aox1* stay** as the negative control in the S13G legend now that it has left the Results?
   It is still in the legend and in the cover letter.
8. **Script drift on S17B**: re-running `xenium_image_panels.py` produces a `FigureS17B.pdf` with no
   extractable text while the committed one has text.

---

## 4. Rules that bind any session picking this up

In `~/.claude/CLAUDE.md` and the `update-figures` / `audit` skills; read them rather than guessing.
The ones most often forgotten:

- Never `/tmp` or other shared space, the session scratchpad included. Work under
  `/omics/odcf/analysis/OE0538_projects/DO-0012/james_misc/scratch/<task>/` and set `TMPDIR` there.
- Never push, never `git add -A`, never switch branches or discard uncommitted work.
- Doc changes are tracked suggestions; figure images are the one EDIT carve-out.
- `replaceAllText` matches **base** text and the replacement inherits the style of the first matched
  character; in SUGGEST mode it shifts every later index, so **never mix it with index-based requests
  in one batch**, and order index-based ones descending by start index.
- `occurrencesChanged: 1` is not proof — verify in the suggestions-accepted reconstruction.
- `fmtfix.py` has documented false positives (it wants to italicise "organization") and knows only
  some gene symbols, so it will ask to **de**-italicise real genes it does not know.
- A figure run touches the manuscript Doc only. `sync` no longer runs figure edits.
- Keeping the Doc's figures current is the standing top priority, done without asking.
