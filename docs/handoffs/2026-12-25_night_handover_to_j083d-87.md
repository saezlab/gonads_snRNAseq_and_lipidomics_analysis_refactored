# Handover from fcgl-20261225a to j083d-87

Written 25 December 2026, about 21:30, as `fcgl-20261225a` wound down. Branch
`james/revision-20261223`, tip **c5005627**, working tree clean, everything pushed.

Read this before touching the repository, Dropbox or either Google Doc. It supersedes
`2026-12-25_evening_handover_to_20261225b.md` for everything after about 20:30, and the
earlier note is still right about the day before that.

---

## The state everything is in right now

- **Repository**: clean, pushed, every check green. `build_workflow_documentation.py
  --check` and `--check-shared`, `verify_repository_organization.py`,
  `check_lipid_consumer_uniformity.py`, `check_lipidomics_inputs.py`,
  `check_pdf_outputs.py --root results/current` (0 broken),
  `python3 -m unittest discover -s tests -q` (51 OK), and
  `audit_github_readiness.py --strict` (exit 0). CI was red twice this evening and both
  causes are fixed; see "Two ways to break the checks" below.
- **Dropbox**: `.../resubmission/Figures` now holds **two** folders and nothing else —
  `script_png/` with all 32 PNGs, and `graveyard/` with the archived Illustrator artwork.
- **Manuscript Doc**: all 32 figures hold exactly the bytes Dropbox holds, none cropped.
  Verified with `refresh_doc_figures.py check --figure everything`.
- **James is editing the Doc live.** Three `requiredRevisionId` writes were rejected in
  twenty minutes. Re-read and re-plan each time; if it is rejected twice, use
  `targetRevisionId` so the API maps the ranges across his edits, then verify.

---

## What this session did, in order

| Commit | What |
|---|---|
| `280fba70` | Panel frames back to a thin rule: 1 px (0.240 pt) on 4I and 4J, 0.2 pt on 3C |
| `f9b8ccec` | Figures 3 and 4 pushed into the Doc; `write_record` no longer rewrites all 100 lines of its own record on every push (it wrote `indent=1`, the file is committed at `indent=2`) |
| `725471b4` | **All 32 figure PNGs folded into one Dropbox folder** |
| `90056031` | The Rxra panel added to Figure 3 as M |
| `ab67e2b9`, `90d731d0` | The two check failures that broke CI |
| `83b5fc98` | **The Rxra panel moved out of Figure 3 to Figure S17E** |
| `c5005627` | The Doc image record follows both moves |

### The Dropbox fold

James: *"in dropbox, fold all the supp_png figures into script_png folder"*. The 26
supplementary PNGs were moved **server-side**, so their share links are unchanged and the
Doc's `sourceUri` values still resolve. `supp_png/` was removed. The six main names
(`FCGL_Fig<N>.png`) and the 26 supplementary names (`FigureS<N>.png`) cannot collide, and
`publish_supp_figure_pngs.py` matches only the second, so it still cannot touch a main
figure. `SUPP_DROPBOX_DIR`, the publish guard, `MAIN_SOURCES`
(`graveyard/illustrator_png` now), `REFRESH_DOC_FIGURES.md`, the tests, `~/.claude/CLAUDE.md`,
the `audit` skill and the memory note all follow.

### Figure S17E, the Rxra panel

Drafted by an agent (`misc/rxra_pa_panel_20261225/`), put into Figure 3 as M, then moved
when James said *"fig 3 is too big. please move M to the Supp, if its not redundant with
whats already there."*

It is not redundant. **S17C** checks one predicted transcript per prespecified design —
*Pld2* after Pld1, *Ptgs2* after Pla2g4a, *Pld1* after Rxra or Cebpb — and **E expands the
third of those three blocks only**, adding the two phosphatidic acids the design was about
and the two Pld1 siRNA arms that make the null interpretable. No redraw was needed: at
560 × 84 pt it sits inside the 578 pt text block of a supplementary page at 100%.

**What the panel says, and it is the opposite of what the request assumed.** The
Rxra→Pld1 edge is *not* validated. The Rxra arm lowers both annotated phosphatidic acids
further than any other arm — PA(16:0_18:2) −0.9025, BH 2.41 × 10⁻⁶; PA(18:1_18:2) −0.7606,
BH 7.30 × 10⁻⁵, both prespecified and both specific against the other arms — and crushes
its own transcript, while leaving *Pld1* on the zero line (+0.1214, BH 0.200). The two
Pld1 siRNA arms put that transcript at −2.82 and −2.45, which is the positive control that
makes the null interpretable and the reason the edge in Figure S15B is marked unsupported.

The legend and the Results cross-reference are in the Doc, both accepted by James, with
gene italics and the `#cc0000` figure reference suggested on top.

**One correction James made, worth keeping**: an earlier draft said the Pld1 arms lowered
the transcript "in the same wells". They did not — each arm has its own four wells. What
is shared is the experiment: 24 wells, six arms × four replicate transfection sets of one
hepatocyte preparation. Both occurrences now read **"in the same experiment"**. The
legend's other phrase, "measured in the same 24 primary hepatocyte wells", is correct and
stays: it is about the lipids and transcripts coming from the same wells, which they do.

---

## Two ways to break the checks, both hit this evening

1. **Stale code snapshot.** `build_workflow_documentation.py` hashes **tracked** files. Run
   it while a new script is still untracked and `scripts/<area>` hashes without it; `git add`
   then makes the snapshot wrong, and `--check` fails in CI, not locally. **The order is
   `git add`, then build, then commit.**
2. **`check_lipid_consumer_uniformity.py`.** Any script that reads a path under
   `data/metabolomics/` must either read the Workflow 49 table or carry a row in
   `docs/provenance/lipid_raw_read_allowlist.csv` saying why. A sample sheet read for the
   well map is a legitimate reason — see the rows for `csb336_lipidomics_fit.R` and
   `rxra_pa_pld1_panel.R`. Do not suppress the check.

---

## Agents: what came back, and what did not

All five finished or were stopped. Each has a folder; read it before redoing anything.

- **Rxra/PA panel** — `misc/rxra_pa_panel_20261225/`. Landed as S17E. Its one correction to
  this session: **21** arm-specific PA responses at FDR < 0.05, not 22.
- **Pre-dedup sweep of both Docs** — `james_misc/scratch/prededup_sweep_20261225/`.
  Suggestions landed. Only the letter's **−21.41 → −21.40** was a genuine pre-dedup
  leftover; two manuscript Methods numbers were post-dedup but superseded by the 24 Dec
  re-run. Nothing failed to reconcile.
- **CF453 zonal gene–lipid coupling** — `misc/cf453_zonal_coupling_20261225/`. A clean
  negative, and it **recommends no panel**. The result worth knowing: two disjoint subsets
  of the *same* FCG animals agree at only r = 0.12–0.21, so that is the ceiling for any
  FCG-versus-CF453 agreement at CF453's seven per sex — the measurement cannot separate
  "identical" from "unrelated". A Workflow 51 patch exists and applies cleanly; nothing was
  committed.
- **Figure 6 typography** — `misc/fig6_type_20261225/patches/`. Two patches, not applied.
- **Figure 6 legend and Results** — `misc/fig6_text_20261225/`. Six factual errors found, a
  replacement legend and three Results sentences drafted, none landed.
- **Script self-containment** — `misc/self_contained_20261225/`. **Stopped by James
  mid-task.** Read `STOPPED.md` there first. It leaves `external_inputs_audit.csv`, the
  scan behind it, and `UNFINISHED.patch` — 26 files, +442 −286, **against c43a387e, several
  commits behind the tip, unverified and needing a rebase by hand**. Its last act was to
  start writing a DATA_AVAILABILITY cross-check and its allowlist, so both are half-written.

---

## Decisions waiting on James

Carried forward until he settles them.

**Figures**
- Merge `cadc3ae3` (1J/2I/2J/5G at slot size) from `misc/panel_rescale_20261225/repo`.
  Conflicts in `docs/manuscript_index.json` and the binary `full_main_figures/Figure5.pdf`:
  take the panel changes and re-run the assemblers and both doc builders.
- Figure 4C needs about **+4.6 pt** of ink to line its right edge up with 4F. Move the ink,
  not the slot.
- Apply the Figure 6 typography patches; land the Figure 6 legend and Results rewrite.
- Figure 6: cut 6J or keep it (**0 of 108 cells** have a bootstrap interval excluding zero);
  6K's overstated Results sentence (female arms are *below* chance); which panels move to
  the supplement; CF459's fate in 6G; which human rho — 0.15614 in the repo, 0.16 on the
  panels.
- Figure S17 now prints *Pld1* after Rxra and Cebpb twice, in C and in E, and S17D's
  efficiency table lists −2.82 and −2.45 a third time. Offered to trim the *Pld1* block out
  of C; no answer yet.

**Text**
- Two deliberate pre-dedup mentions survive in Methods, both framed as the earlier fit (the
  COSMOS prespecification; the 487-lipid sensitivity analysis). Does *"there should be no
  pre-dedup left in the paper"* cover honest historical disclosure? My reading is no.
- The letter's *"Vdr is expressed at 0.46 CPM in these cultures"* does not reconcile — the
  repo gives 0.354/0.383/0.399 across all wells, 0.35/0.562/0.815 in controls.
- Whether to acknowledge that Figure 5's pericentral and periportal coupling matrices are
  **0.71–0.74 correlated** (the lipid side is whole liver in both), and that the repo's own
  sorted-hepatocyte check puts the inferred lipid zone at chance (34.6% against 40.3%).
- "best-supported" versus "highest-scoring route": the two Docs still differ.
- Co-corresponding authorship.

**Housekeeping**
- `30_table_s30.py` names `data/metabolomics/Lipid_data_file_JPC_cleaned.csv` as Figure 1B's
  input where the tracked table names the current
  `data/lipidomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv`. Settle before regenerating
  that table wholesale.
- Copy CF459 `wd_sci/` out of the rotating snapshot — 894 MB, and the **only** Utx genotype
  key; it exists in the oldest snapshot only.
- Whether to email `j956e` (~5.8 TiB) and `o352n` (~190 GiB) about duplicate fastqs.
- The 70.2 GB deletion list in `DELETION_CANDIDATES.md`; nothing has been deleted.
- The already-public collaborator path in 122 files on `origin/main`.
- PR #8's description (`gh` is not installed on this machine; hand James the text).
- 33 supplementary tables to upload to Dropbox `Resubmission/Supp_Tables/`.
- Eight memory notes still describe the Illustrator chain.

---

## Rules that bite

- **The repo draws every figure; Illustrator is out of the chain.** The six `.ai` files are
  archive, in `graveyard/`. Never report their broken links as findings, never read a number
  off a PNG, never fix a figure by editing the Doc image. The repo's assembled PDF is the
  reference.
- **Keeping the Doc's figures current is the standing top priority**, done without asking.
  Images are direct edits (`writeMode: "EDIT"`); **all prose is tracked suggestions**
  (`"SUGGEST"`). Never reply to, resolve or delete a Doc comment.
- **A script fix is not a fix until the output is regenerated, committed and pushed** —
  James, this evening: *"rerender and push without being asked!"*
- **The Stop hook pushes changed main figures to Dropbox by itself.** Do not push by hand.
  If it says `NOT pushed, uncommitted in repo`, that is a race with your own commit: it
  retries once the file is committed.
- **Nothing in `/tmp`, `/var/tmp`, `/dev/shm`, `/local` or `/scratch`**, the session
  scratchpad included. Work in the project folder or
  `DO-0012/james_misc/scratch/<task>/`, and set `TMPDIR` there. Heavy work goes through LSF.
- **The data-availability paragraphs hold a live PRIDE reviewer token.** Never repeat, copy
  or quote it. The two `XYZ` in the letter are James's accession placeholders; leave them.
- Red and blue are reserved for sex. No bars without individual replicate points. Figure
  references plain in the manuscript, bold in the letter, table references plain in both,
  and the Discussion carries neither.
- **One session at a time on the repo clone.**

## Environment traps

- `build_workflow_documentation.py` needs **Python 3.13+** (`glob.translate`) — use plain
  `python3`, and **not** `python3 -I`, which drops the script's own directory from
  `sys.path` and breaks its import of `build_analysis_index`.
- `assemble_main_figures.py`, `assemble_supplementary_figures.py` and
  `figure_4ij_expt4.py` need `~/miniforge3/envs/if-pipeline/bin/python` (3.11, has pypdf,
  numpy, matplotlib). The opposite requirement to the above.
- R: `R_LIBS=/home/j083d/R/x86_64-pc-linux-gnu-library/4.4-clean:$PWD/.local/R-library /software/R/4.4.3-GCCcore-14.1.0/bin/Rscript <script>`
- `render_saved_manuscript_panels.R` **refuses an output directory that already exists** —
  render to a fresh directory, copy the panels into `results/figure_panels/`, then rehash
  `panel_manifest.csv` with a raw `sha256sum` of the PDF bytes.
- `30_table_s30.py` requires `--output=DIR`.
- `audit_github_readiness.py --strict` takes over two minutes; a 120 s timeout looks like a
  failure and is not.
- `refresh_manuscript_catalog.py` requires `--replay` and re-renders; to add one panel to
  the shelf, edit the row in `results/figure_panels/README.md` by hand.
- `read_doc` returns ~1.5 MB and is saved to a file under
  `~/.claude/projects/.../tool-results/`. Parse it with python; never read it whole.
- Writing `docs/manuscript_index.json` with `json.dump` **must** use `ensure_ascii=False`,
  `indent=2`, `sort_keys=True` and a trailing newline, or the diff is the whole file.
- `gh` is not installed. `git reset --hard` is blocked by the permission classifier.
