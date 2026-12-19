# Workflow 34: acyl chain-length signature across cohorts (19 December 2026)

Branch `james/chain-length-cohorts`, from `70b8744` (`james/maldi-cyp2f2-free-zones`).

## Why

A reviewer asked whether the acyl chain-length signature of gonadal sex is gonadal rather than
chromosomal, and whether it survives removing and replacing the hormones in adulthood. Figures 1
and 3 and panels S11A/B rest on the Four Core Genotypes cohort alone, where gonadal sex and sex
chromosomes are separable but both present from conception.

Workflow 34 answers it from saved fits, without refitting anything.

## What changed

One commit, eleven files, no existing analysis touched.

- New `scripts/core/chain_decomposition.R`: the chain parsing and the two per-chain tests of
  `scripts/figures/figure_s11.R`, generalised only in their input so any cohort's t-table can be
  decomposed. Base R, as `scripts/core/lipid_classes.R`.
- New `scripts/workflows/34_chain_length_cohorts.R`: six stages over three cohorts — the FCG
  reference (`ttop_full_list.RData`), csb177 gonadectomy and hormone replacement
  (`TableS10b_hormone_replacement_lipids.csv`, seven contrasts) and XO versus XX (`TableS5.csv`).
  `--validate-only` recomputes everything and writes nothing; `--output=DIR` writes 17 tables and
  two figures.
- New `docs/workflow_plans/34_chain_length_cohorts.md`.
- Registration: `docs/workflow_dependencies.json` and `docs/manuscript_index.json` (a `support[]`
  role, sections 01 and 03, no panel of its own).
- Generated documentation, rebuilt by `scripts/maintenance/build_workflow_documentation.py`:
  `docs/WORKFLOW_REFERENCE.md`, `docs/analysis_catalog.csv`, `docs/workflow_dependencies.csv` and
  `results/current_panels.md`.
- This handoff note and its row in `docs/handoffs/README.md`.

## What the reviewer of the pull request should check

**The two reproduction checks, because everything else depends on them.** Stage 1 re-derives the
published FCG chain table from `ttop_full_list.RData` and compares all 154 chains with
`FigS11AB_acyl_chain_sex_bias.csv` column by column; it also asserts that the two new exclusions
leave the FCG lipidome untouched. Stage 4 reproduces the four saved FCG coefficients in
`lipid_only_chain_length_effects.csv` to 1e-8. Both passed on 19 December 2026.

**The two exclusions, which are the only departures from `figure_s11.R`.** SE and SL classes are
dropped (14 csb177 and 12 XO species): `SE 28:1/18:1` has a sterol backbone as its first token, and
`SL 17:0;O/14:0` has base/N-acyl architecture the FCG reference never assigned to a position set.
Glycerolipid tokens above 26 carbons are dropped because the later MS-DIAL exports annotate TG
estolides as plain molecular species, e.g. `TG(16:0_28:0_18:1)`, where the long token is an
esterified branch; this affects 68 csb177 and 11 XO species against one in the whole FCG lipidome,
and without it csb177 reports 78 glycerolipid chains against FCG's 50. Both are stated at the top
of the module and neither changes the FCG result.

**`CL_EXPECTED`**, which holds the quoted numbers and stops the workflow if any of them moves, as
`GR_EXPECTED` does in Workflow 27.

## Result

Androgen-dependent, not X-dosage-dependent. Species-level Spearman against the FCG gonadal effect:
male castration **-0.50** (p = 1.8e-34), testosterone replacement **+0.53** (p = 4.7e-39), the
csb177 sham sex effect **+0.40** (p = 8.4e-22), XO against XX **+0.07** (p = 0.13, and no lipid
reaches FDR < 0.05 anywhere in Table S5). The signal is specific to the sphingolipid N-acyl
position. C22 is the only male-leaning N-acyl length in FCG and again under testosterone, and the
deepest reversal under castration.

Three things do **not** reproduce and are written up as failures, not buried: the class-level
correlation (Cer and HexCer run male in the csb177 shams, against -4.0 and -7.4 in FCG), the
within-class carbon and double-bond regressions (only BMP survives correction in FCG itself), and
the TG 50:3 region. The SM 40:2 region does reproduce and moves with androgen.

## Caveats carried in the plan

There is no standalone gonadectomy lipidomics cohort; GDX versus sham exists only as the vehicle
arms inside csb177, so the gonadectomy and hormone contrasts share mice and vehicle controls. TIC
normalisation makes abundances compositional and female gonadectomy displaces 79.7% of the lipidome
one way, so sign-agreement percentages for that contrast largely restate the displacement. The
female arms are underpowered (49-271 mice per group would be needed), not negative.

## Not in this commit

The run itself, `results/runs/chain_length_cohorts_20261218/`, with its `README.md` and the
`REPORT.md` that carries the narrative, the two figures and the verdicts. `/results/runs/` is
gitignored, as for every other run; regenerate with

```sh
Rscript scripts/workflows/34_chain_length_cohorts.R --output=results/runs/<fresh_dir>
```

Also deliberately excluded: the Figure 6K edits and the workflow 16 and 30 code-snapshot hashes
that were uncommitted in the shared working tree when this branch was cut. This commit carries only
the Workflow 34 additions to the shared documents.

**One trap worth knowing about, for whoever next regenerates the documentation.**
`build_workflow_documentation.py` decides each input's availability ("Shipped in Git" against
"Mixed: some files are local-only") by looking at the filesystem. On a working copy that holds the
gitignored results, those lines flip, and a plain run writes machine-dependent text into
`docs/WORKFLOW_REFERENCE.md` and `docs/workflow_dependencies.csv`. The canonical form is shared
mode, which derives availability from the git-tracked inventory instead:

```python
import sys; sys.path.insert(0, 'scripts/maintenance')
import build_workflow_documentation as b
b.build(check=False, shared=True)
```

`--check-shared` only verifies, never writes, so the plain run is the one that tempts you. The
generated documents in this commit were written in shared mode; a shared-mode write on a clean
checkout of `70b8744` was confirmed to reproduce that commit byte for byte.
