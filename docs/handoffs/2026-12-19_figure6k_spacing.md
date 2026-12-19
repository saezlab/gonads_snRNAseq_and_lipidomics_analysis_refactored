# Figure 6K spacing, and a reverted narrowing (19 December 2026)

Branch `james/revision-20261219`, commits `42df21a`, `3344fe0`, `b4dbb84` and `a48f165`,
sitting on `078305b` (Workflow 34).

## Why

Figure 6K draws the gene–lipid links of the CF453 western-diet cohort in four blocks. The blocks
were unevenly spaced, so the panel read as three groups rather than four. Separately, an 18 December
decision to drop the stable links and show only the diet-sensitive ones was applied and then
reversed on 19 December.

## What changed

- `42df21a` **Spacing.** Each of the four blocks now carries 48.3 mm of content and the remaining
  width is split into three equal gaps; the SD/WD columns and the lipid labels move in to match.
  Both the stable and the diet-sensitive links are still drawn. `scripts/reports/cf453_gene_lipid_stability.R`,
  the panel PDF and `panel_manifest.csv`.
- `3344fe0` **Documentation rebuild** for that source change: the Workflow 16 code-snapshot hash in
  `docs/manuscript_index.json`, and the `manuscript_index.json` hash recorded in
  `TableS30_inputs.csv`. Built in shared mode (see the note below). Table S30 is otherwise unchanged.
- `b4dbb84` **Narrowed Figure 6K to the diet-sensitive block alone** at 205 × 35 mm, following the
  18 December decision, and updated the panel description, the Workflow 16 plan, the generated
  documentation and the Table S30 inputs to match.
- `a48f165` **Reverted `b4dbb84` in full.** James decided on 19 December to keep both halves of
  Figure 6K, because the stable links are the only part of the panel that is above chance. The
  revert is exactly net-zero: `git diff 3344fe0 a48f165` is empty.

The tables behind the panel were never touched. `stable_links.csv` and `network_links.csv` carry
both kinds throughout, and `gls_panel_6k(kinds = c("stable", "sensitive"), height = 66)` draws both.

## Net effect

Figure 6K is the evenly spaced four-block panel showing stable **and** diet-sensitive links. Against
`078305b`, the only lasting changes are the spacing in `cf453_gene_lipid_stability.R`, the redrawn
`Figure6K.pdf`, its `panel_manifest.csv` row, the Workflow 16 hash and the Table S30 input hash.

`b4dbb84` and its revert are recorded here rather than squashed away, because the panel's
composition was decided twice and the second decision is the one that stands.

## For whoever rebuilds the documentation

`scripts/maintenance/build_workflow_documentation.py` must be run in **shared mode**, which derives
each input's availability from the git-tracked inventory:

```python
import sys; sys.path.insert(0, 'scripts/maintenance')
import build_workflow_documentation as b
b.build(check=False, shared=True)
```

A plain run reads the filesystem instead, so on a working copy holding the gitignored results it
writes machine-dependent "Shipped in Git" text into `docs/WORKFLOW_REFERENCE.md` and
`docs/workflow_dependencies.csv`. `--check-shared` only verifies and never writes, so the plain run
is the one that tempts you.

Note also that the code snapshot hashes **untracked** files: `build()` takes its inventory as
tracked plus `--others`. Rebuilding while another session has unfinished scripts in the tree will
fold those into the snapshot. Rebuild from a clean tree.
