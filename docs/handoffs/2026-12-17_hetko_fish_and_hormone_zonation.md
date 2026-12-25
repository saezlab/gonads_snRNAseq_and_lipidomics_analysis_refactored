# 17 December 2026: hetKO RNA FISH, hormone zonation and Table S30 (since 18e25db)

For Aurélien. Three commits on `james/first-submission-style`, on top of `18e25db`, written before the branch's first push.
This is the last note for that push; the earlier notes for the same branch are listed in [README.md](README.md).

## What is new

| Panel | Result | Source |
| --- | --- | --- |
| Figure S15F | Male *Cyp2c38* hetKO versus wild type (6 v 6, csb327): periportal tissue 53.1% versus 53.8%, difference −0.7 points (95% CI −3.7 to 2.3), Welch p = 0.61. No difference was detected. | Workflow 23, `--cohort=cyp2c38ko` |
| Figure 5G | Testosterone restores the sex-biased part of zonation after gonadectomy in both sexes (ρ = +0.78 in males, +0.61 in females); estradiol does not (+0.18 and +0.02). | Workflow 33 (new) |
| Figure 5H | 160 of the 173 Figure 5 genes are expressed in this independent wild-type cohort; their zonation sex bias agrees with the FCG result in the shams (ρ = +0.69) and with the male testosterone effect (ρ = +0.59). | Workflow 33 |
| Figure S7E | Testosterone induces the MOFA Factor 1 programme in gonadectomised males, equally in both zones. | Workflow 33 |

Figure S15F is now the hetKO panel alone. The female versus male and gonadectomy comparisons are in Figure 4B.

New data: `data/RNA_FISH/cyp2c38ko_csb327/` (sample key and acquisition table; the raw slides are not distributed) and
`data/RNA/cell_type_counts/gdx_hormone_{zonation,cell_types}/` (pseudobulk counts of the 38-mouse, eight-group cohort). Do not
interchange the latter with `gdx_cell_types`, which holds the 22 vehicle mice only.

## Changes to existing files

- The Workflow 23 code now selects the probes by channel name and takes the cohort as an option. The default csb177 arm was
  reported unchanged when this was done; see the Workflow 23 plan.
- `panel_manifest.csv` gains Figures 5G, 5H, S7E and S15F. Its rows are also re-sorted, so the diff looks larger than it is.
- `workflow_dependencies.json` gains Workflow 33 and the hetKO arm. Most of its diff is list formatting.
- Table S30 is regenerated with rows for 3L, 5G, 5H, S7E and S14C–E, and the new S15F cohort. Its "no hetKO FISH" discrepancy is
  closed. It now covers 155 panels.
- `results/current_panels.md` was stale at `18e25db` for 3L and S14C–E, which would have failed the pull request check. It is rebuilt.

## Please check

- csb327 Cy3 exposure differs between the genotypes. The Workflow 23 plan records why the comparison still holds
  (`hetko_exposure_check.py`, and the Cyp2e1-only rule, which never reads Cy3).
- Hormone arms have 3 to 6 mice. The aggregate correlations carry the result; do not quote per-gene counts from them.

## Still open

- The canonical `FigureS14A.pdf` still labels the C24 arm as C24:0
  ([correction note](../corrections/2026-12-17_c24_ceramide_arm_mislabelled.md)); regenerate it at the next Workflow 19 run.
- The letters of 3L and S14C–E are provisional until James places the panels.
