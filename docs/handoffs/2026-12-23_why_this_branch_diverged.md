# Why this branch diverged so far — 23 December 2026

Read this before the diff. Pull request #7 is now **197 commits and 1,345
changed files** ahead of its base `james/first-submission-style`; against `main`
(`71613a8`, 17 December) the branch is 333 commits and 2,132 files. That is not
a reorganisation and not a style pass. **One defect in how lipids were counted and
matched forced every lipid-touching analysis in the paper to be re-run**, and
everything downstream of a lipid moved with it.

## The defect

Found 21 December 2026, present on `main` since the first submission. Full note
with the evidence:
[2026-12-21_duplicate_lipid_features.md](../corrections/2026-12-21_duplicate_lipid_features.md).

1. **We were counting the same lipid more than once.** The facility's curated
   exports carry one row per lipid *name*, and one compound can appear under
   several names — `DG 34:1` as `[M+Na]+` and `DG 16:0_18:1` as `[M+NH4]+`,
   0.01 min apart, are one peak counted twice. Of the 1,254 rows in the FCG
   liver matrix, 185 were duplicates of another row or not lipids. The matrix is
   now **1,069** features; the Western-diet matrix is **966**, not 1,129.
2. **We were matching lipids between experiments by name.** Names are not stable
   across runs. In each experiment 11–39 lipids shared a name with a *different*
   FCG peak, and 75–118 were the *same* peak under another name. Every
   cross-experiment statement in the paper — FCG versus Western diet, versus
   gonadectomy, versus the transfections, versus human plasma — was built on
   that join.

Neither problem is in the data. Peak detection, identification, normalisation
and the facility's names are untouched. What changed is how we collapse features
within an experiment ([Workflow 49](../workflow_plans/49_lipid_feature_dedup.md):
same molecular formula, co-eluting across ion modes and adducts, keep the highest
QC intensity) and how we match them between experiments
([Workflow 50](../workflow_plans/50_lipid_crosswalk.md): formula plus
LOWESS-corrected retention time against the FCG liver reference, ±0.10 min).

## What that cost

86 of those 333 commits are the deduplication and its consequences. The rest are
the revision itself — new reviewer-requested controls under
`results/revision_controls/`, the causal-modelling refits under
`results/causal_modelling/`, and the panel rebuilds those forced.

Two conclusions reversed, and both are now stated the other way round in the
manuscript:

| Result | Before | After |
| --- | --- | --- |
| *Cyp2d9* knockdown is specific to its own network | yes, p = 0.0012 | **no, p = 0.061** |
| *Cyp2b9* knockdown is specific to its own network | no, p = 0.095 | **yes, p = 0.0061** |

Everything else moved in magnitude but not in direction; the table of before and
after values is in the correction note. MOFA Factor 1 is the same factor
(|r| = 0.9997 with the earlier model) and the 173 zonation genes of Table S13 are
unchanged.

## How to check it without reading 333 commits

```sh
# the two new workflows, from the curated exports
python3 -I scripts/workflows/49_lipid_feature_dedup.py --output=results/runs/check_dedup
python3 -I scripts/workflows/50_lipid_crosswalk.py   --output=results/runs/check_crosswalk

# every repository-wide validator
PYTHONPATH=scripts/maintenance python3 scripts/maintenance/verify_repository_organization.py
PYTHONPATH=scripts/maintenance python3 scripts/maintenance/check_lipid_consumer_uniformity.py
PYTHONPATH=scripts/maintenance python3 scripts/maintenance/audit_github_readiness.py --strict
```

Workflow 49 reproduces its committed outputs byte for byte — **29 of 29 files,
re-run and compared on 23 December** — and Workflow 50 reproduces
`lipid_crosswalk.csv` identically under its pinned numpy/pandas/statsmodels.
That is the quickest way to satisfy yourself that the tables in `data/lipidomics/`
are the ones the figures were built from.

## It is not all smaller — what got stronger

The deduplication removed duplicate rows, which are *correlated* rows. Dropping
them loses a little power, and several numbers did shrink. But it also removed
the inflation they caused in every multiple-testing correction and in every
between-experiment join, and some results came out stronger for it:

| Result | Before | After |
| --- | --- | --- |
| *Cyp2b9* knockdown is specific to its own network | no, p = 0.095 | **yes, p = 0.0061** |
| Table S29 zonal-arm ULM tests significant | 456 of 865 | **494 of 865** |
| Western diet, lipids with a sex-by-diet effect q < 0.05 | 267 of 1,129 (23.6%) | **249 of 966 (25.8%)** |
| *Pnpla3* knockout, lipids with a sex effect at FDR 5% | 402 of 934 (43.0%) | **354 of 811 (43.6%)** |
| XX versus XO, correlation with FCG | 0.418 (698 lipids) | **0.420 (609 lipids)** |

The ether-lipid result of Figure S3C exists only because of this work: it needs
the human and mouse lipidomes matched by composition rather than by name. Ether
and plasmalogen species behave in the *opposite* direction to their diacyl
counterparts across the menopause (7 of 52 ether species higher after menopause
against 68 of 94 diacyl species of the same four headgroups, pooled Fisher
p = 3.1e-12), and not one of the 52 is both female-biased in mice and higher
after menopause.

## Where the old numbers survive on purpose

Three scripts still assert 1,254 features, and that is correct: they guard the
frozen MOFA input panel, which is a historical record of what was fitted, not a
current result. Changing them to 1,069 would make all three fail.

- `scripts/moon/ancillary/audit_direct_lipid_regulatory_mapping.py`
- `scripts/moon/ancillary/summarize_lipid_regulatory_coverage.py`
- `scripts/moon/ancillary/prepare_expanded_factor1_mapping.py`

Anything under `results/current/` is post-deduplication.

## Still open

Listed in full in the correction note's "Not covered by this fix". The two that
matter: Workflow 41 (internal-standard renormalisation) has not been re-run on
the deduplicated tables, and `data/metabolomics/lipidomic.RData` is still the
pre-deduplication 1,254 × 48 matrix — it is read only by two tests and by legacy
code, because `load_lipidomic_data()` defaults to the 1,069 matrix.
