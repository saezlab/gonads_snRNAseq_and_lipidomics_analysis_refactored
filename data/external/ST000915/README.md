# ST000915 — human liver lipidomics across the NAFLD spectrum

Metabolomics Workbench study ST000915, project PR000633, DOI
10.21228/M8V961, LIPID MAPS (Fahy). Six analyses AN001485–AN001490, fetched as
mwTab text. The Workbench REST API returned empty bodies throughout, so the
files came from `data/study_textformat_view.php` with an explicit `ANALYSIS_ID`.

Minimal derived slice, so that nothing quotable in
`results/revision_controls/task14_human_fig6/` depends on a file outside this
repository. Built by `scripts/workflows/47_human_fig6_support.R --stage=slice`
from downloads that are **not** copied here. Every file is a CSV (plain or
gzipped), none is an RDS and none exceeds 50,000,000 bytes.

| File | Content |
| --- | --- |
| `st000915_lipid_matrix.csv` | 542 named species x 88 samples, with the source analysis, the reported units (`pmol/mg`, except AN001486 in `nmol/mg`) and the harmonised mouse lipid class. Missing values are left missing. |
| `st000915_samples.csv` | 88 samples: diagnosis (Normal 31, Steatosis 17, NASH 20, Cirrhosis 20), sex, BMI, ethnicity, age, AST, ALT. Per-sample sex is published in the mwTab `SUBJECT_SAMPLE_FACTORS` `GENDER` field and is used as published; nothing is imputed. |

Class harmonisation follows `scripts/core/lipid_classes.R` and the fixed rules in
`docs/workflow_plans/47_human_fig6_support.md` section 3.4: notably GlcCer and
GalCer are dropped as isomer-resolved duplicates of HexCer, and the eicosanoids,
dolichols, 1-deoxyceramides and free sphingoid bases are dropped because they
have no counterpart class in the mouse lipidome.

The human liver transcriptomes these lipidomes are compared with are a separate
study, in [`../GSE202379/`](../GSE202379/). Cite both accessions when any of the
comparison is quoted.
