# Workflow 29 · Zonation score rebuilt without sex-biased markers

Figure 4A reports that testis-bearing mice have fewer pericentral hepatocyte
nuclei than ovary-bearing mice (median 0.48 versus 0.40 of nuclei,
p = 1.1 × 10⁻⁶). The zone of each nucleus comes from a UCell score built
from curated pericentral and periportal markers, and several of those markers
are themselves sex-biased in hepatocytes. A reviewer asked whether the shift
could come from the markers rather than from the zones. Workflow 29 rescores
every nucleus with marker sets that leave out sex-biased markers and repeats
the Figure 4A and Table S22 composition tests. The reviewer response cites
this rescoring.

Run [Workflow 29](../../scripts/workflows/29_zonation_sex_neutral_markers.R) from the repository root.

## Inputs

- `data/RNA/zonation/current/Zonation_Genes.csv`: the curated marker list;
  35 pericentral or periportal markers are in the count layer.
- `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv`:
  the Workflow 02 hepatocyte fit, Testes vs Ovaries, which decides which markers
  are sex-biased (BH FDR < 0.05).
- `$FCGL_ROOT/fcg_sci/pcppheps_score.rds`: the scored FCG hepatocyte object
  (280,620 nuclei, 43 mice; 2.7 GB). It is a local input and is not in the
  repository. The workflow needs about 40 GB of memory and 20 minutes.

## Method

The score is rebuilt exactly as published
(`scripts/workflows/00c_gdx_zonation_preprocessing.R`; replay in
`scripts/reports/cohort_panels_fcg.R::fcg_reduced_marker_scores`):

- markers detected in 5–95% of hepatocyte nuclei are kept;
- UCell with maxRank = 1659, the median number of genes detected per nucleus;
- a nucleus is scorable when at least one kept pericentral and one kept
  periportal marker are detected;
- score = scale(pericentral UCell) − scale(periportal UCell) over all nuclei,
  and a nucleus is pericentral when its score is above 0.

The rebuilt published score is checked against the stored per-nucleus score
and must match exactly. All marker sets are scored in one UCell call, so the
ranks are shared. Per mouse, the pericentral fraction is computed with all
hepatocyte nuclei as the denominator (Figure 4A) and with assigned nuclei as the
denominator (Table S22), and the groups are compared with a two-sided Wilcoxon
test (21 ovary-bearing, 22 testis-bearing mice).

| Marker set | Markers (PC / PP) | Definition |
| --- | --- | --- |
| `published30` | 13 / 17 | The published score: 30 of 35 pass the detection filter |
| `all35_nofilter` | 16 / 19 | All 35 candidates, no detection filter |
| `neutralWF02_filtered` | 6 / 13 | The 22 markers not sex-biased in Workflow 02 (FDR ≥ 0.05), 19 after the filter. Primary sensitivity, cited in the reviewer response |
| `neutral20_filtered` | 6 / 11 | A hand-curated list of 20 markers without known sex bias, filtered |
| `neutral20_all` | 7 / 13 | The same 20 markers without the filter |

## Results

12 December 2026 run;
`results/current/05_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/`.

| Marker set | PC fraction, all nuclei (F vs M) | p | PC fraction, assigned (F vs M) | p |
| --- | --- | --- | --- | --- |
| `published30` | 0.479 vs 0.397 | 1.1 × 10⁻⁶ | 0.529 vs 0.488 | 0.0030 |
| `all35_nofilter` | 0.481 vs 0.416 | 1.5 × 10⁻⁵ | 0.524 vs 0.495 | 0.018 |
| `neutralWF02_filtered` | 0.428 vs 0.389 | 0.32 | 0.531 vs 0.520 | 0.91 |
| `neutral20_filtered` | 0.422 vs 0.378 | 0.047 | 0.537 vs 0.517 | 0.43 |
| `neutral20_all` | 0.433 vs 0.391 | 0.14 | 0.543 vs 0.529 | 0.69 |

With sex-neutral markers only, the pericentral shift is not significant. The
workflow stops unless the cited values (published p = 1.1 × 10⁻⁶; neutral
set 6 PC / 13 PP, 0.43 vs 0.39, p = 0.32; 0.53 vs 0.52, p = 0.91) reproduce.

## Outputs

`tables/marker_sets.csv` (each marker's zone, detection, Workflow 02 effect and
set membership), `tables/rescore_summary.csv` (one row per marker set),
`tables/per_mouse_composition.csv` (counts and fractions per mouse and set),
`tables/published_score_rebuild_audit.csv`, `input_provenance.csv` and
`session_info.txt`.
