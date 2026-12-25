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
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/`.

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

## Second step · chromosomal sex (Figure S19D)

Added 25 December 2026. Figure 4A, Table S22 and the rescoring above all test
the pericentral share against **gonadal** sex. In a Four Core Genotypes cohort
the same per-mouse measure can be tested against **chromosomal** sex, and until
this step no such test was saved anywhere in the repository — the one
composition measure Figure 4 leads with was tested only against gonad, in a
paper whose argument is that the two can be separated.

```sh
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --chromosomal-sex --validate-only
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --chromosomal-sex --output=results/runs/workflow29_chromosomal_sex_DATE
```

The step is light: it reads `tables/per_mouse_composition.csv` and
`tables/rescore_summary.csv` from the published directory above, plus the
`allosome_type` column of `data/cohorts/fcg/sci_metadata.csv`, and runs in
seconds with no local object. All 43 mice join on the sequencing name with no
conflict between the two gonad columns, and the cells hold XXO 10, XYO 11,
XXT 11 and XYT 11 (the five XYT-WT mice of the metadata are not scored here).
**Re-run it after any re-run of the heavy step**, because it consumes that
step's saved table.

The model is the house Four Core Genotypes design of
[Workflow 18](18_fcg_gonad_chromosome.md): `~ gonad * chromosome` with sum
contrasts, read out as contrasts over the four cell means so that neither
factor is weighted by the other's cell sizes. Workflow 18 fits it with limma
because it has 20,000 features at once; one composition measure per mouse needs
no moderation, so the same design is fitted by `lm` and the same five contrasts
are reported — gonad, chromosome, interaction, gonad within XX and gonad within
XY — with the two chromosome simple effects added, because chromosome is the
term in question here. The cell-mean contrasts are asserted against the
sum-coded fit. Every score and every normalisation is tested (`pc_all`,
`pp_all`, `pc_assigned`, `assignable`), and each main effect also carries its
marginal Wilcoxon, which for gonad must reproduce `rescore_summary.csv` exactly;
the run stops if it does not, so a stale input fails loudly.

Published score, pericentral fraction of all hepatocyte nuclei (the measure
Figure 4A leads with), in percentage points:

| Term | Effect | 95% CI | p | 80% power at |
| --- | --- | --- | --- | --- |
| Gonad (testes − ovaries) | −6.86 | −9.14 to −4.56 | 4.4 × 10⁻⁷ | 3.25 |
| Chromosome (XY − XX) | +1.41 | −0.88 to +3.70 | 0.219 | 3.25 |
| Gonad × chromosome | −0.17 | −4.75 to +4.41 | 0.940 | 6.51 |

With 10–11 mice per cell this is a weak null and must be reported as one: the
design could have found a chromosomal effect of 3.3 percentage points at 80%
power, so the data bound a chromosomal contribution below about half the
gonadal effect rather than exclude one. The same null holds under the sex-neutral
score (+0.58 pp, p = 0.76), on the periportal share and on the assigned-nucleus
denominator; `tables/chromosomal_sex_tests.csv` carries all of them.

Outputs, published to
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_chromosomal_sex/`:
`tables/chromosomal_sex_tests.csv` (one row per score, metric and contrast, with
the estimate, its confidence interval, t, p, the marginal Wilcoxon and the
effect detectable at 80% power), `tables/chromosomal_sex_cell_means.csv`,
`tables/chromosomal_sex_per_mouse.csv` (the panel's source data),
`panels/FigureS19D.pdf` (canonical copy
`results/figure_panels/FigureS19/FigureS19D.pdf`), `input_provenance.csv` and
`session_info.txt`.

## Third step · nuclear ploidy (Figure S19E)

Added 25 December 2026. Figure 4A counts nuclei. Goldfarb et al. 2022 note that
binucleated hepatocytes are more common in female liver, so counting nuclei could
inflate the female pericentral share. That needs 2n nuclei to be the more
pericentral ones. This step tests it in nuclei sorted by DNA content from eight
standard-diet livers ([Workflow 00g](00g_ploidy_sorted_preprocessing.md)).

```sh
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --nuclear-ploidy --validate-only
Rscript scripts/workflows/29_zonation_sex_neutral_markers.R --nuclear-ploidy --output=results/runs/workflow29_nuclear_ploidy_DATE
```

It reads the per-nucleus calls in `data/cohorts/ploidy_sorted/`, those of the
standard-diet arm in `data/cohorts/cf453/reprocessed/`, and the gonadal estimate
of the second step. The animal is the replicate: 4n against 2n is a paired
t-test, female against male a Welch t-test.

| Comparison, pericentral share of all hepatocyte nuclei | Means | Difference (95% CI) | p |
| --- | --- | --- | --- |
| 4n against 2n, eight animals | 0.577, 0.288 | +0.289 (+0.243 to +0.336) | 1.6 × 10⁻⁶ |
| the same, thinned to equal depth | 0.572, 0.282 | +0.291 (+0.244 to +0.337) | 1.6 × 10⁻⁶ |
| the same, each fraction scored on its own | 0.510, 0.323 | +0.188 (+0.122 to +0.253) | 2.6 × 10⁻⁴ |
| female against male, 2n nuclei | 0.344, 0.232 | +0.112 (+0.006 to +0.217) | 0.041 (0.062 at equal depth) |
| female against male, 4n nuclei | 0.589, 0.566 | +0.023 (−0.078 to +0.124) | 0.59 |
| female against male, unsorted nuclei, same eight animals | 0.428, 0.472 | −0.043 (−0.151 to +0.065) | 0.35 |
| female against male, unsorted nuclei, all 14 standard-diet mice | 0.452, 0.473 | −0.021 (−0.083 to +0.040) | 0.46 |

- 4n nuclei are the more pericentral ones in all eight animals and in each of five
  UMI strata (+0.202 to +0.357). They are also assigned more often (0.889 against
  0.643); among assigned nuclei the difference is +0.194 (p = 0.0036). Scored
  within each fraction the assigned share is no test, because that scoring centres
  both fractions on the same value.
- If this difference held in the Four Core Genotypes cohort, female livers would
  need 24 percentage points more 4n nuclei (20 to 28 over the interval) for ploidy
  alone to give the 6.9 points of Figure S19D.
- The sort measures nuclear ploidy, not binucleation; Workflow 44 counts
  binucleated cells. The fractions were loaded separately, so the 2n:4n
  composition of the liver cannot be read from them.
- Four animals per sex cannot retest Figure 4A. The female excess in 2n nuclei is
  uncorrected and shrinks at equal depth.
- `scripts/reports/cf453_unsorted_zonation_reference.R` rescored the eight animals
  alone, on the earlier hepatocyte labels, and gives 0.449 against 0.484
  (p = 0.45). The table above uses the zonal calls the paper uses for this cohort.

Outputs, published to
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_nuclear_ploidy/`:
`tables/nuclear_ploidy_per_mouse.csv` (the panel's source data),
`tables/nuclear_ploidy_tests.csv`, `tables/nuclear_ploidy_by_depth.csv`,
`tables/nuclear_ploidy_composition_needed.csv`, `panels/FigureS19E.pdf` (canonical
copy `results/figure_panels/FigureS19/FigureS19E.pdf`), `input_provenance.csv` and
`session_info.txt`.
