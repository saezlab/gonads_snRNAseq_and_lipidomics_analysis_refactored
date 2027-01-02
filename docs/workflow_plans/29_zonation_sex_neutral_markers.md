# Workflow 29 · Zonation score rebuilt without sex-biased markers

Figure S14G reports that testis-bearing mice have fewer pericentral hepatocyte
nuclei than ovary-bearing mice (median 0.48 versus 0.40 of nuclei,
p = 1.1 × 10⁻⁶). The zone of each nucleus comes from a UCell score built
from curated pericentral and periportal markers, and several of those markers
are themselves sex-biased in hepatocytes. A reviewer asked whether the shift
could come from the markers rather than from the zones. Workflow 29 rescores
every nucleus with marker sets that leave out sex-biased markers and repeats
the Figure S14G and Table S22 composition tests. The reviewer response cites
this rescoring.

Run [Workflow 29](../../scripts/workflows/29_zonation_sex_neutral_markers.R) from the repository root.

## Inputs

- `data/RNA/zonation/current/Zonation_Genes.csv`: the curated marker list;
  35 pericentral or periportal markers are in the count layer.
- `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv`:
  the Workflow 02 hepatocyte fit, Testes vs Ovaries, which decides which markers
  are sex-biased (BH FDR < 0.05).
- `data/cohorts/fcg/zonation_marker_counts_per_nucleus.csv.gz` and
  `zonation_marker_ranks_per_nucleus.csv.gz`: the count of each candidate marker
  in the 280,620 hepatocyte nuclei of the 43 mice, and its rank among all genes
  of the nucleus. `scripts/maintenance/export_fcg_marker_nuclei.R` writes them
  from the scored object of Workflow 00b.
- `data/cohorts/fcg/zonation_score_per_nucleus.csv.gz`: the published score.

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
and must match exactly. All marker sets are scored from the same stored ranks. Per mouse, the pericentral fraction is computed with all
hepatocyte nuclei as the denominator (Figure S14G) and with assigned nuclei as the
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

## Second step · chromosomal sex

Added 25 December 2026. Figure S14G, Table S22 and the rescoring above all test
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
Figure S14G leads with), in percentage points:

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
`panels/chromosomal_sex_zone_share.pdf` (in no figure; copy
`results/figure_panels/_candidates/chromosomal_sex_zone_share.pdf`), `input_provenance.csv` and
`session_info.txt`.

## Third step · nuclear ploidy (Figure S14D)

Added 25 December 2026. Figure S14G counts nuclei. Goldfarb et al. 2022 note that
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

The main measure is the share of the zone-assigned nuclei, where pericentral and
periportal add up to 100%. The panel draws both. The shares of all hepatocyte
nuclei, unassigned included (the denominator of Figure S14G), are in the same table.

| 4n against 2n, paired within animal | Means (%) | Difference in points (95% CI) | p | Animals higher in 4n |
| --- | --- | --- | --- | --- |
| Pericentral, of assigned nuclei | 65.1, 45.7 | +19.4 (+8.7 to +30.2) | 0.0036 | 8 of 8 |
| the same, females | 66.1, 57.0 | +9.2 (−4.3 to +22.6) | 0.12 | 4 of 4 |
| the same, males | 64.1, 34.4 | +29.7 (+20.8 to +38.7) | 0.0018 | 4 of 4 |
| the same, thinned to equal depth | 69.0, 48.5 | +20.5 (+11.0 to +30.0) | 0.0014 | 8 of 8 |
| Periportal, of assigned nuclei | 34.9, 54.3 | −19.4 (−30.2 to −8.7) | 0.0036 | 0 of 8 |
| Pericentral, of all hepatocyte nuclei | 57.7, 28.8 | +28.9 (+24.3 to +33.6) | 1.6 × 10⁻⁶ | 8 of 8 |
| Periportal, of all hepatocyte nuclei | 31.2, 35.5 | −4.3 (−13.3 to +4.8) | 0.30 | 3 of 8 |
| Unassigned, of all hepatocyte nuclei | 11.1, 35.7 | −24.7 (−31.3 to −18.0) | 5.2 × 10⁻⁵ | 0 of 8 |

- **Most of the +28.9 points over all nuclei is assignment.** 2n nuclei are left
  without a zone more often than 4n nuclei (35.7% against 11.1%; at equal depth
  41.8% against 17.0%), and the periportal share does not differ significantly. Quote the assigned
  nuclei first and never the +28.9 without the unassigned share.
- In each of five UMI strata the assigned pericentral share is higher in 4n nuclei in
  all eight animals (+8.7 to +32.4 points on average). Above 1,000 UMIs their periportal share
  of all nuclei is lower in every animal (−6.2 to −20.9), although the thinned
  comparison gives −4.2 (p = 0.14).
- The difference is clear in males and smaller in females, where one animal shows
  none (+0.2 points) and the interval includes zero (p = 0.036 at equal depth). The sexes differ in it (−20.6 points,
  95% CI −33.4 to −7.7, p = 0.009).
- Among assigned 2n nuclei the female pericentral share is higher (57.0% against
  34.4%, p = 0.024); in 4n nuclei the sexes do not differ (66.1% against 64.1%,
  p = 0.69), nor in unsorted nuclei of the same animals (50.3% against 52.8%,
  p = 0.63) or of all 14 standard-diet mice (51.5% against 53.9%, p = 0.43).
- Scored within each fraction the assigned share is no test (+6.3 points,
  p = 0.29), because that scoring centres both fractions on the same value.
- If the difference held in the Four Core Genotypes cohort, female livers would
  need 21 percentage points more 4n nuclei among the assigned nuclei (14 to 47
  over the interval) for ploidy alone to give the 4.1-point female excess on that
  measure (95% CI 1.3 to 7.0). On all hepatocyte nuclei it is 24 points (20 to
  28) for the 6.9-point excess. Both intervals carry the uncertainty of the
  4n − 2n difference only.
- **The cells next to the central vein are an exception.** Nuclei with high *Glul* (at
  least two counts at a depth of 1,000 UMIs) make up 5.6% of 2n and 2.8% of 4n
  hepatocyte nuclei (paired p = 0.0015, higher in 2n in seven of eight animals), and
  20.7% against 4.8% of the pericentral ones (p = 2.9 × 10⁻⁴, eight of eight). "4n
  nuclei are the more pericentral" holds for the pericentral zone as a whole, not for
  this layer. In a one-off check *Nkd1* and *Slc1a2* were also higher in 2n nuclei,
  *Axin2*, *Lgr5*, *Tbx3*, *Notum* and *Lect2* in 4n nuclei.
- The sort measures nuclear ploidy, not binucleation; Workflow 44 counts
  binucleated cells. Sorting was stopped per sample, so total nuclei per mouse are
  not comparable, and the wells per fraction were chosen (eight 2n, four 4n), so the
  sequenced 2n:4n share means nothing. The purity of the fractions is in the plan of
  Workflow 00g.
- Four animals per sex cannot retest Figure S14G; the sex tests are descriptive and
  uncorrected.
- `scripts/reports/cf453_unsorted_zonation_reference.R` rescored the eight animals
  alone, on the earlier hepatocyte labels, and gives 0.449 against 0.484 of all nuclei
  (p = 0.45). The table above uses the zonal calls the paper uses for this cohort.

Outputs, published to
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_nuclear_ploidy/`:
`tables/nuclear_ploidy_per_mouse.csv` (the panel's source data),
`tables/nuclear_ploidy_tests.csv`, `tables/nuclear_ploidy_by_depth.csv`,
`tables/nuclear_ploidy_composition_needed.csv`, `tables/nuclear_ploidy_glul.csv` and
`tables/nuclear_ploidy_glul_per_mouse.csv` (*Glul*-high nuclei), `panels/FigureS14D.pdf` (canonical
copy `results/figure_panels/FigureS14/FigureS14D.pdf`), `input_provenance.csv` and
`session_info.txt`.
