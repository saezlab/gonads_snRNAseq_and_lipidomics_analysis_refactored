# Workflow 44 · Xenium hepatocytes counted as cells and as nuclei

**Script:** `scripts/workflows/44_xenium_cell_vs_nucleus.py`\
**Environment:** `scripts/core/xenium/environment.yml` (the Workflow 10 environment)\
**Purpose:** Measure how much binucleation inflates a nucleus-based pericentral proportion,
by counting the same Xenium hepatocytes both ways.

**Runtime status:** Executable. Verified run 25 December 2026: 21 s, one core, 2.3 GB.

## Why

Goldfarb et al. 2022 (Endocrinology 163(7):bqac059) report the same direction we do — a
higher pericentral share in female liver — and offer an alternative reading of it in their
Discussion: binucleated hepatocytes are more prevalent in female liver and "would
consequently increase pericentral nuclei counts in females". The argument only works
because single-**nucleus** counting lets one binucleated cell contribute two counts.

Xenium is the one assay in the paper that resolves cells. Workflow 10 merges touching
nuclei of the same hepatocyte type into one cell, so the same hepatocytes can be counted
both ways from one object, and the difference between the two counts is the direct estimate
of the artefact Goldfarb propose.

A reviewer asking the Goldfarb question is answered from here. **The second step, the marker
audit, answers a different and sharper question, and it does not go our way** — see below.

## Cohort

The 10 wild-type C57BL/6J mice of the S-BIAD3448 tissue microarray, one liver core per
mouse, five female and five male. **This is not the 43 Four Core Genotypes mice of Figure S14G**,
and sex here confounds gonadal with chromosomal sex. Nothing in this workflow is a
re-analysis of Figure S14G, and it must never be presented as one.

**The replicate unit is the mouse, never the cell.** Treating nuclei as replicates is the
flaw this workflow exists to test, so every contrast is computed per core first and compared
across the ten cores: 5 against 5, by Welch *t* with an exact Wilcoxon alongside.

## Inputs

- `--bundle`: the S-BIAD3448 bundle Workflow 10 reads (`cell_feature_matrix.h5`,
  `cells.csv.gz`, `nucleus_boundaries.csv.gz`). Fetch it with
  `python -s scripts/workflows/10_xenium_analysis.py --fetch=DIR`.
- `support/FCGL_Xenium_Panel.csv` and the frozen annotation
  `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/cell_type_annotations.csv`,
  through Workflow 10.
- `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv`
  (Workflow 02, Testes vs Ovaries in hepatocytes) — which markers are sex-biased.
- `results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_sex_neutral_markers/tables/marker_sets.csv`
  (Workflow 29) — the snRNA-seq zonation score's own marker list.

The geometry is **not** reimplemented: `touching_nucleus_pairs()`, `merge_plan()`,
`marker_genes()`, `marker_filtered_cells()`, `load_counts()` and `assign_cores()` are
imported from `scripts/workflows/10_xenium_analysis.py`, so the two workflows cannot drift.

## Method

1. **Nuclei.** Every kept nucleus (252,071) gets a row: its cell type from the annotated
   cell it belongs to — itself, or, for an absorbed partner, the merged cell that carries
   it — plus its core and sex from the microarray grid.
2. **Two definitions of a binucleated cell, run side by side, because their agreement is
   part of the evidence.**

   | Definition | Pairs | What it is |
   | --- | --- | --- |
   | `published` | 14,694 | The merge Workflow 10 applies: a candidate pair whose two nuclei carry the **same** hepatocyte annotation. Under-inclusive — a genuinely binucleated cell whose two nuclei were given different zone calls is not merged. |
   | `candidate` | 38,003 | Every component of exactly two touching nuclei with both nuclei kept, whatever their cell types. Over-inclusive — neighbouring cells of different types are counted in. |

   The truth is between them. Both are reported everywhere; neither is preferred.
3. **Weights.** A nucleus in a pair carries cell weight 0.5, so a pair is one cell and a
   mixed-type pair votes half to each type; the nucleus weight is 1 throughout. The
   published merge pairs two nuclei of one type, so 0.5 + 0.5 is one vote for that type and
   the scheme reduces to counting the merged cell once.
4. **Measures,** per core: the pericentral share of all hepatocytes (`Central` over all four
   hepatocyte classes, the denominator Figure S14G leads with), the portal share, and
   `Central / (Central + Portal)` (the assigned-only denominator of Table S22).
5. **Inflation** = the nucleus-counted value minus the cell-counted value, within core. This
   is the number the workflow exists to produce, and it is far better determined than the
   sex difference itself, because it is a paired comparison of two ways of counting the same
   objects in the same animals.
6. **Binucleation itself:** its frequency by sex, and its zonal bias (the per-core paired
   `Central` minus `Portal` binucleated rate). Goldfarb's explanation needs binucleation to
   be both female-biased **and** pericentrally enriched.
7. **Marker audit** (second step, same output tree). The Xenium zonation call is a Leiden
   clustering of the panel genes that are neither gonad-biased (`gdg`) nor X-inactivation
   (`xci`), hand-mapped to cell types — **a panel-design category filter, never a test of
   whether the retained markers are themselves sex-biased.** The audit supplies that test.

## Assertions

The run stops rather than moving a number the manuscript quotes. It asserts the Workflow 10
counts (253,169 nucleus outlines, 2 segmentation artefacts, 83,575 touching links, 38,160
components of exactly two, 253,169 cells in the bundle, 252,071 passing the marker filter,
38,003 pairs with both nuclei kept, 14,694 merged same-type hepatocyte pairs, 23,309 left
unmerged, 237,377 annotated cells, 138,665 hepatocytes, 129,741 female and 107,636 male
cells); that no kept nucleus falls outside the microarray grid; that **no candidate pair
crosses the female/male boundary**; that fewer than 0.5% of candidate pairs straddle two
cores (58 do, because adjacent cores of one column touch across a grid line — each nucleus
stays in its own core); that the zonation markers are the expected seven; and that every
value quoted in the manuscript and the reviewer letter reproduces to two decimal places.

## Results

25 December 2026 run, published to
`results/current/04_pericentral_and_periportal_hepatocyte_bias/xenium_cell_vs_nucleus/`.
All values are percentage points, female minus male, with 95% confidence intervals.

### The headline: how much does nucleus counting inflate the pericentral share?

| Measure | Definition | Cells | Nuclei | **Inflation** | 95% CI |
| --- | --- | --- | --- | --- | --- |
| Pericentral share of hepatocytes | `published` | +0.17 | −0.15 | **−0.32** | −0.53 to −0.10 |
| Pericentral share of hepatocytes | `candidate` | −0.03 | −0.15 | **−0.12** | −0.48 to +0.25 |
| Central / (Central + Portal) | `published` | +4.20 | +3.30 | **−0.90** | −1.31 to −0.49 |
| Central / (Central + Portal) | `candidate` | +3.71 | +3.30 | **−0.41** | −1.04 to +0.23 |

**The sign is negative under every definition: counting nuclei instead of cells makes
females look *less* pericentral, not more.** Pooled over both sexes the within-core shift is
−0.75 pp (CI −0.91 to −0.60) under `published` and −0.57 pp (−0.73 to −0.41) under
`candidate`. The magnitude is under one point against the 8.2-point gap Figure S14G reports
(median pericentral fraction 0.4793 female against 0.3974 male, Workflow 29).

### Goldfarb's two premises

- **More frequent in females?** Not established here. `published`: 10.88% against 10.16%,
  +0.71 pp (CI −0.84 to +2.27). `candidate`: 21.34% against 18.94%, +2.40 pp (CI −0.14 to
  +4.94). The design has 80% power at 1.95 and 3.25 pp, so a modest female excess is
  consistent with these data and cannot be claimed from them.
- **Pericentrally enriched? No — periportally.** Per-core paired `Central` minus `Portal`
  binucleated rate: **−8.47 pp (CI −10.35 to −6.60)** under `published`, **−6.15 pp (CI
  −7.89 to −4.42)** under `candidate`. It holds in each sex separately.

The second premise fails, so the mechanism does not transfer: in these data nucleus counting
inflates the **periportal** share (+0.66 pp, CI +0.23 to +1.10), not the pericentral one.

### What this cohort cannot do

5 against 5 gives 80% power at 6.60 pp on the pericentral share of hepatocytes and 9.30 pp
on `Central / (Central + Portal)`. **This cohort cannot test a sex difference of Figure S14G's
size and must not be offered as if it could.** Its pericentral share is flat (+0.17 pp, CI
−4.59 to +4.93); its portal share is not (−7.42 pp, CI −11.11 to −3.73, Welch p = 0.0017).
The hepatocyte classes themselves differ strongly between the sexes (`Other_hep` 33.4%
female against 19.6% male), so the all-hepatocyte denominator is not comparable between
them. The inflation estimate is unaffected by any of this, because it is a within-core
paired comparison and whatever bias the zonation call carries is identical in both arms and
cancels.

## Second step · the Xenium zonation call is not free of the marker problem

Figure S14G's pericentral fraction "depends in part on zonal markers that are themselves
sex-biased", which is why the paper does not interpret those proportions as a difference in
compartment size. Xenium counts cells, so it is free of binucleation. It is **not** free of
the marker problem.

Of the 17 genes the Xenium clustering was run on, seven carry hepatocyte zonation
information (expressed in hepatocytes and separating `Central` from `Portal`; both gates are
0.5 and both fall in a wide gap — the largest excluded gene reaches 0.494 against 2.442 for
the smallest included one, and the largest excluded Central−Portal difference is 0.344
against 0.878; both columns are in the table, so the call can be checked by eye).

| Gene | Zone in Xenium | Portal − Central | Workflow 02 FDR | Sex-biased |
| --- | --- | --- | --- | --- |
| **Cyp2e1** | Central-high | −0.96 | 0.0029 | **yes** |
| **Glul** | Central-high | −1.32 | 6.4 × 10⁻⁵ | **yes** |
| **Cyp2f2** | Portal-high | +3.04 | 3.9 × 10⁻¹¹ | **yes** |
| **Sds** | Portal-high | +2.66 | 0.027 | **yes** |
| Gls2 | Portal-high | +2.04 | 1.00 | no |
| Hal | Portal-high | +2.52 | 0.886 | no |
| Igfbp2 | Portal-high | +0.88 | 0.205 | no |

`Ar`, also in the clustering set, is sex-biased too (FDR 0.036) but barely differs between
the zones.

Two things follow, and both are uncomfortable.

1. **Cyp2e1, Glul, Cyp2f2 and Sds are, by name, four of the eleven `published30` markers
   Workflow 29 identified as the sex-biased markers that compromised the Figure S14G score.**
   This is not an analogous fault in a different medium; it is the same genes. The
   proportion is worse here, 4 of 7 against 11 of 30, because the panel carries so few
   zonation genes.
2. **The only two Central-high genes on the panel are `Cyp2e1` and `Glul`, and both are
   sex-biased.** Removing sex-biased markers the way Workflow 29 does leaves no pericentral
   marker at all, so the Workflow 29 sensitivity analysis has no Xenium counterpart — not
   because nobody ran it, but because it is not constructible from this panel.

**So the Xenium pericentral share by sex is not independent corroboration of zonal
composition and must not be cited as such.** The binucleation result above stands
regardless, for the reason given: it is an internal comparison of two ways of counting the
same classified objects.

The direction of the marker bias is also unhelpful. Aligning each gene's sex effect with its
zonation axis, the net push is of female cells toward `Central`, dominated by `Cyp2f2`,
which is male-biased and the strongest periportal anchor. That is an inference from a linear
alignment over a nonlinear clustering, not a measurement, and no attempt is made to quantify
how much of the composition difference is marker-driven — with two pericentral markers, both
compromised, it cannot be done cleanly.

## Outputs

All under `--output`, which must be new or empty; `--promote` copies them into
`results/current/04_pericentral_and_periportal_hepatocyte_bias/xenium_cell_vs_nucleus/`.

| Path | Content |
| --- | --- |
| `xenium_cell_vs_nucleus_statistics.csv` | Every number quoted in the manuscript and the reviewer letter |
| `tables/per_core_measures.csv` | One row per core: counts, and every measure under all three weightings |
| `tables/sex_tests.csv` | Female against male per measure, counting and definition, with CI, Welch and exact Wilcoxon p, pooled SD and the effect detectable at 80% power |
| `tables/inflation.csv` | The within-core nucleus-minus-cell shift, all cores and each sex |
| `tables/binucleation_by_zone.csv` | The paired `Central` − `Portal` binucleated rate |
| `tables/zonation_marker_sex_bias.csv` | The 17 clustering genes, their zonation direction and their sex bias |
| `checks/pair_accounting.csv` | Every asserted count |
| `run_info.json` | Input SHA-256, run time, peak memory and package versions |

## Commands

```bash
conda activate fcgl-xenium
python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=XENIUM_DIR --validate-only
python -s scripts/workflows/44_xenium_cell_vs_nucleus.py --bundle=XENIUM_DIR \
  --output=results/runs/workflow44_cellvsnucleus_DATE [--promote]
```

## Limitations

- The cell-type annotation is frozen, as in Workflow 10. A rerun checks it against the
  nucleus geometry and the merge rule but does not re-derive it, and the hand mapping of 48
  Leiden clusters to 9 cell types does not reproduce across library versions.
- Neither definition of a binucleated cell is right. `published` requires both nuclei to
  carry the same annotation, which the largest hepatocyte class satisfies most easily;
  `candidate` counts neighbouring cells of different types as one. The case rests on their
  agreeing, not on either alone.
- The periportal enrichment of binucleation is not explained by denser nuclear packing:
  median nearest-neighbour hepatocyte distance is near-identical by zone (female 12.55 µm
  pericentral against 12.59 µm periportal) and does not correlate with the pairing rate
  across the 40 core × zone cells (r = −0.015, p = 0.93). That check was made during the
  investigation and is not part of the run.
- Each core is taken to be one mouse, on the strength of the design recorded in
  `docs/manuscript_index.json` and `docs/workflow_dependencies.json` ("one liver per core",
  "five female and five male wild-type livers"). If any cores came from the same animal
  every interval here is optimistic.
- No figure panel is drawn, by decision on 25 December 2026: a panel showing the Xenium sex
  difference would invite the question of why it is flat, which is a worse conversation than
  the one the workflow closes.
