# Workflow 33 · Hormone replacement, sex-biased zonation and the gonadal programme

The hormone replacement arm of the gonadectomy cohort (csb177, 38 mice in eight
groups) reached the manuscript only as Figure S8C–D and Table S10: whole-hepatocyte
genes and whole-liver lipids. Its **zone-resolved** profiles were written by
[Workflow 00c](00c_gdx_zonation_preprocessing.md) as
`gdx_zonation_pseudobulks_score_8group.rds` and, until 17 December 2026, were read
by nothing. This workflow analyses them, and asks in addition whether the hormones
induce the Figure 2–3 regulatory programme and whether that induction is zonal.

Run [Workflow 33](../../scripts/workflows/33_gdx_hormone_zonation.R) from the repository root.

## Inputs

| Input | Content |
| --- | --- |
| `data/RNA/cell_type_counts/gdx_hormone_zonation/` | Paired pericentral/periportal pseudobulk counts, 76 profiles from 38 mice |
| `data/RNA/cell_type_counts/gdx_zonation/` | The same, for the 22 vehicle mice (44 profiles), which supply the two rule-B sham-versus-GDX rows |
| `data/RNA/cell_type_counts/gdx_hormone_cell_types/` | Whole-cell-type pseudobulk counts of the same mice, 190 profiles; only Hepatocytes are used |
| `results/current/05_…/supplementary_tables/TableS13_selected_zonation_genes.csv` | The 173 FCG sex-polarised zonation genes of Figure 5 (manuscript Table S27) |
| `results/current/02_…/pseudobulk/ttop_full_list.RData` | FCG hepatocyte gonadal sex fit, the reference programme |
| `results/current/03_…/mofa/main_model_RNA_lipid_weight.RData` | MOFA Factor 1 hepatocyte gene and TF weights |
| `support/TF_regulons.RData` | Regulons used by `run_tf_activity` |

Both transports are written and round-trip verified by
`scripts/maintenance/export_cell_type_counts.R`. They are a **different cohort**
from `gdx_cell_types`, which holds the 22 vehicle mice only; never substitute one
for the other.

## Method

- **Zonation fit.** edgeR `filterByExpr` on the 16 group × zone levels, TMM, then
  `voom` with `duplicateCorrelation` blocking on mouse (consensus 0.673), iterated
  once. 14,149 genes. Contrasts are differences of (pericentral − periportal)
  between groups, so a gene scores only if its *zonation* differs.
- **Restoration statistic**, as Figure S8C–D: over the genes with sex-biased
  zonation in the shams (FDR < 0.05), the Spearman ρ between each contrast's t and
  the sham zonation sex t, the percentage moving towards the male pattern, and the
  slope of the contrast logFC on the sham sex logFC (the fraction of the axis
  traversed, with a 95% interval).
- **Zonation amplitude.** Per group, the SD of the (pericentral − periportal) logFC
  over the 2,000 most zonated genes, and that profile's ρ with the sham males'.
  This separates loss of the *sex bias* from loss of zonation itself.
- **Figure 5 replication.** The 173 genes of Table S27, tested here. Table S27
  scores zonation periportal-minus-pericentral, the opposite polarity to this fit,
  so its `interaction_t` is negated; `hz_fig5` stops if that convention changes.
- **Programme induction.** The whole-hepatocyte eight-group fit (this refits
  Table S10a and is checked against its published 14,959 genes and 902 sham
  sex-biased genes), scored against MOFA Factor 1 gene weights, and decoupleR ULM
  TF activity scored against both the FCG gonadal sex TF profile and the Factor 1
  TF weights. Each is repeated on the group contrast taken **within** each zone.

## Results (run 17 December 2026; the two vehicle rows refitted 24 December 2026)

Sex-biased zonation in the shams: **57 genes** at FDR < 0.05 in the 38-mouse
hormone fit, **99 genes** in the 22-mouse vehicle fit.

The two sham-versus-gonadectomy rows are fitted on all 22 vehicle mice (rule B:
no hormone was intended for a vehicle animal, so a lost pump is no reason to drop
it; `docs/handoffs/2026-12-24_csb177_deposit_scope.md`). The four hormone rows keep
the 38 mice that still had a pump (rule A). **Each row's ρ is measured against the
sham sex axis of its own fit**, so no correlation crosses the two models; the
`fit` and `n_mice` columns of `zonation_restoration.csv` say which is which.

| Contrast | Fit | ρ with sham zonation sex bias | % towards male | Slope (95% CI) |
| --- | --- | --- | --- | --- |
| Male GDX vs sham | vehicle, 22 | −0.871 | 4.0 | −0.624 (−0.691, −0.558) |
| **Male GDX + T** | hormone, 38 | **+0.779** | **87.7** | +0.317 (0.256, 0.379) |
| Male GDX + E2 | hormone, 38 | +0.178 | 57.9 | +0.078 (0.010, 0.145) |
| Female GDX vs sham | vehicle, 22 | +0.409 | 72.7 | +0.084 (0.043, 0.124) |
| **Female GDX + T** | hormone, 38 | **+0.606** | **77.2** | +0.221 (0.150, 0.292) |
| Female GDX + E2 | hormone, 38 | +0.024 | 49.1 | +0.041 (−0.010, 0.092) |

Under the earlier single-fit version the two vehicle rows read −0.841 (1.8%) and
+0.446 (73.7%) on 57 genes; the hormone rows are byte-identical to that run.

Zonation amplitude is unchanged across all eight groups (SD 1.008–1.202), so
gonadectomy removes the sex-specific component without flattening zonation. This
agrees with the Figure 4B RNA-FISH result, where compartment proportions did not
differ between sham females and males.

The 173 Figure 5 genes, 160 of them expressed here, against the FCG interaction t:

| Contrast | ρ | % same direction | Binomial p |
| --- | --- | --- | --- |
| Sham sex axis | **+0.686** | 88.8 | 4.3 × 10⁻²⁵ |
| Male GDX | −0.513 | 23.1 | 5.5 × 10⁻¹² |
| **Male GDX + T** | **+0.594** | 86.2 | 9.8 × 10⁻²² |
| Male GDX + E2 | +0.079 | 58.8 | 0.033 |
| **Female GDX + T** | **+0.345** | 65.6 | 9.5 × 10⁻⁵ |
| Female GDX + E2 | +0.093 | 53.8 | 0.39 |

This is the first independent-cohort support for Figure 5, which otherwise rests on
the FCG mice alone, and it tests the manuscript's previously untested claim that
testosterone amplifies zonation-biased specialisation.

Programme induction (question 4), ρ with MOFA Factor 1 hepatocyte weights:

| Contrast | All hepatocytes | Pericentral | Periportal |
| --- | --- | --- | --- |
| Sham sex | +0.445 | +0.406 | +0.428 |
| Male GDX | −0.398 | −0.362 | −0.364 |
| **Male GDX + T** | **+0.242** | **+0.228** | **+0.212** |
| Male GDX + E2 | −0.097 | −0.110 | −0.108 |
| Female GDX + T | +0.110 | — | — |

TF activity (278 TFs), ρ with the FCG gonadal sex TF profile: sham sex +0.754 (an
independent replication of the Figure 2–3 programme), male GDX −0.698 (Workflow 27
gives −0.65 on the 22-mouse cohort), male GDX + T +0.202, male GDX + E2 −0.230.
Against the Factor 1 TF weights, male GDX + T is +0.285.

**The induction is not zonal.** Factor 1 agreement is the same in both zones, so the
result belongs with Figure 3 rather than Figure 5, and it is a separate layer from
the zonation restoration above.

## Vulnerabilities and notes for the text

- Group sizes are 3–6 mice (m_g_e 3; m_g_t, m_g_v, m_s_v 4). The aggregate
  correlations carry the result; per-gene calls in the hormone arms do not (1 gene
  at FDR < 0.05 in `zon_m_testo`, none in the other arms). Do not report per-gene
  counts from the hormone arms.
- The TF-level induction looks periportally weighted (male GDX + T: pericentral
  +0.095, periportal +0.290), but the difference between two correlations is not
  tested and the gene-level Factor 1 result shows no zonal difference. Do not claim
  a zonal difference in the programme.
- `zon_m_gdx` and `zon_f_gdx` share the sham group with the sham sex axis, so their
  |ρ| is inflated by shared noise. The hormone contrasts share no group with it and
  are the cleaner estimate — worth a Methods sentence if the GDX ρ is quoted.
- The bottom row of Figure 5 was rebuilt on 24 December 2026 and merged on 25 December 2026. James
  first asked for three panels ("ideally adding a third panel... We should start simple with the
  zonation equivalent of 1C and 2D"), then cut them to one: "delete 5I. think about how to make 5G
  and 5H less redundant (same X axis....)", "could we rotate the plots and stack them, such that
  there is a single right axis (FCG) and two bottom axes (GDX and GDX+T)", "and then put them in one
  panel G". The row is now **Figure 5G alone**: two scatters side by side, the FCG sex x zone
  interaction as one vertical axis and a zonation axis under each, GDX on the left and GDX + T on
  the right. `hz_side()` prepares one scatter and `hz_scatter()` puts the pair on a page.
- Four further changes the same evening, after James saw it ("5g definitely going in right
  direction"): the shared FCG axis moved from the **right to the left**, where every other axis of
  the paper sits; the axis titles came down from 9 pt to **8 pt**, the top of the first-submission
  band, and the y title from three lines to **one** (128.7 pt against a 145.5 pt axis); the PC/PP
  colour key moved to the **bottom left corner, on the x-axis title's own line**, which gave the
  band it used to occupy back to the data (he asked for the right corner, looked at it, and said
  "pls move colour key to bottom left instead"); and the page grew **20% taller, 340 x 186 pt**,
  which is the height at which the two plots come out square (147.2 x 145.5 pt). Square matters here because
  the vertical axis spans 30 t-units and the horizontal 11.6, so the 155 pt page drew one horizontal
  t-unit 3.6x the length of one vertical one. Two `stopifnot()` tests hold the new geometry: the
  rotated y title must be shorter than the axis it is rotated against, and the centred x-axis title
  and the left-aligned key must clear each other, both measured with `systemfonts::string_width()`.
- Later the same day the page became the **slot the artwork gives the link, 328 x 179 pt**
  (`HZ_SLOT_5G_PT`, from `results/figure_panels/main_figure_layout.csv`). `FCGL_Fig5.ai` placed 5G
  at 96.417%, so the 340 x 186 pt page printed 327.82 x 179.34 pt and the 8 pt type printed at
  7.71 pt: the artwork, not this script, was setting the type size. Asked whether to redraw at slot
  size or let the artwork scale, James said "redraw" ("the key is to have >7pt font and sufficient
  white space between panels"). The panel now occupies the same region of the artboard at 100%, the
  type prints at the 8 pt set here, and the two plots come to about 141 x 138 pt, still square to
  2%. The y title keeps its one line: 128.7 pt against an axis of about 138 pt.
- The restoration summary that was 5G, then 5I, is **no longer a panel**. Its numbers stay in
  `zonation_restoration.csv` and Table S10c, and the same restoration statistic is drawn for the
  whole-hepatocyte and lipid arms in Figures S8C-D.
- The two sides share the FCG scale, which is one per-gene value from the FCG cohort, but they do
  **not** share a gene set: 153 of the Figure 5 genes are testable in the rule-B vehicle fit and 160
  in the rule-A hormone fit. `hz_fig5()` is therefore run twice, the per-gene tables stay apart
  because the two fits do not carry the same contrasts, nothing is correlated across the two models,
  and the figure legend has to give both counts.
- The horizontal range is shared between the two sides so the clouds can be read against each other,
  and it is taken from the data, never from the outermost tick: three genes lie outside -4..6 and a
  limit set to the breaks would drop them silently.
- "GDX + GR" in James's message of 24 December is read as gonadal hormone REPLACEMENT in general.
  The cohort has a testosterone and an estradiol arm and no growth-hormone or glucocorticoid arm, so
  there is nothing else "GR" could name here; the panel draws the testosterone arm, which restores.
- `zonation_restoration.csv` carries arms from **two fits**. The statistic means the same thing in
  each (ρ with that fit's own sham zonation sex axis), but the gene set behind it does not: 99 genes
  for the vehicle arms, 57 for the hormone arms. If a Methods sentence is wanted it is this one, and
  it belongs with the rule A / rule B sentences already agreed.
- `hz_fig5`, `hz_amplitude` and `hz_programme` are hormone questions and stay on
  the 38-mouse fit entirely, including their `zon_m_gdx` and `zon_f_gdx` rows,
  which are therefore **not** the `zonation_restoration.csv` numbers. Only that table carries the
  rule-B values; Figure 5G's left-hand scatter reads its own `hz_fig5()` run on the vehicle fit,
  published as `fig5_zonation_genes_vehicle.csv`.
- `HZ_REGRESSION` holds this run's own values, not values the documents cite. If the
  fit changes, update it, this plan and `docs/corrections/` together.

## Rerun and outputs

```sh
Rscript scripts/workflows/33_gdx_hormone_zonation.R --validate-only
Rscript scripts/workflows/33_gdx_hormone_zonation.R --output=results/runs/workflow33_hormone_zonation_DATE
```

Runs in about 3 minutes. Packages: edgeR, limma, decoupleR, ggplot2, digest.
`--no-panels` skips the figure output. Outputs under `tables/`:
`TableS10c_hormone_replacement_zonation.csv`, `zonation_restoration.csv`,
`zonation_restoration_per_mouse.csv` (the dots of the summary panel retired on 25 December 2026, added 21 December 2026: each treated mouse's
PC − PP voom log-CPM minus the comparison group's mean, Spearman with the sham sex axis t over the same
sham sex-biased genes; the other ten tables are byte-identical to the 17 December run),
`zonation_amplitude.csv`, `fig5_zonation_replication.csv` (both fits, each row naming its own),
`fig5_zonation_genes.csv`, `fig5_zonation_genes_vehicle.csv`,
`hormone_zonation_statistics.csv`, `hormone_zonation_regression_values.csv`,
`programme_factor1.csv`, `programme_tf_activity.csv`, `programme_tf_scores.csv`;
plus `panels/Figure5G.pdf`, `panels/FigureS8E.pdf`,
`input_provenance.csv` and `session_info.txt`. The 17 December 2026 run is published
at `results/current/05_sex_polarised_zonation_gene_lipid_interactions/hormone_zonation/`.
