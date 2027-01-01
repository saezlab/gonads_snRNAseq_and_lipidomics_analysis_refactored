# Workflow 19 · Nucleus, follow-up cohort, assay and published lipid panels

[Workflow 19](../../scripts/workflows/19_manuscript_cohort_panels.R) is the entry
point for the December collaborator handoffs, local assays, liver binding-site
overlap and published lipidome comparisons. Run it from the repository root.
Each cohort is independent. Select particular panels with `--panels=CSV` and
set an input filename explicitly with the corresponding `--KEY=PATH`.
Use `--validate-only` for the same input and numerical checks in memory or
`--output=FRESH_DIRECTORY` for a render. The output contains section-organized
PDF panels, plotted source CSVs, supplementary tables,
input SHA-256 values, and R session information. Sorted-fraction mode renders
S15A when the executed RNA fit is supplied and exports the S15E lipid source data; its
4G and S15G panels read committed tables only and need no handoff archive.

The five subdirectories of `../James_code_base/for_aurelien_20261204` supply
the production handoff. The [handoff manifest](../provenance/james_cohort_inputs_20261204.csv)
records the input filenames, byte counts, SHA-256 values and roles. Each run also
records the exact repository references it read. Keep the scored objects and
nucleus-level inputs in the local handoff directory.

## FCG all-nucleus QC and cell types

[S3A–D](../../results/current_panels.md#figs3a),
[S3E](../../results/current_panels.md#figs3e),
[S3F](../../results/current_panels.md#figs3f),
[S3G](../../results/current_panels.md#figs3g) and
[S3H](../../results/current_panels.md#figs3h) belong to
**Sexual dimorphism in hepatocyte gene expression is driven by gonadal sex**.
`--cohort=atlas` reads compact exports of the annotated FCG object written by
[`00b_fcg_nucleus_exports.R`](00b_fcg_zonation_preprocessing.md#nucleus-exports-for-workflow-19).
James's `figure_s4.R`, `figure_s5.R` and `figure_s6.R` supply the panel rules.
The exported mouse, gonad and chromosome labels are checked against the released
roster in `data/Suppl_Table_1_OverviewData.xlsx` and `data/RNA/meta_data_df.csv`.

| Filename under `--input` | Override | Use |
| --- | --- | --- |
| `fcg_all_nuclei.csv.gz` | `--nuclei` | One row per nucleus: mouse, group, cell type, recorded UMIs and genes, % mitochondrial reads, Xist and summed Y-linked counts, unintegrated UMAP |
| `genes_Y.csv` | `--genes` | The 18 Y-linked genes summed for S3E (chrY without Sry and Erdr1y) |
| `FigS3G_celltype_markers.csv` | `--markers` | FindAllMarkers on the annotated cell types of the 43 FCG mice |
| `fcg_marker_expression_by_mouse.csv.gz` | `--expression` | Per candidate marker, mouse and cell type: nuclei, nuclei with expression and summed expm1 of the normalised data |

The object holds 466,412 nuclei from 48 mice. The 46,506 nuclei of the five
XYT-WT reference males are left out, so every panel uses the 419,906 nuclei of
the 43 FCG mice, the number given in the Results.

- S3A–D take one value per mouse: the median recorded UMIs, median genes and
  median % mitochondrial reads per nucleus, and the number of nuclei. The
  recorded `nCount_RNA` and `nFeature_RNA` predate the filtering of the count
  matrix to 20,123 genes, which keeps a median 88.6% of each nucleus's UMIs.
  `figure_s4.R` plotted the recorded values and `PercentageFeatureSet` divides
  the 13 mt- genes by them, so both are kept. The median mitochondrial fraction
  is 0 in 39 of 43 mice and at most 0.04%.
- S3E sums the Xist and Y-linked counts of each mouse. The replay requires the
  XX and XY mice to separate completely: XX mice have at least 21,060 Xist and
  at most 1,203 Y-linked counts, XY mice at most 117 and at least 10,625.
- S3F draws every nucleus in a fixed random order on the unintegrated UMAP.
- S3G takes the five markers per cell type with the largest average log2 fold
  change among those with log2 fold change above 1 and detection in at least half
  of the cell type (710 candidates, 25 genes). The markers are FindAllMarkers on
  the 43 FCG mice with `figure_s5.R`'s settings (at most 10,000 nuclei per cell
  type). `figure_s5.R` ran it on all 466,412 nuclei; that selects the same 25
  genes, with Nrxn1, Nr1h5 and Bmp5 in a different order among the stellate-cell
  markers. The dots are computed from the 43 FCG mice. Dot size is the percentage of
  nuclei with expression and the fill is `Seurat::DotPlot`'s scaled log mean,
  clipped at ±2.5. The exporter checks its summed values against
  `Seurat::DotPlot` to within 1e-10.
- S3H pools nuclei within gonadal and within chromosomal sex and also exports
  per-mouse proportions.

`fcg_atlas_immune_proportion.csv` checks the Results statement that gonadal
females have a 32% higher immune proportion. `figure_s6.R` computed it as the
ratio of per-mouse medians over all 48 mice, giving 32.2%. Over the 43 FCG mice
the same statistic is 32.8% (14.2% versus 10.7%; two-sided Wilcoxon p = 8.2e-05,
21 female and 22 male mice). The mean of per-mouse proportions gives 34.0% and
pooled nuclei 36.6%. James's scripts also drew S3F, S3G and S3H on all 466,412
nuclei. The replay uses the 43 FCG mice for every panel.

```sh
Rscript scripts/workflows/00b_fcg_nucleus_exports.R --object=PATH/annotated.rds \
  --markers=PATH/FigS3G_celltype_markers.csv --genes-y=PATH/genes_Y.csv \
  --output=results/runs/fcg_nucleus_exports_20261209
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=atlas \
  --input=results/runs/fcg_nucleus_exports_20261209 --output=results/runs/fcg_atlas
```

The 9 December 2026 exports are hashed in
[`fcg_nucleus_exports_20261209.csv`](../provenance/fcg_nucleus_exports_20261209.csv).
Rendering needs no Seurat and under 1 GB of memory.

## FCG nuclei and executed marker sets

[S14G](../../results/current_panels.md#figs14g),
[S13B](../../results/current_panels.md#figs13b),
[S13A](../../results/current_panels.md#figs13a),
[S14A](../../results/current_panels.md#figs14a) and
[Table S22](../../results/current_panels.md#tables22) belong to
**Distinct gonadal sex biases in pericentral and periportal hepatocytes**.
James's `preprocessing_01_fcg_snrnaseq.R` supplies the scored nuclei.
His `figure_4.R`, `figure_s17.R`, `figure_s18.R` and `figure_s19.R` supply
the panel rules. Workflows [00](00_snrnaseq_preprocessing.md) and
[01](01_data_preparation_qc.md) document upstream preparation. The supplied
scored profiles are checked against the paired mouse roster used by
[Workflow 05](05_zonation_analysis.md) and [Workflow 17](17_expanded_marker_zonation_update.md).

| Filename under `--input` | Override | Use |
| --- | --- | --- |
| `zonation_score_per_nucleus.csv.gz` | `--scores` | The complete hepatocyte nucleus score export including ID, raw UCell scores, assignments, metadata and per-pole detection counts |
| `zonation_score_marker_detection.csv` | `--markers` | Detection fractions and executed marker-retention flags for the same FCG scoring run |
| `zonation_marker_counts_per_nucleus.csv.gz`, `zonation_marker_ranks_per_nucleus.csv.gz` | none | Counts of the 35 candidate markers and their ranks within each nucleus, for S13A and the marker-removal case in S14A |

- S14G divides each zone's count by **all** hepatocyte nuclei from that mouse.
  The exported tests compare gonadal groups per zone with two-sided
  Wilcoxon rank-sum tests. The lobule wedges that name the four rows were drawn in
  Illustrator until 23 December 2026 and are now part of the panel.
- S13B verifies the assignment from globally standardised PC and PP UCell scores.
  It uses only scorable nuclei for the histogram and separately counts unassigned nuclei.
- S13A takes the ten most zone-specific detected candidates per pole using
  average linear expression and the declared log ratio. The dot size is
  detection percentage and the colour is the within-gene scaled log mean.
  The plot uses both assigned zones and the repository plotting devices.
- S14A and Table S22 use **assigned** nuclei in the PC and PP denominators
  separately for each of James's nine rules. The top detected retained marker
  per pole is removed and both signatures are rescored in serial with UCell.
  The count layer validates the recorded detection fractions and per-nucleus
  marker counts. The filtered RNA count layer sets `maxRank` to 1,659. The
  original per-nucleus metadata provide `nCount_RNA` for the depth-quartile
  rules. Scores are calculated in batches and standardised across the full
  cohort. Table S22 includes the count-layer audit, per-mouse counts, assignment
  coverage, female-minus-male median PC difference, and two-sided Wilcoxon tests.

The FCG handoff contains 280,620 hepatocyte nuclei from 43 mice. The UCell rule
assigns 123,726 PC and 114,577 PP nuclei (84.9% overall). The older two-marker
rule assigns 188,776 (67.3%). The executed ledger has 35 present candidates and
30 markers retained at 5–95% detection. The 13 PC markers trace to Halpern (11),
Wei (1) and Lin (1). The 17 PP markers trace to Halpern (12), Wei (3), Lin (1)
and Hildebrandt (1). The draft's Halpern-only description needs revision for
FCG. Gsta3 and Cps1 are the markers removed in the S14A re-score. These checks
establish the executed FCG list. Other cohorts need their own marker ledgers.

Aggregating the supplied RNA counts by mouse and assigned zone reproduced
all 1,730,578 count entries in the frozen Workflow 05 transport across all
86 paired profiles. This connects the nucleus replays to the released
zonal fits.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg \
  --input=FCG_HANDOFF --panels=S14G,S13B --output=results/runs/fcg_nuclei
```

Omit `--panels` for the additional scored-object panels and Table S22.

## GDX hormone replacement

[S5C](../../results/current_panels.md#figs5c), [S5D](../../results/current_panels.md#figs5d)
and [Table S10](../../results/current_panels.md#tables10) accompany
**Sexual dimorphism in hepatocyte gene expression is driven by gonadal sex**
and the related hepatic lipid-homeostasis results. The new analysis uses
the eight-group csb177 branch of `preprocessing_02_gdx_snrnaseq.R` and Data
3–4 of `figure_s8.R`. Workflows [02](02_fcg_pseudobulk_analysis.md) and
[03](03_fcg_lipidomic_analysis.md) supply the historical vehicle-only context.

| Filename under `--input` | Override | Use |
| --- | --- | --- |
| `gdx_hormone_roster_44mice_pump_status.csv` | `--metadata` | Preferred mouse/group/pump roster with fitted inclusion flags. The fallback is `sci_metadata.xlsx`, sheet `metadata`. |
| `data/RNA/cell_type_counts/gdx_hormone_cell_types/counts.csv` (default) | `--rna` | S5C raw hepatocyte pseudobulk counts for the eight retained groups |
| `lipidomics_gdxhr_merged_38mice.csv` | `--lipids` | S5D source named species table. The original 44-mouse merged export also works with the confirmed roster. |

The six failed-pump exclusions leave group sizes 6, 6, 5, 6, 3, 4, 4 and 4
in order `f_g_e, f_g_t, f_g_v, f_s_v, m_g_e, m_g_t, m_g_v, m_s_v`.

**Two fits, one table.** Three of the seven contrasts —
`m_gdx_vs_sham`, `f_gdx_vs_sham` and `sham_sex` — compare vehicle animals only.
No hormone was intended for a vehicle mouse, so rule B keeps all 22 vehicle mice,
pump or no pump. Those three
rows of Tables S10a and S10b, and the two `GDX vs sham` rows of S5C–D, are fitted
on 22 mice; the four hormone contrasts keep rule A's 38. Every row carries `fit`
(`vehicle_22` or `hormone_38`) and `n_mice`. The lipid rule-B fit reads the same
Workflow 49 table, three columns wider. The gene rule-B fit cannot: the three
pumpless vehicle males are absent from the eight-group counts, so it reads
the tracked `data/RNA/cell_type_counts/gdx_cell_types/` transport
(`gdx_sci/gdx_pseudobulks.rds`, the original alignment) with identical
`filterByExpr` / TMM / voom / eBayes steps. That is the same fit behind every
other vehicle-only GDX number in the paper, so Table S10a now agrees with
Figures 1C, old 2D, 3B and S5G instead of holding a third convention. The S5C–D
restoration ρ of each row is measured against the sham sex axis of its own fit, so
no correlation crosses the two models; the panel title names both gene counts. The
workflow aligns exact mouse IDs across metadata and each assay. Hepatocyte
counts use edgeR `filterByExpr`, TMM, and limma-voom. Lipids use limma on log2
intensities after excluding internal standards. The seven contrasts are
male-minus-female sham, GDX-minus-sham within each sex, and estradiol or
testosterone versus GDX vehicle within each sex. Each contrast has its own
feature-level BH family. The panels show descriptive Spearman concordance
with the sham sex t-axis among its q < 0.05 features and the percentage of
effects in the same direction as the male pattern.

**The axis is written out.** Because each ρ is measured against
the sham sex axis of its *own* fit, and because rule B gives Table S10b its
`sham_sex` rows from the 22-mouse vehicle fit, the axis the four hormone contrasts
are measured against — the 38-mouse fit's own `sham_sex` — was computed and thrown
away. No ρ the manuscript quotes from those four arms could be recomputed from a
tracked file. Two sibling tables close that gap, both from the 38-mouse fit only:

| File | Contents |
| --- | --- |
| `TableS10b_restoration_axis.csv` | The `hormone_38` `sham_sex` contrast over all 1,129 lipids, in Table S10b's own columns. 351 lipids at BH 5%, where the rule-B 22-mouse axis of Table S10b selects 314. |
| `TableS10b_restoration_by_class.csv` | The same restoration test as Figure S5D, per lipid class, for the four hormone contrasts, where the class has at least 10 sex-biased lipids. |

Never pool either with Table S10b's `sham_sex` rows: those are a different fit of
different mice. The per-class table carries the manuscript's triglyceride figures —
estradiol in gonadectomised males ρ = 0.681 and testosterone ρ = 0.725 over the 77
sex-biased triglycerides, against 0.236 and 0.562 over all 1,129 lipids — and
`gdx_cohort_panels` stops if either moves. Triglycerides are the only class in
which the male estradiol arm is positive at all; the next highest is Cer at +0.178
and most are negative, which is what "only through triglycerides" rests on. The
hepatocyte genes of Table S10a have the same gap and it is still open: the
eight-group RNA object is an external handoff, so the gene axis behind the
manuscript's ρ = 0.48 and −0.27 cannot be regenerated from tracked inputs.

The 44-mouse roster matches the source workbook and the fitted 38-mouse CSV.
Reapplying James's largest mean QC intensity rule to the two MS-DIAL exports
reproduced the selected mode and the intensities for all 1,210 species in the
supplied 38-mouse table. The 19 retained vehicle columns agree with the
released vehicle-only table to its recorded precision (maximum absolute
difference `5.0e-8`). The lipid fit tests 1,207 species and reproduces the 380
sham-sex effects and other contrast-level BH counts in James's script.
(Superseded, noted 25 December 2026: that is the pre-deduplication 38-mouse fit. Table
S10b now tests 1,129 species and holds 314 sham-sex effects, from the 22-vehicle-mouse fit.)

The count-based RNA fit tests 14,959 genes. The local edgeR 4.10.7 and limma
3.68.5 fit gives 901 significant sham-sex effects, 56 male GDX effects and 5
male estradiol effects. James's script records 902, 57 and 7, respectively.
The S5C panel and Table S10a use the local fit. The December S5C legend still
cites 902. The author-script benchmarks lack a
matched R session record, so the source of the differences is unresolved.

### Figure S2F, the peroxisomal PTS2 branch (27 December 2026)

[S2F](../../results/current_panels.md#figs2f) is drawn from Table S10a and from
nothing else, by `scripts/reports/peroxisome_pts2_panel.R`, which is run from the
repository root after `--cohort=gdx` has written the table:

```sh
Rscript scripts/reports/peroxisome_pts2_panel.R
```

It writes `results/figure_panels/FigureS2/FigureS2F.pdf` (120 × 76 mm) and the
plotted values as
`results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/figure_script_source_data/FigureS2F_pts2_contrasts.csv`,
beside the Figure S2E source tables, because the panel belongs to Figure S2 even
though its data belong to section 02.

**Why the panel exists.** Figure S2E shows ether-linked species not following the
diacyl species across menopause (6 of 52 against 69 of 96). The ether bond is made
in the peroxisome by AGPS, and AGPS reaches the peroxisome only through the PTS2
import receptor PEX7. S2F is the licence for the "potentially because …" clause of
that Results sentence: four rows, `Pex7`, `Agps`, `Gnpat` and `Pex5`, each in the
seven CSB177 contrasts, one point per contrast with its p value printed above it.

**Nothing is refitted.** Every logFC and p value is read from Table S10a, so rule B
applies unchanged: `sham_sex`, `f_gdx_vs_sham` and `m_gdx_vs_sham` come from the
22-mouse vehicle fit and the four hormone arms from the 38-mouse fit, and the script
asserts that each contrast still comes from its own fit and its own `n_mice`.
`sham_sex` is male minus female; the script checks that orientation against
`Cyp2b9` (−8.698) and `Cyp2d9` (+4.106) in the same fit rather than assuming it.

| Row | sham_sex (male − female) | What the hormone arms do |
| --- | --- | --- |
| `Pex7`, PTS2 receptor | −0.370, p = 0.006 | All four oestrogen-related arms move in the predicted direction (GDX female −0.214, GDX male +0.205, E2 female +0.198, E2 male +0.186); sign test p = 0.0625. Testosterone is flat (+0.073, +0.011). |
| `Agps`, the ether-bond enzyme | −0.218, p = 0.018 | Nothing individually significant. |
| `Gnpat` | −0.241, p = 0.069 | E2 in males +0.331, p = 0.024 nominal (BH q 0.55). |
| `Pex5`, PTS1 control | **+0.244, p = 0.025 — the other way** | Nothing individually significant. |

**No hormone arm is significant**, before or after correction: the lowest
Benjamini–Hochberg q over the four hormone arms drawn here is 0.55. The panel
therefore prints the p value on every point, stars and bolds nothing, and the legend
says "direction" and never "effect" (James, 27 December 2026: *"it's ok if it's not
significant, we can show the pvalue and use conservative language like 'direction'"*).
The opposite sign of `Pex5` is the panel's control and is asserted: a general change
in peroxisome abundance would move both receptors together, and it does not.

## CF453 Western-diet QC and phenotype

[Figure S20A](../../results/current_panels.md#figs20a) (body weight),
[6B](../../results/current_panels.md#fig6b) (composite pathology score), S18B (liver weight) and
[S18A](../../results/current_panels.md#figs18a) belong to
**Sex-specific impact of chronic Western diet on gene-lipid associations**.
Since 16 December 2026 the nuclei come from `scripts/reports/cf453_reprocessing.R`
([workflow 00d plan](00d_wdsd_zonation_preprocessing.md)), which replaces the handoff tables. [Workflow 14](14_cf453_standalone_figure6.md)
supplies the released lipid intake and sex-by-diet metadata for 28 mice.

| Filename under `--input` | Override |
| --- | --- |
| `reprocessed/nuclei.csv.gz` for all nuclei and cell types | `--cells` |
| `reprocessed/zonation_score_per_nucleus.csv.gz` for hepatocyte nuclei and the sequencing sample-to-animal map | `--scores` |
| `Mouse_phenotypes.csv` (or `Supplementary_file_1.xlsx`, sheet `Mouse_phenotypes`) | `--phenotype` |

The tracked `data/cohorts/cf453/` holds every input, so the run needs no handoff folder:

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=cf453 \
  --input=data/cohorts/cf453 --output=results/runs/cf453_fig6
python3 -I scripts/reports/cf453_histology_tiles.py --output=results/runs/cf453_histology_tiles
```

Figures S20A, 6B and S18B plot body weight, the composite pathology score and liver
weight per mouse in the upright box format of Figure 5E: boxes filled with the gonadal colour,
one black point per mouse, filled on SD and open on WD, female and male facets and SD/WD on the x axis. The
bracket gives the two-sided Wilcoxon WD-versus-SD p within each sex. The diet × sex
interaction p of `lm(value ~ diet * sex)` is in the stats tables: 9.6 × 10⁻⁴,
6.8 × 10⁻⁴ and 0.019. p values carry two significant figures. `FigureS20A`, `Figure6B` and
`FigureS18B` `_points.csv` and `_stats.csv` hold the plotted values, group medians and tests.
Figure 6A (design cartoon) is drawn by `scripts/reports/cf453_study_design_panel.R`.
Figure 6C (H&E per sex and diet) and Figure S18C (whole livers and Sirius Red) are laid out by
`scripts/reports/cf453_histology_panel.R` from twelve images that the tiles
script cuts unchanged from `data/cohorts/cf453/histology/cf453_histology_panel.png`;
`crops.csv` records each box, row and checksum.

The entry checks the one-to-one map from RNA library to CF453 mouse, the
matching sex/diet labels, the seven mice per group, and that each mouse has the
same number of hepatocytes in both nucleus tables. Body and liver weights,
nucleus and assignment counts, hepatocyte UMI and feature medians, and lipid
intensity metrics are displayed per mouse (345,861 nuclei, 272,037 hepatocytes).
One missing liver weight affects the liver-weight and liver/body facets.

## P14 pre-pubertal hepatocytes

[S5A](../../results/current_panels.md#figs5a),
[S5B](../../results/current_panels.md#figs5b) and
[Table S9](../../results/current_panels.md#tables9) read the P14 counts of
[Workflow 00f](00f_p14_preprocessing.md), `data/RNA/cell_type_counts/p14_cell_types/counts.csv` (override `--p14`),
and the adult counts `fcg_cell_types/counts.csv` and `gdx_cell_types/counts.csv` beside it (overrides `--fcg` and
`--gdx`).
They are the 43-mouse FCG and 22-mouse vehicle GDX branches of
[Workflow 02](02_fcg_pseudobulk_analysis.md). They supply the count-based
adult reference used by James's Data 1–2 in `figure_s8.R`.

All three runs use count filtering, TMM, voom and limma. The adult FCG contrast
is testes minus ovaries, the GDX contrast is male GDX minus male sham, and
the six P14 profiles are fit male minus female with three mice per group.
The gonad-dependent set uses adult FCG q < 0.05 and a reversed male GDX t.
The Table S9 files in `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/supplementary_tables/` and the S5A–B source tables in `p14/workflow19_source_data/` come from the 13 December 2026 run (`--cohort=p14` with the local P14, FCG and GDX pseudobulk objects; checksums in `TableS9_input_sha256.csv`).

S5A shows the 364 matched genes with absolute adult log2 fold change ≥ 1 and
five sex-chromosome markers. Of these 364 genes, 340 meet the nominal effect-size
threshold and 325 of those have P14 intervals excluding the adult point
estimate. Median absolute log2 fold change is 1.52 in adults and 0.17 at P14.
The markers show the expression signal used for P14 sex assignment.

S5B ranks all 3,220 matched gonad-dependent genes by absolute adult log2 fold
change and divides the ranking after 10%, 25% and 50%, rounding the ranks down.
A gene meets the nominal two-sided p = 0.05 effect-size threshold when its
absolute adult estimate is at least the half-width of its moderated 95% P14
interval. The interval-exclusion calculation treats the signed adult point
estimate as the comparison value. For each band, the bar uses the genes
meeting the threshold as its denominator. Its parenthetical label uses all
genes in the band. `TableS9_interval_exclusion_by_adult_effect.csv` records
the three counts and both percentages for all four bands and supplies the
same values as `FigureS5B_points.csv`.
The S5A–B fold-change axes use mathematical subscripts in the vector PDFs.

With the byte-identical local adult source copies, edgeR 4.10.7 and limma
3.68.5, both James's equations and Workflow 19 gave 3,283 reversals of 3,938
matched genes and 924 of 985 in the top adult `|t|` quartile. James's recorded
check gives 3,279 of 3,932 and 921 of 983. The workflow records both sides of
the check and uses the reproducible local gene set. The six supplied P14
profiles yield 3,220 overlapping adult gonad-dependent genes, with 54.8%
direction agreement and zero genes meeting P14 BH q < 0.05 in that set.

## Human liver snRNA-seq

[old 2J](../../results/current_panels.md#old_fig2j),
[S6E–F](../../results/current_panels.md#figs6e) and
[Table S14](../../results/current_panels.md#tables14) connect to the
hepatocyte gene-expression section. [S6G–H](../../results/current_panels.md#figs6g)
connects to the zonation section. [Workflow 02](02_fcg_pseudobulk_analysis.md)
supplies the whole-hepatocyte gonadal and chromosome contrasts for old 2J and
S6E. [Workflow 05](05_zonation_analysis.md) provides the paired-zone average
sex contrast for S6F and the `human_direction_agreement` panel, and the zone-specific contrasts for S6H.
On 28 December 2026 the gene-agreement cloud left Figure 2 for the supplement: it was old 2J and is
S6F, the mouse-human scatter that was 2K is old 2J, and S6's old F and G moved down to G and H.
Letters written below in paragraphs dated before that day are the letters of the day they
describe.
The 05 interaction t is reversed on import to report PC sex bias minus PP.

| Filename under `--input` | Override |
| --- | --- |
| `zone_pseudobulk/counts.csv` | `--pseudobulk` |
| `human_rahman_orthologs_resolved.csv` | `--orthologs` |
| `human_rahman_cells.csv.gz` for S6G | `--cells` |
| `human_rahman_fitted_donors.csv`, automatically used when present | `--donors` |

The entry reproduces the donor-zone limma-voom design with
`duplicateCorrelation`, seven named contrasts and at least 20 nuclei per
donor-zone profile. The two age groups use the full deposited age intervals,
≤50 and >50 years. The code applies James's sex-linked exclusion and reciprocal
one-to-one orthologue rule. Direction agreement uses the frozen mouse threshold
`|t| > 5.4` and gives the two-sided binomial p-value, exact interval, and gene
denominator. Correlations are Spearman over all eligible matched genes.
The binomial calculation uses genes as trials, which can be correlated.

Figure S6F and the right-hand plot of S6E (old Figure 2I until 1 January 2027, when it
replaced the bars there) draw the individual observations behind those two statistics
rather than the statistics alone. S6F is one point per mouse sex-biased gene,
placed at its human sex t-value re-signed by the direction of its mouse bias,
so the share of each cloud above zero is the agreement percentage printed over
it; the panel asserts that the drawn points and the points above zero are the
denominator and the numerator of `TableS14_concordance_summary.csv`. S6E has one
point per donor: the whole donor-by-zone fit is run again with each donor
withheld in turn and the two whole-hepatocyte correlations are recomputed, so
each point is that donor's influence on the published coefficient and the rule
across each group is the coefficient with nobody withheld. Those withheld-donor
runs are 35 extra limma fits, about forty minutes, and are computed only when
`--panels` includes S6E; they are exported as
`TableS14_donor_jackknife_correlations.csv`. Withholding a donor is what the
panel draws because the two quantities that would have given a point per donor
without resampling do not carry the comparison: a donor's own rank correlation
against the mouse contrast separates male from female donors in the expected
order but at neither age group significantly, and the same correlation taken
over every male–female donor pair reaches a smaller p for the chromosomal axis
than for the gonadal one in the younger group.

The [public donor ledger](../../support/human_gse210077_donors.csv) and
[snapshot hashes](../provenance/human_gse210077_snapshot.json) link to
[GEO GSE210077](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210077).
The SOFT metadata contain 40 records and give 36 metadata-eligible donors.
The fitted roster identifies Liver-9 (GSM6416560, male, age 41–50) as the QC
exclusion. James reports 19 barcodes passing the nucleus filters out of
445,301, below the 50 required per donor. The handoff has 185,007 post-QC
nuclei. The workflow verifies the donor identities, counts and membership in
the pseudobulk and the fitted runs against the roster. There are 13 fitted
donors aged ≤50 (9 female, 4 male), 22 aged >50 (11 female, 11 male) and 35
across both age groups. The fitted subsets all have both zones. Table S14
keeps the reported QC reason alongside the fit membership.

The November old 2I and 2K PDFs agree with the replayed Spearman coefficients at
their displayed precision. The November old 2J PDF displays p = `1.4e-5` and
`1.1e-4` for the two age groups. The verified fits against the released
Workflow 05 mouse statistics give `4.08e-8` and `2.62e-5`, with denominators
855 and 845. Use the replay estimates and the explicit mouse reference for
manuscript updates. The archived PDFs are identified by hash in the snapshot.

## Local assay replay

`--cohort=assays` replays the assay panels from James's figure scripts using
the project-local source files. It exports the panel PDFs
with each panel's plotted values, source-file ledger and input hashes.
The manuscript index determines the output section for each panel and table.

| Panels | Related workflows | Input and calculation |
| --- | --- | --- |
| S9D, 5E | [07](07_validation_experiments.md) | April primary-hepatocyte RNA counts. Scale by the maximum raw count for the target gene across the displayed wells. The two-sided Wilcoxon tests compare four controls and four target wells per gene. |
| 3E | [11](11_cyp2c38_in_vivo_validation.md) | P4562 normalised intensities and the facility's saved weighted limma contrasts within each sex. Scale measured intensities to the common maximum. The plot uses the 29 measured values and the nominal p values for the stated protein. The sample ledger identifies the three missing male hetKO measurements. |
| 3I | [07](07_validation_experiments.md) | Deduplicated CSB335 lipidomics intake and its sample sheet. Each treated well is drawn as log2 fold change over the mean of the four vehicle wells; the stars are the saved blocked-limma FDR. |
| S1H | [03](03_fcg_lipidomic_analysis.md) | Negative-ion raw areas from the sorted-hepatocyte archive and the saved FCG Testes vs Ovaries lipid fit. Keep the negative-mode features [Workflow 49](49_lipid_feature_dedup.md) kept and name them through the [Workflow 50](50_lipid_crosswalk.md) crosswalk, log-transform and centre by sample median, then average the paired PC and PP fractions per mouse. Fit male minus female on these pooled profiles. The matched plot and the 460-feature fit supply the sorted component of Table S3. |
| S4C and Table S8 | [02](02_fcg_pseudobulk_analysis.md) | Original whole-cell-type FCG counts. Compute CPM using all genes in each mouse-by-cell-type library. The table gives mean, standard deviation and median across mice by gonadal sex and pooled. The plot adds 0.1 CPM for log scaling. |
| S4D | [02](02_fcg_pseudobulk_analysis.md) | The count-based tests shared with S5A–B. Compare testes minus ovaries and male GDX minus male sham. Reversal uses matched FCG BH-significant genes and the top quartile of absolute FCG moderated t. |
| S9B, S17D | [07](07_validation_experiments.md) | April primary-hepatocyte RNA counts. S9B shades log10 of the mean raw count plus one. S17D uses the saved PC and PP marker list and shades log10 of the mean library-size CPM plus one. |
| `prespecified_knockdown_efficiency`, S10C | [07](07_validation_experiments.md) and the [Factor 1 network](moon_factor1_manuscript_panels.md) | One CSB336 additive replicate-block fit. `prespecified_knockdown_efficiency`, which is in no figure, displays target knockdown and S10C displays two cross-target checks, Pld2 after Pld1 and Ptgs2 after Pla2g4a; the other two, Pld1 after Rxra and after Cebpb, are in S12B. Points are TMM CPM divided by the mean Neg2 CPM for that gene. prespecified_knockdown_efficiency source data include the full CSB336 component of Table S20. |
| S10A and Table S20a–b | [07](07_validation_experiments.md) | Blocked April and CSB336 RNA fits classify hits at BH q < 0.05. Shared genes respond in the same direction in all five knockdowns. Target-specific genes pass BH for one knockdown. S10A gives hit counts, stated response genes and Cyp2c paralogs. It also exports the April shared-component summary (per-knockdown hit counts, correlation with the mean response, interferon medians, target-specific genes more than 1 log2 unit from the mean response, pairwise correlations and the sphingolipid enzymes) and the full per-gene results, published in `results/current/03_gonadal_sex_biased_regulatory_circuitry/knockdown_shared_response/`. S20a is the CSB334 fit and S20b is the CSB336 fit used for prespecified_knockdown_efficiency. S20c, added 19 December 2026, is the April round itself (Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1, Mtmr11; 16,351 genes each), the fit the manuscript and the reviewer letter cite as Table S20; before that it reached the repository only inside the S10A classifications. |
| S11B and Table S21 | Workflow 19 assay mode | The CSB335 fit compares each treatment with vehicle. The panel shows counts at BH q < 0.05, a C22:0 ceramide volcano with nominal p on its y-axis and a heatmap of the 30 top C22:0 ceramide genes across treatments. Heatmap log fold changes cap at ±2 for display. Table S21 keeps the full values. |

The CSB and April fits use rounded length-scaled counts, edgeR filtering and TMM,
and limma-voom with one condition coefficient per arm and an additive block
for the four replicate sets. The CSB336 filter retains the six stated
target or check transcripts. BH adjustment is within each contrast. The
count headers encode sample IDs and treatment order. The run checks the
consecutive IDs and the complete balanced blocks. The `--csb334-metadata`,
`--csb335-metadata` and `--csb336-metadata` overrides can verify the separate
sequencing sample sheets. The 8 December run used the CSB count headers.
The April counts are grouped by condition. The 24 sequencing IDs advance
by two and repeat all six arms in each consecutive six-well block. The
[E-MTAB-17079 sample table](https://www.ebi.ac.uk/biostudies/files/E-MTAB-17079/E-MTAB-17079.sdrf.txt)
verifies the arm and block for 16 libraries. The Cyp2b9 and Sult3a1 wells use
the remaining sequencing IDs. The source roster records which verification
was available for each library.

The S1H replay matched 388 unique lipids to the released FCG fit. Sign
agreement uses the 258 FCG BH-significant matched lipids as its denominator.
It clips the FCG t axis at ±20 for display and retains the original values.
The S4D count-based fit gives 3,283 reversals among 3,938 genes and 924
among 985 in the top quartile. These are the same adult fits used by the
current S5A–B replay. The earlier author benchmark is recorded in the P14
section above.

| Default file or location | Override |
| --- | --- |
| `<input>/bulk_rnaseq/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv` | `--april` |
| Published `E-MTAB-17079.sdrf.txt` cross-check for the April blocks | `--april-sdrf` (optional) |
| `<input>/bulk_rnaseq/salmon.merged.gene_counts_length_scaled_csb334.tsv`, `…_csb335.tsv` and `…_csb336.tsv` | `--csb334`, `--csb335` and `--csb336` |
| `data/proteomics/cyp2c38ko_liver_proteomics.csv` | `--ko-proteome` |
| `data/metabolomics/sorted_hepatocytes_exp1_20261106/raw` (tracked) | `--sorted-lipids` also accepts the original tar or its negative-ion `RawData_curated_raw.txt` |
| Released Workflow 03 `lipidomic/ttop_full_list.RData` | `--fcg-lipids` |
| `data/RNA/cell_type_counts/fcg_cell_types/counts.csv` and `gdx_cell_types/counts.csv` | `--fcg` and `--gdx` |
| `data/RNA/zonation/current/Zonation_Genes.csv` | `--markers` |

```sh
S=data/RNA/primary_hepatocytes
APRIL=$S/20250423transfections/merged_counts_matrix_250508_VH00211_433_AACVFM3HV_with_gene_symbols_and_groups.csv

Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays \
  --panels=4D,3E,3I,cyp2d9_knockdown_efficiency,5E,S1H,S9B,prespecified_knockdown_efficiency,S10C,S11B,S17D --april=$APRIL \
  --csb334=$S/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv \
  --csb335=$S/salmon/salmon.merged.gene_counts_length_scaled_csb335.tsv \
  --csb336=$S/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv \
  --output=results/runs/local_assay_panels

Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assays \
  --panels=S10A --april=$APRIL \
  --csb334=$S/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv \
  --csb336=$S/salmon/salmon.merged.gene_counts_length_scaled_csb336.tsv \
  --output=results/runs/workflow19_sirna_responses
```

S4C and S4D read the FCG and gonadectomy cell-type counts in `data/RNA/cell_type_counts/`.
The override paths are the tracked copies; `--input=` with the original delivery
folder does the same where that folder exists. Both commands were run from a clean
clone on 25 December 2026 and all thirteen panels match the published ones.

S10A includes Table S20b and writes S20a when the CSB334 count file is
available. Use the [five-round siRNA replay](#sirna-efficiency-across-five-rounds)
for S10B and Table S19.

## Cyp2c38 organ weights

`--cohort=phenotype` reads the tracked organ-collection table and the CSB327
omics sample key.
[Figure S11A](../../results/current_panels.md#figs11a) belongs to
**Gonadal sex-biased gene-lipid associations in hepatocytes** and relates
to [Workflow 11](11_cyp2c38_in_vivo_validation.md). Since 13 December 2026 the
figure shows only the 32 mice whose liver went to the lipidomics and
proteomics of Figures 3E to 3G: 8 wild-type and 8 heterozygote females, 7 wild-type
and 9 heterozygote males. These are the 32 batch-1 organ records. Rows 4 and 8
both carry label 19 (label 20 is absent); both are male heterozygotes, and row 4
is label 20 by the CSB327 sample sheet. Labels 23, 24 and 27 have opposite genotypes in the organ
table and the key; the key's genotypes are used because the proteomics agrees
with them (see the
[organ-weight README](../../results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_organ_weights/README.md)).
The six two-sided Wilcoxon rank-sum tests compare genotypes within sex for
body weight, liver weight and liver weight as a percentage of body weight
(nominal p, 0.23-0.84). `--omics-key=all` renders the earlier whole-cohort
version from all 53 records (13 and 13 females, 14 and 13 males; both label-19
records kept).

| File under the input directory | Override |
| --- | --- |
| `Organ-collection-database---both-batches.csv` | `--organ-weights` |
| `cyp2c38ko_liver_samples.csv` | `--omics-key` (`all` for the whole cohort) |

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=phenotype --input=. \
  --organ-weights=data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv \
  --omics-key=data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv \
  --output=results/runs/workflow19_phenotypes_20261213_omics
```

The replay exports the input hash, plotted records and tests.

Until 9 December 2026 this cohort also rendered a Figure 3B from six
Cyp2e1/Cyp2f2 RNA FISH tissue cores, three per sex (`section2_zonation_long.csv`,
`--fish-areas`). The revised Figure S13H is the whole-section segmentation of
17 sham-operated and gonadectomised livers in [Workflow 23](23_gdx_rna_fish_zonation.md),
so the core panel was removed. Its renderer remains in Git history at commit
`38db275` (`scripts/reports/cohort_panels_phenotype.R`).

## siRNA efficiency across five rounds

`--cohort=sirna` replays [Figure S10B](../../results/current_panels.md#figs10b)
and [Table S19](../../results/current_panels.md#tables19) in
**Gonadal sex-biased gene-lipid associations in hepatocytes**. Its five
RNA-seq rounds contain 100 libraries. The 19 March and 25 March rounds
have two blocks each. April 2025, CSB334 and CSB336 have four blocks each.
The March sheets and CSB count headers record the balanced treatment order.
The April sheet verifies the sample IDs, treatments and well order. The
optional public SDRF corroborates the recorded blocks for 16 April libraries.

The replay fits limma-voom with treatment and additive replicate block,
edgeR expression filtering and TMM. All targeted transcripts are kept during
filtering. S10B uses a fixed voom LOWESS span of 0.5, which reproduces the
as-run Table S19 with limma 3.68.5. The 19 March luciferase control stays in
the model. Each reported siRNA is compared with Neg2 and BH adjustment is
within contrast. The plot divides each treated well's TMM CPM by the mean
Neg2 CPM. An assessed target is efficient at BH q < 0.05 and a mean fraction
remaining at most 0.5. A mean Neg2 CPM below 0.1 makes the target unassessable.
Targets with mean control CPM from 0.1 to below 1 receive a low-expression flag.

The replay checks all 27 rows against the supplied Table S19, including both
genes for the dual Pld1/Pld2 siRNA. There are 21 efficient,
two inefficient and four unassessable target rows. The largest absolute
difference across the fitted log fold change, nominal p and BH q columns
was below `2.5e-14`. The verified summary is the
[current Table S19](../../results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv).

Since 19 December 2026 the `lipid_outcome` of the three on-target April targets
is the **matched-lipid** ULM, the statistic
[Figure S9E](../../results/current_panels.md#figs9e) and
[Figure S9C](../../results/current_panels.md#figs9c) plot: the univariate fit
is restricted to the 210 lipids the in vivo network assigns to the gene, rather
than run across all 554 measured lipids with a weight of zero outside the set.
Cyp2b9 −3.46 (p = 0.00066), Cyp2c38 −3.39 (p = 0.00083), Cyp2d9 0.72 (p = 0.47)
(deduplicated lipids, 22 December 2026).
The replay recomputes it with `decoupleR::run_ulm` through
`fig3fg_matched_ulm()` in [scripts/core/validation_fig3fg.R](../../scripts/core/validation_fig3fg.R)
and stops unless Cyp2c38 and Cyp2d9 come out at the saved
`Fig3FG_matched_ULM.csv` values. `TableS9_global_knockdown_ULM.csv` keeps the
whole-matrix scores (−2.43, −4.00, −0.46) and now only supplies the roster of
genes that carry lipid edges at all; the handoff check skips the three ULM
columns of those rows for the same reason it skips the CSB334 lipid outcomes.

| Default source | Overrides |
| --- | --- |
| Handoff `large_transfer/primary_heps_rnaseq/` under each March or April round, with its symbol count matrix and `metadata.csv` | `--march19`, `--march19-metadata`, `--march25`, `--march25-metadata`, `--april`, `--april-metadata` |
| Local `../original_datasets/bulk_rnaseq/` CSB334 and CSB336 length-scaled counts | `--csb334`, `--csb336` and optional `--csb334-metadata`, `--csb336-metadata` |
| Released Workflow 07 `TableS9_global_knockdown_ULM.csv` (roster of on-target genes that carry lipid edges) | `--ulm` |
| Released Workflow 07 `knockdown_t_table.csv`, `hepatocyte_gene_lipid_network_full_SIF.csv` and `fig3fg_matched/Fig3FG_matched_ULM.csv` (matched-lipid ULM and its check) | `--knockdown`, `--network`, `--fig3fg` |
| Handoff `exports/TableS19_knockdown_efficiency_all_rounds.csv` | `--table-s19` |
| Optional public `E-MTAB-17079.sdrf.txt` | `--april-sdrf` |

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sirna \
  --output=results/runs/workflow19_sirna_efficiency
```

Since 12 December 2026 every input is tracked: point the handoff layout at
`data/RNA/primary_hepatocytes/` (as `large_transfer/primary_heps_rnaseq/`) and at
the tracked Table S19 (as `exports/`), and pass
`--csb334=data/RNA/primary_hepatocytes/salmon/salmon.merged.gene_counts_length_scaled_csb334.tsv`
and the matching `--csb336`. The CSB334 lipid outcomes now point to Table S15 and
Figures S8C and S8D (the lipidomics arrived after the handoff); the Elovl1 arm reads "Table S15 (as Elovl1 KD)". The handoff check skips that column for the
CSB334 rows and still verifies all 27 rows otherwise.

Use `--validate-only` to run the selected calculations in memory. For
`--panels=S4C,S4D`, the original whole-cell count objects in the checkout
supply the RNA inputs. The scaled expression CSVs and zonal count transports
represent different inputs. The local run preserves the original assay files
and uses a fresh output directory.

## Liver AR and ERα binding

`--cohort=binding` replays [Figure S4B](../../results/current_panels.md#figs4b)
and [Table S7](../../results/current_panels.md#tables7). It uses the [Workflow
02](02_fcg_pseudobulk_analysis.md) hepatocyte Testes versus Ovaries contrast
for all 20,123 tested genes. The [E-MTAB-805 liver binding assay](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-805)
supplies the wild-type liver peak calls. Lift the mm9 coordinates to mm10 and
count peaks overlapping any [GENCODE M23](https://www.gencodegenes.org/mouse/release_M23.html)
gene body plus 10 kb at both ends. The 19,584 annotation-matched genes
include 4,042 with sex bias at BH q < 0.05. Two-sided Fisher tests compare
the binding fractions within and outside each subset of that background.

| Default filename under `--input` | Override | Source |
| --- | --- | --- |
| `kkzl_183_3_rd_v_pool_1_glitr.gz` | `--ar` | [AR peaks](https://www.ebi.ac.uk/biostudies/files/E-MTAB-805/kkzl_183_3_rd_v_pool_1_glitr.gz) |
| `kkzl_183_1_rd_v_pool_p5_glitr.gz` | `--era` | [ERα peaks](https://www.ebi.ac.uk/biostudies/files/E-MTAB-805/kkzl_183_1_rd_v_pool_p5_glitr.gz) |
| `gencode.vM23.annotation.gtf.gz` | `--gtf` | [GENCODE M23 annotation](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M23/gencode.vM23.annotation.gtf.gz) |
| `mm9ToMm10.over.chain.gz` | `--chain` | [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz) |

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=binding \
  --input=results/runs/public_binding_sources_20261208 \
  --output=results/runs/workflow19_binding_overlap_20261208_verified
```

The replay reproduces James's binding counts (1,137 AR and 2,314 ERα among
the 4,042 annotation-matched, sex-biased genes). Their enrichment relative
to the entire annotation-matched background is 1.27× and 1.23× respectively.
The plotted tests, peak-mapping audit and per-gene overlap flags are
available with the figure. The earlier draft reports different enrichment
estimates. This mode needs rtracklayer, GenomicRanges, IRanges and
BiocGenerics as well as the shared graphics packages.

## Sorted hepatocyte source analyses

```sh
sorted=results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15A \
  --sorted-rna="$sorted/FigS15A_sorted_hepatocyte_rnaseq_zone.csv" \
  --facs-cpm=data/external/ben_moshe_2019/BenMoshe2019_SuppTable2_cpm.csv \
  --metabolite-reference="$sorted/FigS15A_sorted_hepatocyte_metabolomics_sex.csv" \
  --output=results/runs/workflow19_sorting_qc
```

The sorted inputs are the tracked curated exports in
[`data/metabolomics/sorted_hepatocytes_exp1_20261106/`](../../data/metabolomics/sorted_hepatocytes_exp1_20261106/README.md);
`--input` is not needed in this mode. Override them with
`--sorted-metabolites` and `--sorted-lipids`, which also accept the original
core-facility tar files.

- [S15A](../../results/current_panels.md#figs15a) uses the executed paired
  TFN29 limma-voom fit supplied by James for ten mice. The marker display
  includes 34 tested PC and PP markers after excluding Cdh1. Twenty-eight
  meet BH q < 0.05 in the expected direction. The optional FACS cross-check
  recalculates log2((PC + 1)/(PP + 1)) for each Ben-Moshe reference mouse,
  using gates 1–4 as PC and 5–8 as PP, then averages the five effects. Among
  the 351 matched genes with reference |log2FC| ≥ 1 and mean CPM ≥ 10, 94.6%
  agree in direction, Spearman ρ is 0.859 and the slope through the origin
  is 0.271. All plotted gene values, fitted RNA rows and summary statistics
  are exported.
- S15A replays negative-ion small-molecule fits by zone and normalization
  with five mice per sex. The primary raw-area values are log2 areas centred
  on the sample median after removing internal standards. All 468 fitted
  rows reproduce the optional reference. The plotted paired PC–PP effects
  are for glutamine, cholic acid and taurocholic acid. The four-marker
  source table also retains glutamic acid, the paired t-tests and pooled-QC
  CV. Supply `--panels=S15A` without the RNA override to export just the
  metabolite source analysis.
- [S15E](../../results/current_panels.md#figs15e) shows two Figure 4H
  lipids, PI 36:2 (PI 18:0_18:2) and PI 40:6 (PI 18:0_22:6), in the sorted
  fractions. It reads the negative-ion `[M-H]-` TIC-normalised export, as the
  FCG and GDX lipidomics do; a name measured twice keeps the ion with the
  higher pooled-QC mean. Each point is one mouse's log2 PC / PP; bars are
  the sex means. The sex × zone interaction compares the five female with
  the five male paired ratios: a pooled-variance t-test (printed) and the
  exact test over all 252 relabellings of sex (exported). PI 36:2: female
  +0.08, male −0.29, interaction p = 0.0022 (exact 0.0079). PI 40:6: female
  +0.24, male +0.08, p = 0.19 (exact 0.19). The plotted values and the
  statistics are exported with the figure.
- The S15E source tables also keep the lipidome-wide fits on log2 raw areas
  centred on each sample's median, both ion modes independently, with one
  mouse-level average for sex and PC minus PP within each mouse for the two
  zone contrasts and their interaction. Each ion mode and contrast has its
  own BH family. These are relative abundance estimates.
- In S15E, the right-hand part asks whether the zone a lipid is linked to through its Figure 5 partner gene (Table S14 edges; Table S13 gene classes TPC, TPP, OPC, OPP) matches the zone where it is measured in the sorted fractions. Both ion modes are reduced by [Workflow 49](49_lipid_feature_dedup.md) and named through the [Workflow 50](50_lipid_crosswalk.md) crosswalk, giving 774 lipids; 292 of the 520 Figure 5 partner lipids are matched to a sorted-fraction zone. A gene agrees when most of its matched partners are measured in its zone; the null comes from 10,000 within-sex permutations of the measured values (seed 20261205). 37 of 107 genes agree (34.6%), against a null of 40.2% (95% range 29.9–51.4%; p = 0.37), and no gene class departs from its null (TPC 18/52, TPP 11/28, OPC 2/10, OPP 6/17). Edge-level, signed and supported-only versions are in the summary table. The 22 December rerun, before the 24 December BMP-into-PG repair, gave 764 lipids, 650 edges, 287 matched and 38 of 107 genes (35.5%, p = 0.47). Before 22 December 2026 the two modes were cleaned by annotation name alone (internal standards and excluded classes removed; one ion per name, highest pooled-QC mean), which gave 914 lipids, 304 matched and 46 of 112 genes (41.1%); the conclusion is the same in all three, and none departs from its null.
  The code is `scripts/reports/cohort_panels_sorted_inferred.R` (port of the
  13 December 2026 python check). The python check still exists as
  `scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py`
  and writes `results/current/05_.../sorted_zone_association/`; re-run on
  25 December 2026 it returns the same 774 lipids, 292 matched partners,
  671 edges, 37 of 107 genes and the same four class counts. Only the
  permutation p-values differ, because the two scripts draw their own
  permutations: 0.328 against 0.371 at gene level and 0.146 against 0.150 at
  edge level.

Run S15E with:

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15E \
  --output=results/runs/workflow19_s22e_20261209
```

The S15E source tables and statistics are published at
`results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/`
from a 12 December 2026 rerun, byte-identical to the 9 December run.

S15F (added 19 December 2026, `scripts/reports/cohort_panels_sorted_maldi.R`)
compares, lipid by lipid, the sex × zone interaction in the sorted fractions
with MALDI-MSI. Sorted side: every species of both ion modes, TIC-normalised,
reduced by [Workflow 49](49_lipid_feature_dedup.md) and named through the
[Workflow 50](50_lipid_crosswalk.md) crosswalk (807 species; before 22 December
2026 it was one feature per annotation name, higher pooled-QC mean, 947
species), per-mouse log2 PC / PP, female minus male, tested as in S15E (pooled
t-test and exact relabelling test). MALDI
side: the Workflow 24 ion tables (Table S26, FISH zones); Experiment 4 (three
cores per sex, unflagged ions) carries the interaction test and Experiment 2
(one section per sex) is a sign check. Matching is by m/z: species with a
negative-mode [M-H]- ion at their reference m/z (primary); species without one
(PC, SM, Cer ...) at [M+Cl]-, PC and SM also at [M-CH3]- (tentative); target
inside the ion's m/z bin widened by 5 ppm; one species per ion (primary first,
then lower QC CV). Result: 126 Experiment 4 ions (103 primary); Spearman
rho = 0.24 (p = 0.008) between the two interaction estimates; of the 17 ions
with sorted p < 0.1, 10 have Experiment 4 p < 0.1 in the same direction and 4
in the opposite one (one-sided Fisher p = 0.024 for the overlap). No sorted
interaction survives BH over the lipidome (lowest q = 0.157, negative mode, in
the S15E lipid fits), so the panel argues from cross-platform agreement, not
from either test alone. The concordant ten are PI(18:0_18:2), PI(16:0_18:2),
SM(18:1;O2/22:0), SM(18:1;O2/16:0), PE(20:1_22:6), PE(18:0_22:6),
PE(20:0_22:6), PE(17:0_22:6), PE(16:1_22:6) and CL(18:1_18:2_18:2_20:3).

The Workflow 49 reduction changed the matched set but not the panel's claim.
The concordant ten are the same ten lipids under their crosswalk names (PI
36:2, PI 34:2, SM 40:1;O2, SM 34:1;O2, PE 42:7, PE 40:6, PE 42:6, PE 39:6,
PE 38:7, CL 74:8); the discordant set grew from three to four with PI(38:6).
Before the reduction the figures were 121 ions, rho = 0.24 (p = 0.008), 16
sorted ions with p < 0.1, 10 concordant and 3 discordant (Fisher p = 0.041).
The 24 December 2026 BMP-into-PG repair then moved the matched set once more,
from 125 ions, rho = 0.23 (p = 0.009) and Fisher p = 0.026 to the values above;
the concordant ten and the discordant four did not change.
Experiment 2's sign check moved from 66 of 110 ions (binomial p = 0.045) to 67
of 115 (p = 0.093) over all ions, and is unchanged at 57 of 93 (p = 0.038) on
the primary tier, which is the tier the panel reports.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15F \
  --output=results/runs/sorted_maldi_20261219_v2
```

Figure S17H (`scripts/reports/cohort_panels_sorted_chain.R`) draws the N-acyl chain
axis of Figures 3J and S7D inside each gonadal sex and zone. Profiles are the
sample-median-centred log2 raw areas of the S15E lipid fits, both ion modes,
reduced to the chain-resolved sphingolipids of `scripts/core/n_acyl_chain.R`
(83 species, 76 of them in the eight chain lengths carried by at least three
species).

The panel draws four curves, one for each gonadal sex and zone, in the four
sex × zonation colours: the mean relative abundance of the species of a chain
length, taken as one mean per mouse and fraction and then averaged over the
five mice of a group. C16: females 1.96 pericentral and 1.97 periportal, males
0.75 and 1.03 log2. C22: females 0.82 and 0.87, males 1.92 and 1.82. The
difference between the two curves of a zone is the sex effect tested below,
which the producer asserts on every run. It was two curves of male minus
female t until 27 December 2026.

This panel was Figure 6J from 27 to 28 December 2026, while a cartoon of the
sorting approach stood before it in the row. On 28 December that cartoon left
Figure 5 for Figure 4F, Figure 5's bottom row came down to G, H and I, and the
chain panel took the letter I back. It was REDRAWN at 199 pt wide (from 150) so
that the row's two ink gaps could be levelled at 29.7974 pt, and it now carries
the heading "Spatially sorted hepatocytes" at 12 pt Arial Bold in a 15 pt strip
at the top of its own page; the page is still 175 pt tall, so the heading is paid
for out of the plot and the row keeps one bottom edge. Two stretches of the axis
are tinted rather than one: Cers6 (female, red) over C16 and Elovl1 (male, blue)
over C24-C26, each in the gonadal colour of that enzyme's own measured sex bias,
with the gene named on its band in the same colour. Since 29 December 2026 the page is
193 x 199 pt and the two curves are keyed on the page by their zone names; since 30 December
the heading is 8 pt. A star stands
over each chain length that is significant in both zones. C14 is not drawn: a chain length
needs three species, and C14 has one, Cer(18:1;O2/14:0), measured in all 20 fractions.

The median male-minus-female limma t of each chain length, which that earlier
panel drew, is still fitted and saved as `FigureS17H_chain_axis.csv`: each
species is fitted by limma inside one zone, male against female, five mice per
sex. C16 (9 species): −6.90 pericentral, −3.06 periportal. C22 (15 species):
+6.37 and +4.42. Each of those curves follows the FCG curve (Spearman rho 0.86
and 0.95).

The tests take the mouse as the unit: one mean per mouse and zone for each
chain length. Sex inside a zone is a pooled-variance t-test; zonation inside a
sex is a paired t-test on log2 PC / PP; the sex × zone interaction is tested
as in S15E (pooled t-test and the exact test over the 252 relabellings of
sex). BH runs over the eight chain lengths for each test. C16 is lower in
males in both zones (−1.21 log2, q = 1.9 × 10−4 pericentral; −0.94,
q = 1.0 × 10−3 periportal) and C22 higher (+1.10, q = 6.8 × 10−5; +0.95,
q = 2.7 × 10−4). No interaction passes BH: for C16 the male-minus-female
difference in log2 PC / PP is −0.27 (p = 0.023, exact p = 0.040, q = 0.18).
Every sex effect of Figure S17H is male minus female; the lipid fits saved with S15E
are female minus male. The analysis was chosen after the main results were
known.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=6I \
  --output=results/runs/NEW_DIR
```

S15F reads the published Workflow 24 tables (`--maldi-expt4`, `--maldi-expt2`
override them); rerun it after any Workflow 24 change to Table S26.

S15A belongs in the consolidated verified replay index.

### Figure 4G: do the two spatial assays agree about zonation?

[4G](../../results/current_panels.md#fig4g) (added 28 December 2026,
`sorted_maldi_zonation_panel()` in `scripts/reports/cohort_panels_sorted_maldi.R`) asks
the question that comes before S15F's. Before the sex × zone interaction is believed to
replicate between magnetically sorted hepatocytes and MALDI-MS imaging, do the two
assays agree about zonation itself? It reads one committed table, S15F's own
`FigureS15F_sorted_maldi_ions.csv` (`--s15f-ions`), so the two panels cannot drift apart,
and nothing is recomputed from the deliveries.

One point per matched ion over the same 126 matches, the mean of the female and the male
log2 PC / PP in each assay, so that the panel is about zonation and not about sex. The
two sexes are correlated separately as well, because a mean can agree while neither sex
does:

| Contrast | n | ρ | p | Same sign |
| --- | --- | --- | --- | --- |
| Zonation, mean of the sexes | 126 | +0.299 | 6.8 × 10⁻⁴ | 79 / 126 |
| Zonation, females | 126 | +0.251 | 0.0045 | 76 / 126 |
| Zonation, males | 126 | +0.324 | 2.2 × 10⁻⁴ | 84 / 126 |

All three, the match count and the envelope the points were laid out for are asserted, so
a change in the matching or in the source table fails the render rather than printing a
new number. Both axes are log2 pericentral over periportal as the saved table holds them:
neither is negated as Figure 4E (the MALDI-MSI scatter, Figure 4H until 1 January 2027) negates its zonation axis, and neither is taken as male
minus female as S15F draws its interaction, because the panel is read as an agreement
plot between two measurements of one quantity. The caveats of S15F apply unchanged: the
cohorts are wild-type, matching is by m/z alone and a match is a candidate, not an
identification.

Until 1 January 2027 the panel named three ions in each quadrant where the assays agree,
those with the largest smaller of the two |log2 PC / PP|: PE 40:3, FA 20:3 and PI 40:4
pericentrally, FA 16:1, CL 74:8 and PE 38:7 periportally. Figure 4I is drawn by
scripts/reports/figure_4_panels.R now, and it names two lipids in each zone corner plus the
two PIs of 4G, under the isotope rule of scripts/reports/figure_4_helpers.R: an ion that may
carry more than a quarter of its signal as the M+2 peak of a lipid 2 Da lighter is not named.
That rule removed PE 40:3 (53%), FA 20:3 (28%), PI 40:4 (22%) and CL 74:8 (117%) from the
labels. The points themselves are unchanged and are neither corrected nor removed.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=5G \
  --output=results/runs/NEW_DIR
```

### Figure S15G: the bulk lipidome, the sorted hepatocytes and MALDI-MSI, lipid by lipid

[S15G](../../results/current_panels.md#figs15g) (added 28 December 2026 as Figure 4H and
moved to the supplement the same day, beside S15F, when James asked for a main-figure
panel carrying the positive cross-assay result instead;
`scripts/reports/cohort_panels_three_assay.R`) asks whether the hepatic lipid sex bias
is a zonation phenomenon. It reads three committed tables and no handoff archive, so it
needs no `--input`:

| Key | Table | What it supplies |
| --- | --- | --- |
| `--s15f-ions` | `FigureS15F_sorted_maldi_ions.csv` | the sorted-species to MALDI-ion match of S15F, with both assays' zonation and sex × zone interaction |
| `--sorted-sex-bias` | `TableS3c_sorted_hepatocyte_lipid_sex_bias.csv` | the sorted-hepatocyte sex bias and, in its `fcg_*` columns, the bulk FCG gonadal effect that Figure S1H joins to it |
| `--maldi-expt4` | `TableS26_expt4_ion_statistics.csv` | the MALDI Experiment 4 sex effect |

Ninety-seven of S15F's matches also carry a bulk measurement; they stand for 95 species
(two cardiolipins match two adjacent m/z bins each) and 85 are primary [M−H]⁻. The
classes are PE 29, FA 13, PI 10, CL 10, PS 8, SM 7, PA 7. Every effect is oriented so
that positive means male; the saved MALDI sex effect and both saved interactions are
female minus male and are negated once, in `three_assay_species()`.

The ten Spearman correlations, each on those 97 matches, with Fisher-z intervals
(Bonett–Wright standard error):

| Comparison | ρ | p |
| --- | --- | --- |
| Sex bias, bulk ↔ sorted | +0.680 | 1.9 × 10⁻¹⁴ |
| Sex bias, bulk ↔ MALDI | +0.187 | 0.067 |
| Sex bias, sorted ↔ MALDI | +0.261 | 0.0098 |
| Zonation ♀, sorted ↔ MALDI | +0.294 | 0.0034 |
| Zonation ♂, sorted ↔ MALDI | +0.309 | 0.0021 |
| Sex × zone, sorted ↔ MALDI | +0.315 | 0.0017 |
| Bulk sex bias ↔ sorted zonation | −0.040 | 0.70 |
| Bulk sex bias ↔ MALDI zonation | +0.195 | 0.056 |
| Bulk sex bias ↔ sorted sex × zone | +0.108 | 0.29 |
| Bulk sex bias ↔ MALDI sex × zone | −0.168 | 0.10 |

Three things have to be said about them. The bulk-to-sorted leg is **Figure S1H on a
subset, not a new result**: S1H reports ρ = +0.734 over 368 species on the limma t
statistics, and these 97 give +0.694 on t and +0.680 on log2 fold change, so the subset
is representative. The bulk-against-MALDI-interaction correlation is **unstable across
nested subsets** — −0.168 (p = 0.10) on all 97 matches, −0.317 (p = 0.003) on the 85
primary matches — and nothing rests on it. And the **cohorts differ**: the bulk contrast
is gonadal (Four Core Genotypes), while the sorted and MALDI cohorts are wild-type, where
gonadal and chromosomal sex are confounded. Matching is S15F's and no better than it:
Experiment 4 is not mass-recalibrated, its bins are a fixed ±10 mDa and it has no
retention time, so a match is a candidate and not an identification.

The bulk fit read here is the current 1,069-feature Workflow 49 panel, through Table S3c's
`fcg_logFC`, and **not** `lipidomic/gonade_type_ttop.csv`, which is the frozen
1,254-feature COSMOS universe that `SUPERSEDED_20261120.md` reserves for the two
prior-knowledge-network scripts. On the older fit the same ten correlations read +0.710,
+0.225, +0.037 and +0.183 for the four legs it touches: the same picture, slightly
stronger, from a fit no panel may quote.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=sorted --panels=S15G \
  --output=results/runs/NEW_DIR
```

## Published human plasma lipid comparison

[1J](../../results/current_panels.md#fig1j),
[S2D](../../results/current_panels.md#figs2d) and
[Table S3b](../../results/current_panels.md#tables3) belong to
**Sexual dimorphism in hepatic lipid homeostasis is driven by gonadal sex**.
`--cohort=plasma` rebuilds James's comparison in `figure_s3.R` and
`figure_1.R` from the published effects and the cleaned lipid matrix and
mouse roster used by [Workflow 03](03_fcg_lipidomic_analysis.md).
[Beyene et al. (2020)](https://doi.org/10.1371/journal.pbio.3000870)

| Filename under `--input` | Override | Published effects |
| --- | --- | --- |
| `journal.pbio.3000870.s024.xlsx` | `--sex-effects` | Men relative to women for the 563 measures shared by AusDiab and Busselton. Read only for PC(28:0), the one AusDiab species the `Fig 1B-D` sheets omit, and as a check that those sheets carry the same AusDiab numbers. The Busselton and meta-analysis columns are not read, and Table S3b no longer keeps them (27 December 2026). [S5 Table](https://doi.org/10.1371/journal.pbio.3000870.s024) |
| `journal.pbio.3000870.s037.xlsx` | `--figure-data` | Sheet `Fig 6` gives post- versus pre-menopause for women aged 40–60. The model adjusts for age, BMI, smoking and diabetes. Beyene excluded hormone replacement therapy users and uncertain menopausal status. Sheets `Fig 1B`, `Fig 1C` and `Fig 1D` give the AusDiab sex effects for all 746 species; since 27 December 2026 they are the source of the sex column, not a check on it, and 562 of them are confirmed against S5. The estimates adjust for age, BMI, total cholesterol, HDL-C and triglycerides. [S1 Data](https://doi.org/10.1371/journal.pbio.3000870.s037) |

```sh
input=results/runs/beyene_2020
mkdir -p "$input"
curl --fail --location --retry 2 \
  'https://journals.plos.org/plosbiology/article/file?type=supplementary&id=10.1371%2Fjournal.pbio.3000870.s024' \
  --output "$input/journal.pbio.3000870.s024.xlsx"
curl --fail --location --retry 2 \
  'https://journals.plos.org/plosbiology/article/file?type=supplementary&id=10.1371%2Fjournal.pbio.3000870.s037' \
  --output "$input/journal.pbio.3000870.s037.xlsx"
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=plasma \
  --input="$input" --output=results/runs/workflow19_beyene_plasma_20261208_verified
```

The mode reads the cleaned whole-liver lipid CSV, sample overview workbook and
RNA mouse roster. The Testes minus Ovaries fit on the 1,069 deduplicated features
checks the orientation against the released Workflow 03 limma result for the
43 shared mice. The comparison sums abundances per mouse within each
harmonized class and sum composition, then refits on the log2 scale. Human
estimates convert as `log2(1 + percent / 100)` and average on that scale within
each sum composition. Nominal human p values are retained for single published
measures. Cells for an average of multiple measures are blank. Ether aliases,
isomer tags, sphingoid bases and multi-name measurements follow James's
matching rules. The match is at sum-composition resolution, using whole-liver
lipids in mice and plasma lipids in humans.

| Panel | Plotted values |
| --- | --- |
| 1J | One row per lipid class, every matched species a point, for the mouse sex effect and both human contrasts. Rows follow the Workflow 03 class enrichment score. All three columns are tested with the same decoupleR univariate linear model, BH within the column (27 December 2026; the two human columns were an exact binomial sign test before). Tinted rows are the classes that move in at least two of the three columns: HexCer, SM, TG, PI and PE (`Figure1J_class_tests.csv`). |
| S2D | Mouse versus human species-level sex and menopause scatterplots, the 38 sphingolipids with one total double bond, and back-transformed mean log2 effects over matches within each of 22 classes with each class's matched count and direction-agreement percentage. |

20 December 2026: the mouse-against-human-menopause scatter was dropped from
Figure 1, the class panel took its letter, and the class panel was redrawn in
the style of Figure 1D. Figure S2D (S2C until the 27 December 2026 relettering) keeps both scatters and
the bar form of the class summary, so nothing left the paper. The scatters'
source CSVs retain James's Spearman p-value methods, AS 89 for its untied ranks.

The matched sphingolipids of this comparison are drawn as
[Figure 1K](../../results/current_panels.md#fig1k), not by `--cohort=plasma`:
the 70 matched sphingolipid compositions as one point each, placed by N-acyl
carbons assuming a d18:1 sphingoid base, with the bin mean where a bin holds
more than one and shaded bands at mouse C22 and human C24. The page is drawn
from `TableS3b_human_plasma_lipidome_comparison.csv` by
`scripts/reports/sphingolipid_chain_length_panels.R`
(see [Figure 2](figure_2_sphingolipid_chain_length.md)), which calls this
workflow's own `plasma_sphingolipid_panel()`.

Figure 1K covers every sphingolipid class in the matched table - Cer, SM,
HexCer, Hex2Cer, Hex3Cer and GM3 - rather than sphingomyelin alone. They share
the sphingoid backbone, so one N-acyl inference serves all of them, and SM on
its own left 26 compositions spread over 11 bins, one to three a bin. Pooling
does not create the chain-length trend: its sign is the same within each class
taken alone (Spearman rho of the mouse log2 effect against N-acyl carbons,
Cer +0.26 over 31, SM +0.15 over 26, HexCer +0.53 over 7). The highlighted bins
are unchanged and both are still positive; mouse C22 now rests on 10
compositions rather than 3 and human C24 on 12 rather than 2. On the
AusDiab-only match of 27 December 2026 C22 is no longer the largest mouse bin -
C21 reaches +0.81 on three compositions against C22's +0.55 on ten - so C22 is
the highest bin that rests on more than a handful. The human maximum is still
C24. The chain range runs to C28 because only ceramides are measured
beyond C25.

Figure 1J shows Figure 1D's classes, read from the Workflow 03 enrichment CSV
that Figure 1D itself reads, ordered by the mean mouse effect with the most
female-biased class at the top. Ether species are lumped back into PC, PE, LPC and
LPE, where `harmonised_lipid_class()` and Figure 1D already count them; the
Beyene matching splits them out by headgroup. Of the 305 matches, 294 fall in
14 of Figure 1D's 20 classes. Of the remaining 11, 6 are in GM3, Hex2Cer and
Hex3Cer, which are below `lipid_class_min_species` and so absent from Figure 1D are TG O-, which the AusDiab-only match added; all are dropped rather than
folded into HexCer or TG, which would make those rows mean something Figure 1D's
do not. Six of Figure 1D's classes have no human match and are not drawn.

The verified replay reproduces all 305 Table S3b rows from James's source and
matches all 1,069 released mouse log2 effects exactly (maximum log2
difference 0; before the 22 December 2026 deduplication it was 1,254 features
within `1.3e-14`). Figure S2D
reproduces the displayed Spearman ρ of 0.18 and 55% sign agreement for the
menopause comparison (0.15 and 54% on the both-cohort match).
The run exports `supplementary_tables/TableS3b_human_plasma_lipidome_comparison.csv`
under section 01, a set of graphics and plotted CSVs per panel, and the FCG
roster and matching audit with S2D. `panel_inputs.csv` links the input files
to each panel. `input_sha256.csv` records the workbook sources and all input
hashes. The [mouse liver replay](#published-mouse-liver-lipid-comparison)
exports Table S3a from its own source files.

## Lipid sub-class drill-downs

[S2E](../../results/current_panels.md#figs2e) and
[S2B](../../results/current_panels.md#figs2b) belong to the same section.
`--cohort=subclass` reads the same two Beyene workbooks as `--cohort=plasma`,
the FCG lipid matrix and roster, and the lipid exports of four replication
cohorts (`b6_38wk_liver_csb343`, `cf453_liver_diet_20260617`,
`cyp2c38ko_liver_20260609`, `gdx_hormone_csb177`) through
`data/metabolomics/lipid_crosswalk.csv`.

```bash
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=subclass \
  --input=results/runs/beyene_2020 --output=results/runs/subclass_panels
```

| Panel | Plotted values |
| --- | --- |
| S2E | Ether against diacyl, as a decomposition of four of Figure 1J's rows. The mouse column is every measured FCG feature of PC, PE, LPC and LPE (244 diacyl, 97 ether); the two human columns are the matched species (96, 52). Beside them, the per-mouse ether-minus-diacyl score, male minus female, with Welch's interval and a permutation p in six cohorts. |
| S2B | Male-minus-female per-mouse slope of log2 abundance on total chain length and on total double bonds, fitted jointly within each of eight rows, in four mouse cohorts, with the AusDiab regression slope beside it on its own axis. Ceramides take two rows, fitted at molecular-species level. |

Both panels are computed by `scripts/core/lipid_subclass_structure.R`, whose
header carries the methods and the limits, and drawn by
`scripts/reports/cohort_panels_subclass.R`. S2E replaces the panel built as the
unlettered `plasma_ether_lipids` between 23 and 27 December 2026; see
[its provenance](../provenance/figure_s2b_ether_lipids_20261223.md). S2E and S2B
replaced the four species-level structural regressions that were Figures
S2B-S2E, whose saved model is untouched and still draws Figures 1E-1H.

The ether score is tested by permuting the sex labels within stratum, never by a
Fisher or Mann-Whitney test across lipids: the lipids are strongly correlated and
an across-lipid test would treat them as independent. The effect is relative -
diacyl species average +0.30 log2 in gonadal males and ether species -0.05 - so
the claim is that ether species do not share the male bias of diacyl species, not
that ether lipids are higher in females. The CSB177 sham mice are the one cohort
without the split and are drawn rather than left out.

## Published mouse liver lipid comparison

[S2A](../../results/current_panels.md#figs2a) and
[Table S3a](../../results/current_panels.md#tables3) belong to
**Sexual dimorphism in hepatic lipid homeostasis is driven by gonadal sex**.
`--cohort=mouse` replays James's `figure_s2.R` comparison using the same
43 RNA-matched FCG mice and Workflow 03 feature-level fit check as the
plasma mode. The mouse effects are Testes minus Ovaries throughout.

| Filename under `--input` | Override | Published input |
| --- | --- | --- |
| `soares2017_nbm3761.pdf` | `--soares-pdf` | Figure 5 on page 9 of the publisher PDF. Panel A gives relative class changes, and B–F give male and female species means as percentages of the plotted classes. [Soares et al. (2017)](https://doi.org/10.1002/nbm.3761) · [EPFL record](https://infoscience.epfl.ch/entities/publication/634ef811-2937-477d-9465-feb62f838672) |
| `41598_2021_98702_MOESM1_ESM.xlsx` | `--surma-data` | Supplementary Data 1 sheet `Lipidomes` gives per-animal lipid amounts in pmol. The liver rows cover 12 females and 11 males across both strains and protein diets. [Surma et al. (2021)](https://doi.org/10.1038/s41598-021-98702-5) |

```sh
input=results/runs/published_mouse_lipidomes_20261208
mkdir -p "$input"
curl --fail --location --retry 2 \
  'https://infoscience.epfl.ch/server/api/core/bitstreams/b21fd14a-ffd2-4272-8e5d-af683e4ec44d/content' \
  --output "$input/soares2017_nbm3761.pdf"
curl --fail --location --retry 2 \
  'https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-021-98702-5/MediaObjects/41598_2021_98702_MOESM1_ESM.xlsx' \
  --output "$input/41598_2021_98702_MOESM1_ESM.xlsx"
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=mouse \
  --input="$input" --output=results/runs/workflow19_mouse_lipidomes_20261208_verified
```

Use a Python interpreter with `pdfplumber` on the path or set
`FCG_PANEL_PYTHON` to its executable. The digitizer calibrates each axis from
the PDF's vector ticks and measures the bars' endpoints. The lipid labels
were transcribed from the plotted order. Its 142 recovered means include
both species bars and the signed class bars. These are estimates at the
resolution of the published artwork. The replay retains the bar geometry
and leaves the Soares per-lipid p values blank.

The Soares class contrast converts the plotted female-relative-to-male
change using `-log2(1 + value)`. Species effects use the difference of log2
male and female class percentages. The FCG fits use the corresponding
per-mouse class shares. PC includes ether PC. In the PE species panel the
denominator includes PE, ether PE and LPE. The separate PE class comparison
uses PE plus ether PE. The Soares SLBPA class has no matched FCG class.

The Surma branch normalizes pmol to mol% across all measured lipids per
mouse. After harmonizing class and sum composition, it sums each composition
or class per animal and fits `log2(mol%) ~ sex + diet + genetics`. Each fit
requires at least six detected animals per sex. The class comparison omits
Surma's cholesterol-only ST class because FCG ST contains different
sterols. The FCG comparisons use summed abundances before the log2 fit.

| Comparison | Matches | Same direction | Pearson r |
| --- | ---: | ---: | ---: |
| Soares species | 62 | 47 (76%) | 0.69 |
| Soares classes | 11 | 4 (36%) | −0.22 |
| Surma species | 151 | 107 (71%) | 0.51 |
| Surma classes | 18 | 9 (50%) | −0.47 |

The 242-row replay reproduces James's matching and regression using the
independently measured Soares bars and the published Surma workbook.
S2A exports the plotted values and these descriptive statistics with the
Soares calibration, Surma fits and both mouse rosters. The CSV
`supplementary_tables/TableS3a_published_lipidome_comparison.csv` is written
under section 01. The input ledger records both publication files and the
same four FCG files used by the plasma replay.

## XO versus XX female liver lipidomics

[Figure S1F](../../results/current_panels.md#figs1f) and
[Table S5](../../results/current_panels.md#tables5) belong to
**Sexual dimorphism in hepatic lipid homeostasis is driven by gonadal sex**.
The 8 December handoff supplies the two curated MS-DIAL archives. Their TIC
headers give the same sample IDs and assignments for 14 XO and 10 XX samples
and nine pooled QC injections. The Workflow 03 saved XY minus XX contrast
supplies the FCG axis.

| Input (default `--input=data/metabolomics/xx_vs_xo_20260619`) | Override |
| --- | --- |
| `raw/neg/` (curated TIC and BMIS tables) | `--xo-neg` (directory or original ZIP) |
| `raw/pos/` (curated TIC and BMIS tables) | `--xo-pos` (directory or original ZIP) |

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=xo \
  --output=results/runs/workflow19_xo_lipidomics_FRESH
```

The four curated tables are tracked under `data/metabolomics/xx_vs_xo_20260619/` (extracted byte for byte from the two
delivered ZIPs; see its README). Rebuilding from them reproduces Table S5 and S1F exactly (2026-12-13).
The replay reads the curated tables. It removes internal
standards and selects one feature per full lipid name by highest mean QC
abundance across the two ion modes. It fits log2 TIC abundance with limma,
using XX as the reference and testing one BH family of 799 lipids.
Matching uses the species alias after the MS-DIAL pipe where present.
Figure S1F plots the 609 distinct FCG matches and highlights nominal
XO–XX p < 0.05. Spearman ρ is 0.42 overall and 0.25 after centring
both t statistics within lipid class. None of the 799 tests passes
BH q < 0.05 (the smallest is 0.44). Table S5 also preserves James's BMIS sensitivity columns.
The regenerated table matched the delivered reference within `5.0e-14`
across the numeric fields. The run records the archive and FCG fit hashes,
the roster, the selected features and the points behind the panel.

## Score-based and two-marker zonation

[Figure S14B](../../results/current_panels.md#figs14b) and
[Table S23](../../results/current_panels.md#tables23) belong to
**Distinct gonadal sex biases in pericentral and periportal hepatocytes**.
They read the per-gene statistics of the two assignments,
`results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_assignment_comparison/fcg/B1_per_gene_tstats.csv.gz`,
and the committed Table S23 summary (overrides `--per-gene` and `--summary`).
`scripts/reports/zonation_assignment_contrasts.R` fits those statistics from the zone-level counts of both assignments. The older Workflow 17
comparison used a different gene universe.

```sh
Rscript scripts/reports/zonation_assignment_contrasts.R --output=results/runs/zonation_assignment_contrasts
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=assignment \
  --output=results/runs/workflow19_zonation_assignment_20261208_verified
```

The replay retains both sets of t statistics and their original FDR in
Table S23. It recomputes Pearson r, overall sign agreement, and sign
agreement among genes with BH q < 0.05 under either assignment for all
seven contrasts. All summary values match James's reference. Four
contrasts are plotted with the two-marker fit on x and the score-based
fit on y. Zonation is PP minus PC. Gonadal sex effects are Testes minus
Ovaries. Each contrast contains the same number of tested genes, 12,838.

## Execution and validation

The reporting entry uses the R graphics packages shared by the saved-panel
workflow. The FCG count-layer check uses SeuratObject, Matrix, UCell and
BiocParallel, with serial execution for UCell. GDX, P14 and human models use
limma and edgeR, and the human blocking fit uses statmod through limma.
The CF453 and GDX workbook inputs use readxl. The production replay used
UCell 2.16.0, edgeR 4.10.7 and limma 3.68.5. The complete FCG mode loads the
2.5 GiB compressed scored object and holds its sparse RNA layer in memory
for the marker-removal check. The S14G/S13B subset uses the compact exports.
The assay mode uses limma, edgeR and SeuratObject. The two published lipid
modes use readxl, readr and limma, and the mouse replay also uses pdfplumber.
Each mode records the actual R environment in
`sessionInfo.txt`.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=cf453 \
  --input=CF453_HANDOFF --output=results/runs/cf453_qc
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=gdx \
  --input=GDX_HANDOFF --output=results/runs/gdx_hormone
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=p14 \
  --input=P14_HANDOFF --output=results/runs/p14_replay
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=human \
  --input=HUMAN_HANDOFF --output=results/runs/human_gse210077_replay
```

## Tracked supplementary tables and limma versions (12 December 2026)

Workflow 19 writes its supplementary tables only into run folders. On 12 December 2026 the
cohorts were rerun on the cluster (R 4.4.3, limma 3.62.2, edgeR 4.4.2) to track copies:

| Table | Cohort | Rerun vs canonical panel | Tracked? |
| --- | --- | --- | --- |
| S5 | `xo` | S1F byte-identical | Yes, `01_…/supplementary_tables/TableS5.csv` |
| S7 | `binding` | S4B differs only in font substitution | Yes, `02_…/supplementary_tables/TableS7_AR_ERa_binding_overlap.csv` |
| S23 | `assignment` | S14B byte-identical | Yes, `04_…/supplementary_tables/TableS23_*.csv` |
| S9 | `p14` | S5A/B coordinates move slightly | No |
| S10 | `gdx` | S5D identical, S5C bar moves 0.05 px | No |
| S14 | `human` | With limma 3.68.5: old 2I, old 2J, `human_direction_agreement`, S6F, S6G byte-identical; 2K, S6E anti-aliasing only | Yes, `02_…/supplementary_tables/TableS14_*.csv` (limma 3.68.5 run) |

The canonical panels were rendered with limma 3.68.5. On limma 3.62.2 the human direction
agreement is 505/855 = 59.1% (p = 1.3 × 10⁻⁷) instead of the cited 508/855 = 59.4%
(p = 4.1 × 10⁻⁸), and 485/845 instead of 484/845 for donors over 50. The inputs and code are
unchanged; see `FOUR_NUMBERS_INVESTIGATION_20261209.md` in the local backlog. Table S14 is now
tracked from a limma 3.68.5 run (Bioconductor 3.23 source, installed in a separate library
ahead of the default one via `R_LIBS`); it gives the cited 508/855 and 484/845. Old Fig. 2J also carries an age-group comparison (13 December 2026): an exact McNemar test over the 845 genes mouse-biased in both age runs (190 agree only for ≤50 y, 169 only for >50 y; p = 0.29), saved as `TableS14_age_comparison.csv`. Track S9 and
S10 likewise so that they agree with the panels and the text. The S9 values
match the text either way: Xist −10.06 (FDR 7.0 × 10⁻⁷), interval exclusion 68.2% in the
bottom half. The largest-effect decile is 96.7%, which the letter rounds down to 96%.

**Note added 24 December 2026: the version split above no longer exists, and the paragraph
is kept only as the record of what was seen in December.** The whole of the difference was
`voom()`'s `adaptive.span`, whose default changed from FALSE to TRUE in limma 3.66.0;
d5b2dae9 (23 December 2026) pins it to FALSE at every call, so limma 3.62.2 and 3.68.5 now
give the same fits. Measured in one checkout on 24 December 2026, `--cohort=human` under
3.68.5 and under 3.62.2: panels old 2I (now in S6E), old 2J, 2K and S6E–G pixel-identical, concordance summary
and age comparison byte-identical, per-gene statistics equal to 3.3 × 10⁻¹³. Every other
function that changed between the two versions differs only in arguments this repository
does not pass. Consequently **505/855 (59.1%, p = 1.3 × 10⁻⁷) and 485/845 are what limma
3.68.5 gives**, not 508/855 and 484/845; the McNemar test reads p = 0.39, not 0.29; and the
S6G periportal agreement is 358/663 = 54.0% at p = 0.043, not 53.4% at p = 0.087. Those are
the values the canonical panels have printed since b4754f3, so no panel needed re-rendering.
Tables S9 and S14 were re-exported on 24 December 2026 to match; S10 was already within
2 × 10⁻¹³ of the current fit and was left alone. The pinned package set is in
[`envs/R_limma_edger.txt`](../../envs/R_limma_edger.txt). The manuscript and reply letter
still quote the December values and are the coordinator's to change.

`--cohort=xo` previously failed on R builds where `readLines()` cannot read a whole zip
member from a connection pre-opened with `unz(..., open = "rt")` ("seek not enabled").
`xo_curated_lipids()` now lets `readLines()` open the member itself; the output is unchanged
(S1F byte-identical).

The p14 cohort reads its three count tables from `data/RNA/cell_type_counts/`.
