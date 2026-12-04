# Workflow 19 · Nucleus and follow-up cohort panels

[Workflow 19](../../scripts/workflows/19_manuscript_cohort_panels.R) is the entry
point for the December collaborator handoffs. Run it from the repository root.
Each cohort is independent. Select particular panels with `--panels=CSV` and
set an input filename explicitly with the corresponding `--KEY=PATH`.
Use `--validate-only` for the same input and numerical checks in memory or
`--output=FRESH_DIRECTORY` for a render. The output contains section-organized
PDF, SVG and 300 dpi PNG panels, plotted source CSVs, supplementary tables,
input SHA-256 values, and R session information.

The five subdirectories of `../James_code_base/for_aurelien_20261204` supply
the production handoff. The [handoff manifest](../provenance/james_cohort_inputs_20261204.csv)
records the input filenames, byte counts, SHA-256 values and roles. Each run also
records the exact repository references it read. Keep the scored objects and
nucleus-level inputs in the local handoff directory.

## FCG nuclei and executed marker sets

[4A](../../results/current_panels.md#fig4a),
[S17B](../../results/current_panels.md#figs17b),
[S18A](../../results/current_panels.md#figs18a),
[S19A](../../results/current_panels.md#figs19a) and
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
| `pcppheps_score.rds` | `--object` | RNA normalised and counts layers for S18A and the marker-removal case in S19A |

- 4A divides each zone's count by **all** hepatocyte nuclei from that mouse.
  The exported tests compare gonadal groups per zone with two-sided
  Wilcoxon rank-sum tests. This is the quantitative component beside the cartoon.
- S17B verifies the assignment from globally standardised PC and PP UCell scores.
  It uses only scorable nuclei for the histogram and separately counts unassigned nuclei.
- S18A takes the ten most zone-specific detected candidates per pole using
  average linear expression and the declared log ratio. The dot size is
  detection percentage and the colour is the within-gene scaled log mean.
  The plot uses both assigned zones and the repository plotting devices.
- S19A and Table S22 use **assigned** nuclei in the PC and PP denominators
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
FCG. Gsta3 and Cps1 are the markers removed in the S19A re-score. These checks
establish the executed FCG list. Other cohorts need their own marker ledgers.

Aggregating the supplied RNA counts by mouse and assigned zone reproduced
all 1,730,578 count entries in the frozen Workflow 05 transport across all
86 paired profiles. This connects the nucleus replays to the released
zonal fits.

```sh
Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=fcg \
  --input=FCG_HANDOFF --panels=4A,S17B --output=results/runs/fcg_nuclei
```

Omit `--panels` for the additional scored-object panels and Table S22.

## GDX hormone replacement

[S8C](../../results/current_panels.md#figs8c), [S8D](../../results/current_panels.md#figs8d)
and [Table S10](../../results/current_panels.md#tables10) accompany
**Sexual dimorphism in hepatocyte gene expression is driven by gonadal sex**
and the related hepatic lipid-homeostasis results. The new analysis uses
the eight-group csb177 branch of `preprocessing_02_gdx_snrnaseq.R` and Data
3–4 of `figure_s8.R`. Workflows [02](02_fcg_pseudobulk_analysis.md) and
[03](03_fcg_lipidomic_analysis.md) supply the historical vehicle-only context.

| Filename under `--input` | Override | Use |
| --- | --- | --- |
| `gdx_hormone_roster_44mice_pump_status.csv` | `--metadata` | Preferred mouse/group/pump roster with fitted inclusion flags. The fallback is `sci_metadata.xlsx`, sheet `metadata`. |
| `gdx_pseudobulks_8group.rds` | `--rna` | S8C raw hepatocyte pseudobulk counts for the eight retained groups |
| `lipidomics_gdxhr_merged_38mice.csv` | `--lipids` | S8D source named species table. The original 44-mouse merged export also works with the confirmed roster. |

The six failed-pump exclusions leave group sizes 6, 6, 5, 6, 3, 4, 4 and 4
in order `f_g_e, f_g_t, f_g_v, f_s_v, m_g_e, m_g_t, m_g_v, m_s_v`. The
workflow aligns exact mouse IDs across metadata and each assay. Hepatocyte
counts use edgeR `filterByExpr`, TMM, and limma-voom. Lipids use limma on log2
intensities after excluding internal standards. The seven contrasts are
male-minus-female sham, GDX-minus-sham within each sex, and estradiol or
testosterone versus GDX vehicle within each sex. Each contrast has its own
feature-level BH family. The panels show descriptive Spearman concordance
with the sham sex t-axis among its q < 0.05 features and the percentage of
effects in the same direction as the male pattern.

The 44-mouse roster matches the source workbook and the fitted 38-mouse CSV.
Reapplying James's largest mean QC intensity rule to the two MS-DIAL exports
reproduced the selected mode and the intensities for all 1,210 species in the
supplied 38-mouse table. The 19 retained vehicle columns agree with the
released vehicle-only table to its recorded precision (maximum absolute
difference `5.0e-8`). The lipid fit tests 1,207 species and reproduces the 380
sham-sex effects and other contrast-level BH counts in James's script.

The count-based RNA fit tests 14,959 genes. The local edgeR 4.10.7 and limma
3.68.5 fit gives 901 significant sham-sex effects, 56 male GDX effects and 5
male estradiol effects. James's script records 902, 57 and 7, respectively.
The S8C panel and Table S10a use the local fit. The December S8C legend still
cites 902. The author-script benchmarks lack a
matched R session record, so the source of the differences is unresolved.

## CF453 Western-diet QC

[S24A](../../results/current_panels.md#figs24a) belongs to
**Sex-specific impact of chronic Western diet on gene-lipid associations**.
`preprocessing_03_wdsd_snrnaseq.R` and `figure_s24.R` supply the nucleus
handoff and presentation. [Workflow 14](14_cf453_standalone_figure6.md)
supplies the released lipid intake and sex-by-diet metadata for 28 mice.

| Filename under `--input` | Override |
| --- | --- |
| `cell_metadata.csv` for all nuclei and scANVI labels | `--cells` |
| `zonation_score_per_nucleus.csv.gz` for hepatocyte nuclei and the sequencing sample-to-animal map | `--scores` |
| `qc_cells_per_sample.csv` for the independent nuclei-count cross-check | `--qc` |
| `Supplementary_file_1.xlsx`, sheet `Mouse_phenotypes` | `--phenotype` |

The entry checks the one-to-one map from RNA library to CF453 mouse, the
matching sex/diet labels, the seven mice per group, and the all-nucleus count
difference against the independent QC export. Body and liver weights, nucleus
and assignment counts, hepatocyte UMI and feature medians, and lipid intensity
metrics are displayed per mouse. The handoff contains 293,481 all-nucleus
records. The maximum relative count difference from the independent QC export
is 0.48%. One missing liver weight affects the liver-weight and liver/body facets.
The log₂ intensity facet uses a mathematical subscript in the vector export.

## P14 pre-pubertal hepatocytes

[S8A](../../results/current_panels.md#figs8a),
[S8B](../../results/current_panels.md#figs8b) and
[Table S9](../../results/current_panels.md#tables9) use `p14_pseudobulks.rds`
from James's `preprocessing_05_p14_snrnaseq.R` (override `--p14`). The local
original adult count objects are `data/RNA/fcg_pseudobulks.rds` and
`data/RNA/gdx_pseudobulks.rds` (overrides `--fcg` and `--gdx`).
They are the 43-mouse FCG and 22-mouse vehicle GDX branches of
[Workflow 02](02_fcg_pseudobulk_analysis.md). They supply the count-based
adult reference used by James's Data 1–2 in `figure_s8.R`.

All three runs use count filtering, TMM, voom and limma. The adult FCG contrast
is testes minus ovaries, the GDX contrast is male GDX minus male sham, and
the six P14 profiles are fit male minus female with three mice per group.
The gonad-dependent set uses adult FCG q < 0.05 and a reversed male GDX t.
S8A shows the 364 matched genes with absolute adult log2 fold change ≥ 1 and
five sex-chromosome markers. Of these 364 genes, 340 meet the nominal effect-size
threshold and 325 of those have P14 intervals excluding the adult point
estimate. Median absolute log2 fold change is 1.52 in adults and 0.17 at P14.
The markers show the expression signal used for P14 sex assignment.

S8B ranks all 3,220 matched gonad-dependent genes by absolute adult log2 fold
change and divides the ranking after 10%, 25% and 50%, rounding the ranks down.
A gene meets the nominal two-sided p = 0.05 effect-size threshold when its
absolute adult estimate is at least the half-width of its moderated 95% P14
interval. The interval-exclusion calculation treats the signed adult point
estimate as the comparison value. For each band, the bar uses the genes
meeting the threshold as its denominator. Its parenthetical label uses all
genes in the band. `TableS9_interval_exclusion_by_adult_effect.csv` records
the three counts and both percentages for all four bands and supplies the
same values as `FigureS8B_points.csv`.
The S8A–B fold-change axes use mathematical subscripts in the vector PDFs.

With the byte-identical local adult source copies, edgeR 4.10.7 and limma
3.68.5, both James's equations and Workflow 19 gave 3,283 reversals of 3,938
matched genes and 924 of 985 in the top adult `|t|` quartile. James's recorded
check gives 3,279 of 3,932 and 921 of 983. The workflow records both sides of
the check and uses the reproducible local gene set. The six supplied P14
profiles yield 3,220 overlapping adult gonad-dependent genes, with 54.8%
direction agreement and zero genes meeting P14 BH q < 0.05 in that set.

## Human liver snRNA-seq

[2I–K](../../results/current_panels.md#fig2i),
[S9](../../results/current_panels.md#figs9a) and
[Table S14](../../results/current_panels.md#tables14) connect to the
hepatocyte gene-expression section. [S21](../../results/current_panels.md#figs21a)
connects to the zonation section. [Workflow 02](02_fcg_pseudobulk_analysis.md)
supplies the whole-hepatocyte gonadal and chromosome contrasts for 2J–K and
S9B. [Workflow 05](05_zonation_analysis.md) provides the paired-zone average
sex contrast for 2I and S9A, and the zone-specific contrasts for S21B.
The 05 interaction t is reversed on import to report PC sex bias minus PP.

| Filename under `--input` | Override |
| --- | --- |
| `human_rahman_zone_pseudobulk.rds` | `--pseudobulk` |
| `human_rahman_orthologs_resolved.csv` | `--orthologs` |
| `human_rahman_cells.csv.gz` for S21A | `--cells` |
| `human_rahman_fitted_donors.csv`, automatically used when present | `--donors` |

The entry reproduces the donor-zone limma-voom design with
`duplicateCorrelation`, seven named contrasts and at least 20 nuclei per
donor-zone profile. The two age groups use the full deposited age intervals,
≤50 and >50 years. The code applies James's sex-linked exclusion and reciprocal
one-to-one orthologue rule. Direction agreement uses the frozen mouse threshold
`|t| > 5.4` and gives the two-sided binomial p-value, exact interval, and gene
denominator. Correlations are Spearman over all eligible matched genes.
The binomial calculation uses genes as trials, which can be correlated.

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

The November 2J and 2K PDFs agree with the replayed Spearman coefficients at
their displayed precision. The November 2I PDF displays p = `1.4e-5` and
`1.1e-4` for the two age groups. The verified fits against the released
Workflow 05 mouse statistics give `4.08e-8` and `2.62e-5`, with denominators
855 and 845. Use the replay estimates and the explicit mouse reference for
manuscript updates. The archived PDFs are identified by hash in the snapshot.

## Execution and validation

The reporting entry uses the R graphics packages shared by the saved-panel
workflow. The FCG count-layer check uses SeuratObject, Matrix, UCell and
BiocParallel, with serial execution for UCell. GDX, P14 and human models use
limma and edgeR, and the human blocking fit uses statmod through limma.
The CF453 and GDX workbook inputs use readxl. The production replay used
UCell 2.16.0, edgeR 4.10.7 and limma 3.68.5. The complete FCG mode loads the
2.5 GiB compressed scored object and holds its sparse RNA layer in memory
for the marker-removal check. The 4A/S17B subset uses the compact exports.
All five modes record the actual R environment in `sessionInfo.txt`.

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
