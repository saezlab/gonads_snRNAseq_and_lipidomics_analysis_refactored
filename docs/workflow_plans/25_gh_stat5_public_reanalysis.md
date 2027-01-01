# Workflow 25 · GH/STAT5 public reanalysis

The reviewer letter (Reviewer 1 point 12, Reviewer 2 points 2 and 6) tests
whether the gonadal hepatocyte programme is relayed by the growth hormone
(GH) / STAT5 axis, using three public perturbations of that relay that we did
not generate. The letter promises the code in this repository. The workflow
produces the new Figure S6A–D (extending the GH-responsive transcription
factor panel S4D) and Table S32.

Run [Workflow 25](../../scripts/workflows/25_gh_stat5_public_reanalysis.R)
from the repository root.

## Inputs

| Input | Content | Use |
| --- | --- | --- |
| `results/current/02_gonadal_sex_and_hepatocyte_gene_expression/pseudobulk/ttop_full_long.csv` | FCG hepatocyte pseudobulk limma tables ([Workflow 02](02_fcg_pseudobulk_analysis.md)) | Testes vs Ovaries for every test; the five other contrasts for the gonadal-versus-chromosomal comparison |
| GSE103885 `GSE103885_STAT5KO_RNAseq.xlsx` | Hepatocyte *Stat5a/b* knockout (Hao and Waxman 2021); intact and knockout male-vs-female edgeR, n = 2 per group | Intact sex axis, attenuation without STAT5, intact-liver FPKM for expression matching |
| GSE93381 `…_rRNAdepleted.xlsx` | GH pulse 30, 90 and 240 min in hypophysectomised male liver, rRNA-depleted (Connerney et al. 2017), n = 2 | GH-responsive = edgeR adjusted p < 0.05 at any time point (gene-body columns) |
| GSE93379 `…_PolyA.xlsx` | The same GH-pulse design, poly-A library | Replication of GH responsiveness between library preparations only |
| GSE196015 `…_AAV8-STAT5ca.xlsx` | AAV8 constitutively active STAT5b in male liver (Lau-Corona et al. 2022) | Feminisation test |

The four GEO workbooks are public but not shipped. `--fetch` downloads them to
`data/RNA/public_gh_stat5/` (gitignored), and every run checks bytes and
SHA-256 against [the manifest](../provenance/gh_stat5_public_tables.csv)
before reading. The recorded files were retrieved on 5 December 2026 and were
byte-identical on GEO on 12 December 2026.

Gene symbols are matched directly. The Waxman workbooks use an older RefSeq
vintage, so five symbols are mapped first: Ptplad1→Hacd1, Ptplad2→Hacd2,
Ptplb→Hacd3, Tmem189→Peds1, Fam57b→Tlcd3b. Signed fold changes (−2 = two-fold
down) are converted to log2. Where a symbol repeats, its first row is kept.
The run stops if marker genes (Elovl3 and Cyp7b1 against Cyp2b9 and Cyp3a41b;
Ddx3y, Uty and Kdm5d against Xist) disagree with any contrast label: three
labels were inverted in Workflow 02 before 9 December 2026.

## Tests

GSE103885 and GSE93381 have two mice per group. Their edgeR FDR is very
conservative, so loss of significance is never read as STAT5 independence;
attenuation is measured on effect sizes. Every selection that conditions on the
statistic it then summarises is reported beside one that does not.

| Question | Statistic |
| --- | --- |
| Same sex axis? | Spearman ρ and direction agreement of the FCG effect (SD, see the unit note below) with intact male-vs-female log2FC, under four gene selections |
| STAT5 dependence | Median attenuation `1 − |KO log2FC| / |intact log2FC|`, under four selections; regression-to-the-mean control with knockout and intact swapped |
| GH-pulse enrichment | Fisher odds ratio of GH responsiveness in FCG-significant genes; the same within deciles of intact-liver FPKM |
| Graded with gonadal effect? | GH-responsive fraction by quintile of the absolute FCG effect (SD), against the expression-matched rate in non-significant genes |
| Feminisation by STAT5ca | Odds that a STAT5ca-responsive gene is repressed if FCG male-biased versus female-biased; raw and within expression deciles |
| Gonadal versus chromosomal arm | For each of six FCG contrasts, observed attenuation against the attenuation expected from intact effect size alone (all GSE103885 genes, bins 0, 0.1, 0.25, 0.5, 1, 2 on |log2FC|) |

Odds ratios are sample odds ratios `(a·d)/(b·c)` with two-sided Fisher exact p.
"Expression-matched" odds ratio means the Mantel–Haenszel common odds ratio
over the deciles, which is the value the manuscript and the letter report
(decided 1 January 2027). The unweighted geometric mean of the per-decile odds
ratios, 1.74, is kept beside it as a sensitivity: it weights a decile of a few
hundred genes like one of several thousand, and the Mantel–Haenszel estimate
also carries a p value.

## Results (run 12 December 2026)

17,920 genes merge between FCG hepatocyte Testes vs Ovaries and GSE103885.

| Claim in the letter | Selection | n | Value |
| --- | --- | ---: | ---: |
| Same axis, ρ | FCG FDR < 0.05 and FCG effect > 1 SD | 451 | 0.856 |
| Same axis, direction agreement | same | 451 | 88.9% |
| Restricted (not relied on) | FCG and intact FDR < 0.05 | 222 | ρ 0.849; 98.6%; attenuation 57.9% |
| Attenuation, lower bound | FCG FDR < 0.05 only | 3,743 | 32.3% |
| Attenuation, upper bound | FCG FDR < 0.05 and intact |log2FC| > 1 | 402 | 58.7% |
| Swapped-role control | FCG and knockout FDR < 0.05 | 117 | −20.8% |
| GH-pulse OR, unmatched | all merged genes | 17,920 | 2.56 (p = 1.8 × 10⁻⁵³) |
| GH-pulse OR, expression-matched | 10 FPKM deciles | 14,364 | **1.50** (Mantel–Haenszel, p = 1.0 × 10⁻¹¹; geometric mean 1.74) |
| Gradient, top two quintiles | FCG-significant, by absolute FCG effect (SD) | 748, 749 | 19.4%, 24.7% against 11.5% expected |
| STAT5ca feminisation OR | FCG-significant, STAT5ca FDR < 0.05 | 452 | 13.97 (p = 4.2 × 10⁻³⁴) |
| STAT5ca OR, expression-matched | 9 informative deciles | 449 | 15.68 (Mantel–Haenszel 15.56) |
| GH-pulse library agreement | GSE93381 vs GSE93379 | 24,195 | OR 26.4 |

Gonadal versus chromosomal arm (`gonadal_vs_chromosomal_attenuation.csv`):

| Contrast | Arm | Significant genes | Median FCG effect, |SD| | Observed attenuation | Expected from effect size |
| --- | --- | ---: | ---: | ---: | ---: |
| Testes vs Ovaries | gonadal | 4,103 | 0.43 | 32.3% | −9.9% |
| XXT vs XXO | gonadal | 2,201 | 0.60 | 34.7% | −4.0% |
| XYT vs XYO | gonadal | 2,048 | 0.58 | 37.5% | +1.0% |
| XY vs XX | chromosomal | 20 | 1.23 | 3.9% | 38.6% |
| XYO vs XXO | chromosomal | 35 | 1.01 | 5.5% | 42.8% |
| XYT vs XXT | chromosomal | 18 | 1.53 | 0.9% | 36.5% |

Named enzymes (`named_enzymes.csv`): Elovl3 intact +5.51 → knockout +0.95,
GH pulse at 90 min −4.96, STAT5ca −3.13 (FDR 2.5 × 10⁻⁵); Cers6 −1.37 → −0.02,
GH pulse and STAT5ca not significant (FDR 0.094 and 0.27).

## Vulnerabilities and notes for the text

- **24 December 2026, units.** The FCG axis of this workflow is **not** a log2
  fold change. [Workflow 02](02_fcg_pseudobulk_analysis.md) fits limma on the
  Seurat `scale.data` layer, so `fcg_logFC` (the column name is limma's and is
  kept) is a difference of mean per-gene z-scores, in standard deviations across
  pseudobulk profiles; checked over all 20,123 genes, max discrepancy
  1.8 × 10⁻¹⁵. Every `wx_*`, `gh_*` and `ca_*` column here **is** a log2 fold
  change, taken from the authors' processed GEO tables. Spearman ρ, direction
  agreement, attenuation and every odds ratio are invariant to the FCG scale, so
  no value in this plan moved; what changed is what the panel and the text call
  that axis. Figure S6A's x title now reads "FCG hepatocyte difference, testes
  vs ovaries (SD)" and its y title still reads "Intact liver log2FC". The
  `fcg_abs_logfc_gt1` selection is a **one-standard-deviation** cut on the FCG
  effect, not a two-fold cut; the manuscript sentence and the Figure S6A legend
  that call it "|log2FC| > 1" need the same correction.

- The letter described 88.9% as agreement "among genes with |log2FC| > 1 in
  intact liver". The threshold that gives 88.9% (and ρ = 0.856) is on the FCG
  effect, which is in SD and not in log2 units (see the unit note above). On
  intact-liver |log2FC| > 1, a genuine two-fold cut, the values are 85.3% and
  ρ = 0.714 (n = 402). The accepted letter of 24 December 2026 no longer carries
  this sentence; the manuscript Results and the Figure S6A legend do.
- The expression-matched GH-pulse odds ratio depends on the estimator: 1.50 by
  Mantel–Haenszel, 1.74 as an unweighted geometric mean of decile odds ratios.
  Both exceed 1 (Mantel–Haenszel p = 1.0 × 10⁻¹¹). **Settled 1 January 2027:**
  the reported value is 1.50, the estimator the enzyme sections already use, and
  Figure S6C draws its dashed line there; 1.74 stays in the tables as a
  sensitivity. The highest-expression decile runs the other way (OR 0.73).
- FCG-only attenuation was 32.2% (n = 3,742) in the 5 December diagnostic,
  which matched without the alias map and so dropped Hacd2. It is 32.3% here;
  the letter's "32%" is unchanged. Every other cited value reproduces exactly.
- The chromosomal contrasts have 18–35 significant genes, one or two of which
  would be GH-responsive at the 5.9% background, so their GH odds ratios are
  not reported as evidence; the arm comparison rests on attenuation.
- Panel-level GH enrichment across the 97-enzyme chain-length panel
  (letter: p = 0.109) is computed by [Workflow 26](26_enzyme_panel.md) from this
  workflow's gene table: 7 of 26 sex-biased vs 7 of 61 other expressed enzymes,
  OR 2.84, p = 0.109.
- The Tier 2 human analyses staged with this work (GTEx v8 sex-biased genes,
  ST000915 human liver lipidomics) are not cited by the manuscript or the
  letter and are not ported.

## Rerun and outputs

```sh
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --fetch
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --validate-only
Rscript scripts/workflows/25_gh_stat5_public_reanalysis.R --output=results/runs/workflow25_gh_stat5_DATE
```

`--validate-only` recomputes every statistic and stops unless each value the
letter cites reproduces at the precision quoted, along with the Elovl3 and Cers6
values and the 18–35 chromosomal gene counts. It writes nothing. A run takes
under a minute. Packages: readxl, readr, dplyr, tidyr, digest, ggplot2, ggrepel,
svglite, ragg.

Outputs under `tables/`: `gh_stat5_statistics.csv` (every statistic with
selection, n and p), `gh_stat5_cited_values.csv` (cited against reproduced),
`fcg_vs_gh_stat5_genes.csv` (one row per merged gene),
`stat5ko_attenuation_by_selection.csv`, `stat5ko_attenuation_by_intact_effect.csv`,
`gh_pulse_enrichment_by_expression_decile.csv`, `gh_pulse_by_gonadal_effect_quintile.csv`,
`stat5ca_feminisation.csv`, `gonadal_vs_chromosomal_attenuation.csv`,
`named_enzymes.csv`, `gh_pulse_library_agreement.csv` and
`TableS32_gh_stat5_public_reanalysis.csv` (Table S32: the per-gene columns of
the merged table); panels `panels/FigureS6A`–`J` (PDF; plain renders
from the tables above: G same axis with Elovl3 and Cers6 circled, H gonadal
versus chromosomal attenuation, I GH-pulse enrichment by expression decile,
J STAT5ca feminisation) with their data in `source_data/FigureS6A.csv`–`J.csv`;
plus `input_provenance.csv` and `session_info.txt`. The 12 December 2026 run,
with the panels added the same evening (tables byte-identical), is published at
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gh_stat5_public_reanalysis/`.
