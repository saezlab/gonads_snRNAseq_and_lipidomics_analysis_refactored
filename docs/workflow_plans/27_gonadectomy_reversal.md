# Workflow 27 · Gonadectomy reversal of the hepatocyte sex programme

The manuscript (Results section 2) says that after male gonadectomy "85.0% of
sex-biased hepatocyte genes shifted opposite to their sex bias, near uniformly
across Gene Ontology modules (median r = −0.78), as did inferred transcription
factor activity (r = −0.65)". The reviewer letter expands this in the paragraph
on whether gonadal control is relayed through one route or many. Before this
workflow these numbers had no tracked code. Every input is a tracked Workflow 02
output or support file, so no new data are needed.

Run [Workflow 27](../../scripts/workflows/27_gonadectomy_reversal.R) from the repository root.

## Inputs

| Input | Content |
| --- | --- |
| `results/current/02_…/pseudobulk/ttop_full_list.RData` | Hepatocyte gonadal sex fit (`t_Hepatocytes`, BH FDR); 4,103 genes at FDR < 0.05 |
| `results/current/02_…/pseudobulk/gdxrh/gdhxr_groups_ttop_list.RData`, `gdhxr_groups_tval_df.csv` | Hepatocyte male (`testes_gonadosectomy`) and female (`ova_gonadosectomy`) gonadectomy fits; the script checks that the two files agree |
| `support/m5.all.v2023.2.Mm.symbols.gmt` | MSigDB mouse GO sets |
| `support/TF_regulons.RData` | Regulons used by `run_tf_activity` in `scripts/core/enrichment_analysis.R` |

## Method

- **Genes.** For the 4,103 sex-biased genes, the sign of the sex t is compared
  with the sign of the male-gonadectomy t.
- **GO modules.** For each GO set with at least 15 of the sex-biased genes,
  Pearson r between sex t and male-gonadectomy t over those genes. GOBP alone is
  the headline; all GO collections are reported too.
- **TF activity.** decoupleR ULM (`run_tf_activity`, minsize 20) on the three t
  vectors over the genes common to both fits; BH FDR within each condition.
  Pearson r between the sex and male-gonadectomy scores across TFs.

## Results (run 12 December 2026)

| Claim | Document | Reproduced |
| --- | --- | --- |
| Opposite-sign genes | 85.0% | 3,486 / 4,103 = 84.96% ✓ (female gonadectomy: 36.2%) |
| Gene-level reversal | — | r = −0.77 |
| TF reversal | r = −0.65, 367 TFs | r = −0.650, 367 TFs ✓ (female gonadectomy +0.12) |
| CAR (Nr1i3) sex score | −5.43, FDR 1.0 × 10⁻⁵ | ✓ |
| PPARa sex score | −5.81, FDR 2.3 × 10⁻⁶ | ✓ |
| DBP sex score | −4.72, FDR 2.9 × 10⁻⁴, "reversing to XYZ" | ✓; **male-gonadectomy score +3.38, FDR 0.038** (fills the XYZ) |
| STAT5A, STAT5B, BCL6 | "shift in the expected directions without reaching significance" | gonadectomy scores +1.42, +0.56, −0.30, all FDR > 0.5. Note: the STAT5A *sex* score is −3.11, FDR 0.043 |
| Cux2 TF | too few targets | not scored ✓ |
| Cux2 gene | sex t −5.85, FDR 2.0 × 10⁻⁵; gonadectomy t +3.62, FDR 0.19 | ✓ |
| Bcl6 gene | sex t +3.92, FDR 3.2 × 10⁻³; gonadectomy t −1.53 | ✓ (gonadectomy FDR 0.80) |
| GO modules | 2,391 modules, median r −0.78, IQR −0.82 to −0.73, 12 (0.5%) above −0.4, none metabolic | **Not reproduced** (see below) |

GO-module summaries from this workflow:

| Collection | Modules | Median r | IQR | Above −0.4 |
| --- | --- | --- | --- | --- |
| GOBP | 1,855 | −0.769 | −0.816 to −0.714 | 8 (0.4%): membrane insertion, nerve impulse, synaptic translation, skeletal morphogenesis, p53 apoptosis, ribosomal subunit biogenesis, exocytosis, receptor clustering |
| All GO | 2,423 | −0.768 | −0.816 to −0.711 | 26 (1.1%) |

Earlier exploration also tried a minimum of 10 genes (GOBP 2,480 modules, median
−0.771; all GO 3,224, −0.769). No variant gives 2,391 / −0.78 / 12. The
conclusion holds in every variant: near-uniform reversal, with only a handful of
small non-metabolic modules above −0.4.

## Vulnerabilities and notes for the text

- The GO-module figures in the manuscript and letter need either the original
  code or an update to the reproduced values. Using the GOBP row above: "1,855
  modules … median r = −0.77, IQR −0.82 to −0.71 … 8 modules (0.4%) above −0.4".
- The letter's "STAT5A … without reaching significance" is true of the gonadectomy
  shift but not of the sex score (FDR 0.043); the wording should make clear it
  refers to the shift.
- The letter's DBP placeholder can be filled: male-gonadectomy score +3.38, FDR = 0.038.
- `--validate-only` holds the GO-module values above as regression values, not as
  cited values, so the check passes while the text disagrees. Update
  `GR_MODULE_REGRESSION` if the text is aligned with a different module definition.

## Rerun and outputs

```sh
Rscript scripts/workflows/27_gonadectomy_reversal.R --validate-only
Rscript scripts/workflows/27_gonadectomy_reversal.R --output=results/runs/workflow27_gonadectomy_reversal_DATE
```

Runs in about 25 seconds. Packages: decoupleR, digest.
Outputs: `tables/sex_biased_genes_gonadectomy.csv`, `go_module_reversal.csv`,
`tf_activity_reversal.csv`, `gonadectomy_reversal_statistics.csv`,
`gonadectomy_reversal_cited_values.csv`, `input_provenance.csv`,
`session_info.txt`. The 12 December 2026 run is published at
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/gonadectomy_reversal/`.
