# P4562: Cyp2c38 hetKO liver proteomics (CSB327 cohort)

Liver proteomes of the 32 CSB327 mice, the same mice as the KO lipidomics in
`data/metabolomics/cyp2c38ko_liver_20260609/`. DIA-NN, gene-level maxLFQ, delivered by the
proteomics facility as project **P4562**. P3225 is a different project: the
earlier male-versus-female TMT proteomics in `data/proteomics/`.

| File | What it is |
|---|---|
| `P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv` | Gene-level maxLFQ matrix, 8,999 proteins x 32 mice. |
| `P4562_metadata.csv` | One row per matrix column: condition, file and sample ID. |
| `P4562_sample_key_csb327.csv` | One row per mouse: CSB327 ID, mouse label, sex, genotype, sample name in both assays, and the facility's original names. |
| `P4562_input_manifest.csv` | Bytes and SHA256 of the three files, and of the facility originals. |

Workflow 11 reads these files (phase 4, protein-lipid pairing). Run
`Rscript tests/test_cyp2c38_protein_pairing.R` to verify bytes and key rules.

## Sample names

Every table here names a sample by its mouse, with the same name as the lipidomics:
`Cyp-11_M-KO` is CSB327 tube 11, male, hetKO. Protein columns are
`Intensity_Cyp-11_M-KO`. Only the names were changed; the values are the facility's.

The facility's names are kept in the key (`facility_matrix_column`, `facility_ID`).
Its REP number is the four-tube block of the CSB327 sheet. The sheet has 9 male
hetKO and 7 male WT: block 3 holds two male hetKO (tubes 11 and 12) and no male WT,
so there is no `Male_WT_REP3`, and the two block 3 names are `Male_KO_REP3` and
`Male_KO_REP3_2`.

| Mouse | Facility `.tsv` column | Facility ID |
|---|---|---|
| Cyp-11 | `Intensity_Male_KO_REP3_2` | `Male_KO_rep4` |
| Cyp-12 | `Intensity_Male_KO_REP3` | `Male_KO_rep3` |

Those two names do not say which tube is which. They were assigned from the data:

- PLIN2 protein tracks the triglyceride fraction of the same mouse. Within male
  hetKO the permutation p is 0.0005 with this assignment and 0.051 with the reverse.
- A protein-to-lipid model trained on the other mice picks the right partner in up
  to 95 of 98 pairs of known identity, and favours this assignment in all six
  settings tried.
- Cyp-11 is recorded with belly wounds. `REP3_2` has the highest acute-phase
  proteins (ORM1, ORM2, HP, SAA1) of the nine male hetKO.

## Checks

- All 32 tubes used once. Every facility column's sex and genotype match the
  CSB327 sheet.
- Sex: a score from female-biased (Cyp2b9, Fmo3, Cyp2a4, Cyp3a44, Cyp2b13,
  Sult2a8) minus male-biased (Cyp7b1, Cyp4a12a, Slco1a1, Cyp2d9, Hsd3b5) proteins
  is positive in all 16 female and negative in all 16 male columns.
- Genotype: in females, every hetKO has less CYP2C38 than every WT. Male ranges
  overlap: Cyp-11 (19.70 log2) lies within male WT (19.59 to 20.34), so the
  protein alone does not separate the genotypes. Genotypes follow the lipidomics
  sample sheet (`cyp2c38ko_liver_20260609_samples.csv`).

## Normalisation

The facility filter (at least 2 razor peptides; quantified in at least 75% of
replicates of at least one condition) keeps 8,349 proteins.
`limma::normalizeQuantiles` on their log2 intensities, zeros as missing,
reproduces the facility's normalised values exactly. So CYP2C38 per mouse equals
the values plotted in Figure 4I. CYP2C38 is undetected in Cyp-16, Cyp-28 and
Cyp-32 (all male hetKO).

## Facility analysis results (added 12 December 2026)

`data_analysis_results_V1/` holds the proteomics facility's analysis of P4562
(`Full_dataset_V1.csv` with normalised intensities, `Limma_results_V1.csv`, PCA,
clustering and the differential-expression GO enrichments), produced by
`JamesCleland_P4562_QuantUMS_PGlevel1_V1.Rmd` with the DIA-NN settings in
`DiaNN_methods.txt`; `P4562_QuantUMS_PGlevel1_filtered_report_ProteinGroups_maxLFQ_matrix.tsv`
is the protein-group matrix. `figure_3.R` reads `Full_dataset_V1.csv` and
`Limma_results_V1.csv` for Figure 4I. Not copied: the peptide matrix (48.8 MB)
and the three `GO_enrichment_SampleIdentification_*` tables (8–65 MB), which no
figure or number uses, and the facility R workspace. Origins and SHA-256 are in
`docs/provenance/offrepo_data_import_20261212.csv`.
