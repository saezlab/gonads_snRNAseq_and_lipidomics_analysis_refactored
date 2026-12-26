# P4562: Cyp2c38 hetKO liver proteomics (CSB327 cohort)

Liver proteomes of the 32 CSB327 mice, the same mice as the KO lipidomics in
`data/metabolomics/cyp2c38ko_liver_20260609/`. DIA-NN, gene-level maxLFQ, delivered by the
proteomics facility as project **P4562**. P3225 is a different project: the
earlier male-versus-female TMT proteomics in `data/proteomics/`.

| File | What it is |
|---|---|
| `P4562_QuantUMS_PGlevel1_filtered_report_uniqueGenes_maxLFQ_matrix.tsv` | Facility gene-level maxLFQ matrix, 8,999 proteins x 32 mice. Byte-identical. |
| `P4562_metadata.csv` | Facility sample metadata (`metadata.csv` in the delivery). Byte-identical. |
| `P4562_sample_key_csb327.csv` | One row per mouse: CSB327 ID, mouse label, sex, genotype, both facility names, lipidomics sample ID. |
| `P4562_input_manifest.csv` | Bytes and SHA256 of the three files, with their origin. |

Workflow 11 reads these files (phase 4, protein-lipid pairing). Run
`Rscript tests/test_cyp2c38_protein_pairing.R` to verify bytes and key rules.

## How the facility named the samples

The samples were measured in the order of the CSB327 sheet. Within each
condition, replicate numbers follow tube order. The sheet has **9 male hetKO and
7 male WT**, not 8 and 8. Tube 11 (mouse 27) is male hetKO in every CSB327
record, which breaks the sheet's repeating four-tube pattern.

The facility used two numbering schemes, and they disagree for male hetKO:

| Mouse | `.tsv` column | `metadata.csv` `ID` and `Full_dataset_V1.csv` |
|---|---|---|
| csb327-11 | `Intensity_Male_KO_REP3` | `Male_KO_rep3` |
| csb327-12 | `Intensity_Male_KO_REP3_2` | `Male_KO_rep4` |
| csb327-16 | `Intensity_Male_KO_REP4` | `Male_KO_rep5` |
| … | … | … |
| csb327-32 | `Intensity_Male_KO_REP8` | `Male_KO_rep9` |

So `Male_KO_REP4` and `Male_KO_rep4` are **different mice**. Male WT keeps the
same numbers in both schemes and has no replicate 3. Join through the key,
never by replicate number.

## Checks made when the key was built (2026-12-09)

- All 32 tubes used once. Every facility column's sex and genotype match the
  CSB327 sheet.
- Sex: a score from female-biased (Cyp2b9, Fmo3, Cyp2a4, Cyp3a44, Cyp2b13,
  Sult2a8) minus male-biased (Cyp7b1, Cyp4a12a, Slco1a1, Cyp2d9, Hsd3b5) proteins
  is positive in all 16 female and negative in all 16 male columns.
- Genotype: in females, every hetKO has less CYP2C38 than every WT. Tube 11 sits
  at the male hetKO level, below every male WT.
- The order within a condition cannot be checked from the data. It rests on the
  facility's statement that samples were measured and numbered in sheet order.
  The original column numbers also equal the four-tube block of each tube.

## Normalisation

The facility filter (at least 2 razor peptides; quantified in at least 75% of
replicates of at least one condition) keeps 8,349 proteins.
`limma::normalizeQuantiles` on their log2 intensities, zeros as missing,
reproduces the facility's normalised values exactly. So CYP2C38 per mouse equals
the values plotted in Figure 4I. CYP2C38 is undetected in csb327-16, csb327-28 and
csb327-32 (all male hetKO).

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
