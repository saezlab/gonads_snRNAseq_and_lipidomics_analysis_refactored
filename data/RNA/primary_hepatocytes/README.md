# Primary hepatocyte bulk RNA-seq

Gene-count matrices and sample sheets of the primary hepatocyte perturbation
experiments. Imported on 12 December 2026 from the local analysis share
(`fcgl_paper/primary_heps_rnaseq/`, `fcgl_paper/figure_source_data/` and the
sequencing sample sheets); every file, its origin and SHA-256 are listed in
[`docs/provenance/offrepo_data_import_20261212.csv`](../../../docs/provenance/offrepo_data_import_20261212.csv).

| Folder | Experiment | Used for |
| --- | --- | --- |
| `20250319transfections/` | siRNA round 1, merged gene counts and sample sheet | Figure S10B, Table S19 |
| `20250325transfections/` | siRNA round 2, merged gene counts and sample sheet | Figure S10B, Table S19 |
| `20250423transfections/` | siRNA round 3, merged gene counts (with symbols and groups), sample sheet, knockdown-efficiency raw values | Figures 4E, 6E, S9B, S10A, S10B, S17D–E, Table S19 |
| `salmon/` | CSB334 (enzyme knockdowns), CSB335 (lipid treatments), CSB336 (knockdowns): nf-core/rnaseq `salmon.merged.gene_counts_length_scaled.tsv`, with the two run sample sheets (`coldata_JC_*.csv`) | Tables S20a, S20b, S21; Figures S8C, S10–S12, S17E |

The CSB334 siRNA called Elovl1 was ordered against *Elovl3*; it depletes *Elovl1* to 25% of control.

`code.R` in each round folder is the original count-merging script, kept for
provenance. `ensembl_symbol_conversion.csv` and `fold_change_calculations.csv`
are CSV conversions of the original workbooks.

The limma results computed from these counts are tracked as
`results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS20a_*.csv`,
`TableS20b_*.csv` and `TableS21_*.csv`. The FASTQ files are to be deposited at
ArrayExpress (see the Data availability statement).
