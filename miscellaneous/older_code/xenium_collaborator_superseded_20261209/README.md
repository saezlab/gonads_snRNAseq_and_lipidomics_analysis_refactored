# Collaborator Xenium scripts (superseded 9 December 2026)

These four notebook-style scripts are the collaborator's original Xenium analysis. They
produced the retained workbooks under
`results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/liver4g_Xenium_DGE_results_2024_08_06/`
(Tables S13 and S25, and the data behind Figures 2F and 4D). They are kept unchanged so that
those workbooks can be traced. They are not current entry points.

| Script | What it did |
| --- | --- |
| `00_infer_doublets.py` | Found touching nuclei in the nucleus boundaries (1 µm buffer) and wrote their connected components |
| `01_merge_doublets.py` | Clustered the cells on the marker genes, mapped Leiden clusters to cell types by hand, merged touching same-type hepatocyte pairs and assigned cores and sex from the microarray grid |
| `02_compositional_analysis.py` | Plotted cell-type and merged-cell composition by core and sex |
| `03_DGE_analysis.py` | Ran the Scanpy Wilcoxon contrasts and wrote the workbooks and volcano plots |

[Workflow 10](../../../docs/workflow_plans/10_xenium_analysis.md) replaces them. It starts
from the public data (BioImage Archive S-BIAD3448), applies the frozen cell-type annotation,
and reproduces every retained sheet.

Points to know before reading these scripts:

- The sex labels of the two columns of cores are swapped: the cores at x < 5000 µm are male.
  Sheets written for the "male" group are therefore female versus male.
- They read `data_raw/`, `data_tidy/` and `figures/` relative to the working directory,
  which no longer exist here.
- They do not run in a fresh process: `03` uses `adata` before defining it, and `00` looks
  up component sizes by row number instead of `cell_id`. `02` writes
  `figures/doublet_freq_core.pdf` twice, so the second plot replaces the first.

The [relocation ledger](../../../docs/provenance/script_relocations_20261203.csv) lists
their original paths, sizes and SHA-256; the release resolver maps the original paths here.
The empty placeholder `README.md` of the original folder was not kept.
