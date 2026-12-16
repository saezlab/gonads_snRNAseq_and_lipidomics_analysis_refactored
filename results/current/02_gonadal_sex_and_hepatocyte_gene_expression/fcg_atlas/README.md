# FCG nucleus atlas: counts, QC and cell-type proportions (Figures S4–S5A)

Workflow 19 `--cohort=atlas`, run on 13 December 2026 from the Workflow 00b
all-nucleus export of the annotated FCG object (00b run of 9 December 2026 at
commit 152eb41; checksums of `annotated.rds` and the other 00b inputs in
`nucleus_export_input_sha256.csv`; of the export itself in `input_sha256.csv`).
The S4A–E, S4F, S4H and S5A panels from this run are byte-identical to the
canonical panels.

- `fcg_atlas_nuclei.csv`: 466,412 nuclei in the object (5 XYT-WT reference
  males included), 419,906 from the 43 FCG mice (so 46,506 from the reference
  males), median 9,518 nuclei per mouse.
- `fcg_atlas_sample_qc.csv`: per-mouse nucleus counts and QC medians.
- `fcg_atlas_immune_proportion.csv`: immune-cell proportion per mouse. The
  median per-mouse proportion is 32.8% higher in gonadal females (0.142 vs
  0.107; 21 vs 22 mice; Wilcoxon p = 8.2 × 10⁻⁵).
- `Figure*_*.csv`: plotted values for S4A–E, S4F (centres), S4H and S5A. The
  per-nucleus S4F UMAP coordinates (35 MB) are not kept; they are a column of
  the 00b export.
- `marker_check.csv`, `dotplot_check.csv`, `count_matrix_check.csv`: the 00b
  export's checks against the executed figure tables and the object.
