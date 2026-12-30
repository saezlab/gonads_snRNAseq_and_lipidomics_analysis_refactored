# RNA input files

Only aggregated pseudobulk CSV inputs are distributed in the Git tree. Every RNA CSV must be strictly smaller than 50,000,000 bytes. RNA/Seurat `.rds`, `.RData` and other single-cell object formats remain local and are excluded from the commit.

- `scaled_RNA_{1,2,3}.csv`, metadata: existing main-study pseudobulk interfaces.
- `scaled_RNA_gdxhr_{1,2,3}.csv`, metadata: existing whole-cell-type validation interfaces.
- `pseudobulk_csv/`: seven manifest-verified exports of supplied counts, normalized/scaled values and aggregate-profile metadata, including the current expanded-marker inputs.
- `cell_type_counts/`: counts-only pseudobulks written by `scripts/maintenance/export_cell_type_counts.R`: per cell type for the FCG, gonadectomy, hormone replacement, postnatal day 14 and ploidy-sorted cohorts, and per hepatocyte zone for the gonadectomy, hormone replacement and ploidy-sorted cohorts. The two `*_two_marker_zonation` folders hold the zones assigned by Cyp2e1 and Cyp2f2 alone (Figure S14B, Table S23).
- `enzyme_panel/`: the 97-enzyme chain-length and saturation panel list, with the as-run t and FDR kept for comparison, and the expanded 366-gene lipid-structure panel built from Gene Ontology with the terms it reads. See `enzyme_panel/README.md`; the expanded list was defined in December 2026 and is not a stated panel.
- `public_gh_stat5/`: gitignored download target for Workflow 25's public GEO workbooks.
- `zonation/current/`: local original expanded-marker objects, public scoring provenance and small compatibility CSVs.
- `wd/`, `wdsd/`: local original comparison-cohort objects; corresponding public exports are in `pseudobulk_csv/`.

CSV columns represent mouse-by-zone or mouse-by-cell-type profiles, not individual nuclei. Export does not reassign zones or renormalize expression. See `docs/PSEUDOBULK_CSV_INPUTS.md` for ordering, hashes, original-object provenance and the distinction between current and historical compartments.
