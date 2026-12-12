# Inferred versus measured lipid zone in sorted hepatocytes (reviewer letter)

Does the zone inferred for a lipid from its Figure 5C partner genes match the
zone measured in magnetically sorted pericentral/periportal hepatocytes? It does
not: for 41.1% of the 112 sex-polarised zonation genes with matched partner
lipids, most partners are enriched in the gene's own zone, against 40.2%
expected by chance (permutation p = 0.93; `tier4_summary.csv`, first row).

Produced by `scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py`
(ported on 12 December 2026 from the local backlog `sorted_hepatocytes/`, where it
read the facility tar), run from the repository root as

```sh
python3 -I scripts/core/sorted_hepatocytes/tier4_inferred_vs_sorted_zone_association.py \
  data/metabolomics/spatial_sorting/20261106_Lipidomics_Hepatocytes_Exp1 . OUTPUT_DIRECTORY
```

on the tracked curated tables and the tracked Tables S27/S28 (old file names
TableS13/TableS14). The six outputs are byte-identical to the backlog run of
8 December 2026 on the facility tar. Seed 20261205, 10,000 permutations.
