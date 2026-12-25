# Sex-differential chromatin accessibility in the Sarker et al. 2026 young liver multiome

Produced by `scripts/reports/ncb_multiome_atac_sex_contrast.R`.
External data: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0,
GEO GSE328206, the eight 3-month multiome libraries (four per sex). The ATAC half of these
libraries had not been used before; the RNA arm is in
`04_pericentral_and_periportal_hepatocyte_bias/external_validation/ncb_young_multiome/`.

## Common feature space
CellRanger called peaks per library (126558, 128678, 117683, 123968, 143755, 93899, 116947, 127386), and the sets barely overlap by name, so a
common space was built as GenomicRanges::reduce() over the union of all eight: 175421
consensus regions on chr1-19, X and Y. Every called peak then lies wholly inside exactly one
consensus region, so counts are redistributed without loss and without choosing a width.

## Pseudobulk and contrasts
The same hepatocyte nuclei and the same zone assignment as the RNA arm (re-derived with the
unchanged procedure and seed of `ncb_young_multiome_crossval.R`; per-sample zone counts
checked in `zone_assignment_reproduction_check.csv`). 16 profiles, 8 per zone. limma-voom,
male versus female, overall with zone in the model and within each zone.

Peaks tested and significant at FDR < 0.05: overall 12933 of 80272 (7144 male, 5789 female);
pericentral 1879 of 80272; periportal 3187 of 80272.

## The limit that matters
Their mice are gonadally intact, so this male-versus-female contrast mixes gonadal and
chromosomal sex. In wild-type mice the two coincide, which is what makes the comparison with
our gonadal contrast meaningful; but nothing here supports the gonadal attribution, which
only the FCG design separates.

## Files
`consensus_peaks.csv.gz` (peak_id, coordinates, width, GC), `consensus_peak_seqs.rds`,
`atac_sex_contrast_{overall,pc,pp}.csv.gz`, `atac_sex_contrast_summary.csv`,
`atac_pseudobulk_roster.csv`, `hepatocyte_zone_assignment.csv.gz`,
`zone_assignment_reproduction_check.csv`.
