# Supplementary figures renumbered: 19 become 24 (18 December 2026)

James asked for one supplementary figure per page. Four figures were too long
for one A4 page, so each was split at its scientific boundaries into separate
figures and every later figure moved up. The panels and their data are unchanged;
only numbers and letters moved. This partly reverses the
[16 December consolidation](2026-12-16_supplement_renumbering.md) (24 to 19).

| Old | New | Content |
| --- | --- | --- |
| S1–S5 | unchanged | |
| S6A–E | S6A–E | Hepatocyte sex bias, chromosome model, AR/ERα binding |
| S6F–J | S7A–E | Growth hormone and STAT5 |
| S7 | S8 | Hormone replacement and P14 |
| S8 | S9 | Human hepatocytes |
| S9 | S10 | Chain-length and saturation enzymes |
| S10A–B | S11A–B | Acyl-chain decomposition |
| S10C–D | S12A–B | Lipid-structure enzyme knockdowns |
| S11 | S13 | |
| S12 | S14 | |
| S13 | S15 | |
| S14 | S16 | C22:0 ceramide (S16C–E) |
| S15A–D | S17A–D | Xenium zone assignment |
| S15E–F | S18A–B | Wnt/HIF bias; *Cyp2c38* hetKO RNA FISH |
| S16 | S19 | |
| S17A–D | S20A–D | MALDI zone assignment, MS/MS, sorted hepatocytes |
| S17E–I | S21A–E | MALDI Experiment 2 and agreement between experiments |
| S17J–L | S22A–C | Experiment 4 zoned without Cyp2f2 |
| S18 | S23 | |
| S19 | S24 | |

A figure that only moved keeps its panel letters (old S12D is now S14D); the
parts of a split figure are relettered from A (old S17J is now S22A).

- **Supplementary tables keep their numbers.** Only figures moved.
- Panel files (`results/figure_panels/`), source-data and table file names,
  the panel manifest, the manuscript index, the dependency map, the workflow
  plans, the READMEs, the code and the tests use the new numbers.
- **Table S30** was regenerated (Workflow 30). It also gains the three
  Experiment 4 rows (S22A–C) that the 18 December S17J–L commit had not added.
- **Table S17** column `displayed_in_S12A` is now `displayed_in_S14A`, as in the
  MOON code that writes it. The hormone-replacement roster column
  `used_in_S8CD` is data and keeps its name (those panels are still S8C–D).
- `results/figure_panels/full_supp_figures/` (one-page proofs) needs no split now;
  `SPLITS` in `assemble_supplementary_figures.py` is empty.
- **Old numbers remain on purpose** in `docs/provenance/`, in earlier notes in this
  folder (including the 18 December MALDI note, which says S17J–L for S22A–C), and
  in `scripts/figures/`. Read them with the table above.
- The manuscript and reviewer-response Google Docs carry the same change as
  tracked suggestions.
