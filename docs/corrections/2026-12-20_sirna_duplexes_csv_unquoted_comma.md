# `sirna_duplexes.csv` lost its column alignment to an unquoted comma

- **Found:** 2026-12-20, while recomputing the duplex seeds for Workflow 48
  (`scripts/workflows/48_shared_lipid_axis_origin.R`).
- **Fixed in:** this branch. The `source` field is now quoted and the stale
  `duplex_seeds.csv` output has been regenerated.
- **Present on `main`:** yes, since `1ae9cbc`.

## What was wrong

`data/RNA/primary_hepatocytes/sirna_duplexes.csv` has six columns, the last being
`source`. Commit `1ae9cbc` (19 December 2026, 21:53) appended the catalogue number
to that field:

```
...,2025-03-19;2025-04-23,Thermo Fisher Scientific Silencer Select, Cat#4390771
```

The bare comma makes every data row carry seven fields against a six-field header.
`utils::read.csv()` resolves that by treating the first column as row names and
shifting the rest by one, silently and without a warning. After the shift,
`dup$antisense_5to3` holds the **rounds**, `dup$gene_symbol` holds the **sense
strand**, and so on.

## What is affected and what is not

**Not affected: no published number changes.** Workflow 45 ran at `7a0f00c`, ten
minutes before the file was broken, so every tracked statistic was computed from
the correct columns.

Affected:

- **Workflow 45 could not be re-run.** Reading the shifted file, it aborts at its
  own sense-strand self-check
  (`stopifnot(mapply(grepl, dup$site_7mer_m8, sense_dna, fixed = TRUE))`) rather
  than producing wrong seeds. The guard did its job; the workflow was simply
  non-reproducible from its own tracked input for 29 hours.
- **`results/revision_controls/sirna_seed_offtarget/duplex_seeds.csv` was stale.**
  It still carried the pre-`1ae9cbc` `source` text ("Thermo Fisher Silencer
  Select", no catalogue number), because nothing re-ran after the data file was
  edited. Its sequence, seed and site columns were correct.

Any other reader of this file would have been shifted in the same way. Workflow 45
is the only one that reads it.

## The fix and how it was checked

1. The `source` field is now quoted in `data/RNA/primary_hepatocytes/sirna_duplexes.csv`.
   No character of its content changed; only the quoting.
2. Workflow 45 was re-run end to end against the tracked seed-match matrix.
   `seed_enrichment.csv`, `cross_seed_odds_ratios.csv` and
   `genes_quoted_in_the_letter.csv` come back **byte for byte identical** to the
   tracked versions, confirming that no published statistic moved.
3. `duplex_seeds.csv` was replaced with the fresh output. The only difference
   against the tracked version is the `source` text it should have picked up on
   19 December; the seed and site columns are unchanged.
4. Workflow 48 recomputes the eleven seeds independently of Workflow 45, with base
   R rather than Biostrings, and agrees with `duplex_seeds.csv` on all eleven.

## Still to do

Nothing in the repository. The Key Resources Table in the manuscript does not carry
the duplex sequences (removed at James's request on 19 December) and is unaffected.
