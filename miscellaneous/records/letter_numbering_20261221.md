# The reviewer-responses Doc is on three different figure numberings at once

21 December 2026, found while bringing both Google Docs back in step after the Figure 3 split was
reversed (Task 59). **Nothing was written to the reviewer-responses Doc**; a mechanical renumber
would have made it worse, and this is why.

Doc: *Cleland and Dugourd et al - reviewer responses*
(`15Q_T1pTblUNgnj1V0mXqJGasozZS2nPg3MLliWPz5ng`), 319 paragraphs, **152 figure references** across
102 distinct reference strings, no pending suggestions at the time of reading.

## What the evidence shows

The letter does not sit on any one version of the manuscript.

- **Its Figure 7 references are from today's split.** Three sentences say "new Figure 7" for the
  chronic Western diet figure. The manuscript had six figures on 19 December and has six again now;
  Figure 7 existed only during the afternoon of 20 December.
- **Its Figure 3 references are from the 17–18 December arrangement.** The letter says C22 male bias
  in the liver lipidome is "new Figure 3A" and the hallmark enrichment of the C22:0 response is
  "new Figure 3E". In the 19 December manuscript, Figure 3A is the MOFA panel and 3E is Cyp2c38
  expression; in the split, 3A was the Pnpla3 knockout schematic. Those letters match only the
  C22-led Figure 3 of 17–18 December.
- **Its supplementary numbers stop at S24**, so they are on the 18 December supplement, before the
  new S10 and before the Western-diet cell-type figure.

## Why a uniform shift is the wrong tool

Besides the mixed regimes, the letter cites **another group's figure**: "across 62 species matched
to values digitized from their Figure 5, 76% agree in direction with ours". A mechanical
`Figure 5 -> Figure 4` pass would silently rewrite a reference to a published paper. There is at
least this one; there may be more.

## What this needs instead

A content-based reconciliation, one reference at a time, deciding from what each sentence *says*
which panel it means and then writing the current number. That is an audit pass over 152
references, not a renumber, and it should be done after the manuscript Doc is final so there is one
fixed target.

## State of the manuscript Doc, for contrast

The manuscript Doc (`1xIDUz6c-CKe4YR4bIJx7ohdg1Q53SYzoWls4PzNjiIk`) **is** finished and verified:
six main figures, Figure S10 new, S11–S26 shifted, every one of its figure references resolving to
a panel that exists in `docs/manuscript_index.json`, and the legend letter runs matching the
repository exactly (1 A–K, 2 A–K, 3 A–K, 4 A–J, 5 A–H, 6 A–K, S10 A–K).

## One defect found in the manuscript Doc on the way, and fixed

The Figure 3 legend item for the knockdown panel began mid-sentence — " and Cyp2c38 expression in
primary hepatocytes transfected with…" — with its "D. Cyp2d9" opening missing. The gap predates
this session: it is already in the version read before any edit was made. It now reads
"E. Cyp2d9 and Cyp2c38 expression in primary hepatocytes transfected with…".
