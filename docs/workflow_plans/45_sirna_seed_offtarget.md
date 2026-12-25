# Workflow 45 — siRNA seed-match test of the arm-specific knockdown response

## Why

Reviewer 2 point 5 asks whether the lipid shifts after a CYP knockdown are direct
or indirect responses to losing the target. The discriminator does not need a new
experiment. Silencer Select duplexes silence unintended transcripts the way a
microRNA does: through guide-strand positions 2–8 pairing with a 3'UTR. So for
each arm the down-regulated **arm-specific** genes can be split two ways —

- they carry that duplex's seed match ⇒ off-targets of the chemistry;
- they do not ⇒ downstream of losing the intended target.

## Inputs

| File | Supplies | Tracked |
|---|---|---|
| `data/RNA/primary_hepatocytes/sirna_duplexes.csv` | the 11 Silencer Select duplexes used in the paper, sense and antisense | yes |
| `results/current/03_.../knockdown_shared_response/FigureS17A_classifications.csv.gz` | per-gene log2FC and BH FDR for the five April arms, 16,351 genes | yes |
| `results/revision_controls/sirna_seed_offtarget/seed_match_matrix.csv` | per-gene 3'UTR length and seed match for all 11 duplexes | yes (derived) |
| GENCODE vM34 `pc_transcripts` FASTA | 3'UTR sequences, to rebuild the matrix | no — public download |

The GENCODE release is the one the bulk RNA-seq was quantified against. It is not
tracked, but the derived match matrix is, so **every statistic in this workflow is
reproducible from the repository alone**; `--gencode` is only needed to rebuild it.

James confirmed on 19 December 2026 that the April 2025 round reused the same
Silencer Select duplexes as the March rounds for the five shared targets. The duplex table is the repository's record of these reagents, which it previously
held nowhere. The manuscript's Key Resources Table already carried the Silencer
Select IDs and they match the sequences exactly; what it lacked, and now gains by
suggestion, is the sequences themselves.

## Plan and decision rule, fixed before any result was printed

- Guide = antisense strand; **seed = guide positions 2–8**.
- 7mer-m8 site = reverse complement of the seed; 8mer = site + "A".
- Seed-matched = any GENCODE 3'UTR of that gene contains the 7mer-m8 site.
- Arm-specific = BH FDR < 0.05 and |log2FC − shared| > 1, shared = mean log2FC over
  the five April arms. Down = below shared.

1. **Primary.** Fisher exact, one-sided for enrichment, (arm-specific-down) ×
   (seed-matched), over tested genes with a 3'UTR. BH across the five arms.
2. **Length control.** 3'UTR length is the obvious confounder — a longer UTR is more
   likely to contain any 7mer. Logistic regression of seed match on arm-specific-down
   status with log10(max 3'UTR length) as a covariate.
3. **Continuous.** Wilcoxon rank-sum of the residual log2FC, seed-matched against the
   rest, over every tested gene. Uses no threshold.
4. **Specificity.** Every arm's gene list scored against all eleven duplex seeds. The
   arm's own seed must stand out from the other ten.

**Decision.** An arm is seed-driven if its own-seed Fisher q < 0.05 **and** its own
seed gives a higher odds ratio than at least 9 of the other 10 duplex seeds on the
same gene list.

## Self-check

Each duplex's derived 7mer-m8 site must occur in that duplex's own sense strand.
All eleven pass; the script aborts otherwise. The analysis was also written twice,
once in Python and once in R, and the two agree to the printed digits.

## Result

13,426 of the 16,351 tested genes have an annotated 3'UTR.

| arm | site | down genes | seed-matched | rate vs background | OR | q | own seed beats | length-adjusted OR | adjusted p | seed-driven |
|---|---|---|---|---|---|---|---|---|---|---|
| Cyp2b9 | ACCACAT | 434 | 85 | 0.196 vs 0.139 | 1.53 | 0.0028 | 10/10 | 1.58 | 2.9e-4 | yes |
| Cyp2c38 | AATCCTT | 57 | 7 | 0.123 vs 0.138 | 0.87 | 0.69 | 6/10 | 1.34 | 0.25 | **no** |
| Cyp2d9 | TGACAGA | 262 | 62 | 0.237 vs 0.180 | 1.42 | 0.028 | 10/10 | 1.94 | 1.9e-5 | yes |
| Sult3a1 | AAAATAT | 99 | 27 | 0.273 vs 0.276 | 0.98 | 0.69 | 8/10 | 1.65 | 0.026 | no |
| Mtmr11 | GCAAGTG | 72 | 16 | 0.222 vs 0.127 | 1.98 | 0.028 | 10/10 | 2.91 | 2.3e-4 | yes |

By the prespecified primary rule, Cyp2b9, Cyp2d9 and Mtmr11 are seed-driven;
Cyp2c38 and Sult3a1 are not. The length-adjusted secondary test moves Sult3a1 into
the seed-driven group (adjusted OR 1.65, p = 0.026) and leaves **Cyp2c38 the only
arm with no detectable seed-driven off-targeting under either test**. The threshold
was not revised after seeing this; both calls are reported as they fell.

Arm-specific down genes have systematically **shorter** 3'UTRs than background
(median log10 length 2.90–3.01 against 3.13), which depresses the raw odds ratio.
The length-adjusted estimates are therefore the less conservative of the two, and
the raw primary test is the one the decision rule uses.

The continuous test agrees: seed-matched genes have a lower median residual log2FC
in every arm but Sult3a1 (Wilcoxon p from 3.6e-34 for Cyp2b9 to 0.089 for Sult3a1).

## What this settles for Reviewer 2 point 5

For **Cyp2c38**, the gene the paper's perturbation claims rest on, the arm-specific
response is not attributable to the duplex seed. None of the genes quoted in the
reviewer response — *Fabp2*, *Slc51b*, *Hmgcs2*, *Akr1c6*, *Rdh7* — carries the seed
match, nor do the paralogues *Cyp2c29* and *Cyp2c37*. For **Cyp2d9** the arm is
measurably seed-driven, which is why that arm is uninformative as a test of the
CYP2D9-specific prediction. Of the ten genes quoted for Cyp2d9, *Acsl6* and *Cyb5a*
carry the seed; the other eight do not.

## Not claimed

The arm-specific sets are **not** enriched in the Figure 3 gene–lipid network for
either CYP (Cyp2c38 1.30×, p = 0.34; Cyp2d9 1.02×, p = 0.49; only Cyp2b9 is, 1.44×,
p = 0.008). Claims rest on the identity of the genes, never on over-representation.

## Still to do

The eleven March duplexes cover the round-1 arms, but Workflow 38 refits those two
cohorts in memory and saves no per-gene tables, so round 1 cannot be tested until
those are emitted. That is part of the knockdown-count reproducibility work.
