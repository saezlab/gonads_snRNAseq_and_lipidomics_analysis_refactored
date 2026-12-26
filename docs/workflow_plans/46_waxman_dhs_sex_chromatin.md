# Workflow 46 — Sex-biased, GH-responsive liver chromatin behind our sex-biased and sex-polarised zonation genes

Revision control, **Task 11**. Script `scripts/workflows/46_waxman_dhs_sex_chromatin.R`,
outputs `results/revision_controls/task11_waxman_dhs/`, public input slice
`data/published/rampersaud_2023/`.

Supporting role: it does not own a manuscript panel. It answers a reviewer point
about mechanism and is intended as a supplementary control beside Figure S7E.

## 0. The question

The manuscript reports a gonadal-sex-biased hepatocyte transcriptional programme
and a sex-polarised zonation programme. Everywhere it reaches for mechanism it
reaches for published **whole-liver AR / ESR1 cistromes** (Figure S7E). A reviewer
has pressed on that, correctly: the best-characterised driver of mouse liver sex
bias is not direct steroid-receptor binding at all. It is the sex-difference in
the **plasma growth hormone secretion pattern** — pulsatile in males, near-continuous
in females — acting on hepatocytes through STAT5.

Rampersaud, Connerney & Waxman (*eLife* 2023;12:RP91367) mapped this at the level
of chromatin: a standard reference set of 70,211 mouse liver DNase-hypersensitive
sites (DHS), each classified for sex specificity, for whether it opens and closes
with endogenous GH pulses (STAT5-high vs STAT5-low male livers: *dynamic* vs
*static*), for STAT5 occupancy, and for its response to hypophysectomy and to a
single GH injection in hypophysectomised male liver.

So the question, put formally:

> **Are our gonadal-sex-biased hepatocyte genes, and our sex-polarised zonation
> genes, associated with sex-biased liver chromatin — and is that association
> carried by the GH-responsive part of it?**

**This plan was fixed in writing after the input inventory and the genome-build
determination, and before any estimand below was computed or printed.** No
threshold was revised after an outcome was seen. The seed is `20261219`.

---

## 1. Input inventory (done first; `input_inventory.csv`, 28 files, 265 MB)

Every file read is listed there with its bytes and sha256, whether it was used,
and — for the files that were not used — why not.

### Used

| File | Supplies |
|---|---|
| `elife-91367-supp1-v1.xlsx`, sheet `1A_70,211 Reference set DHS` | the whole published chromatin resource: 70,211 DHS × 55 columns — mm9 coordinates, sex specificity, GH-pulse dynamic/static class, STAT5 ChIP-seq binding, DHS class (enhancer/promoter/insulator), target gene, hypophysectomy and GH-injection responses, and RiPPM-normalised DNase-seq read counts for male STAT5-high, male STAT5-low, male hypox, female control, female hypox, and male hypox + GH at 30/90/240 min |
| `GSE130912_{Female,Male}_{B6,CAST}_DNaseI_merged_peaks.bed.gz` | **strain check only** — whether sex-biased DHS are also open in *M. m. castaneus* liver, the other parental genome of our Western-diet F1 cohort |
| `results/current/02_.../supplementary_tables/TableS7_AR_ERa_binding_overlap.csv` | our gene universe (20,123 hepatocyte pseudobulk genes), the gonadal-sex limma `t`, `logFC`, `adj.P.Val` and the male/female/none call, the GENCODE-match flag, and the tracked AR and ERα site flags that make the head-to-head possible on an identical universe |
| `results/current/05_.../supplementary_tables/TableS13_all_gene_t_statistics.csv` | all-gene zonation t statistics: `portal_vs_Central`, `testes_vs_ova`, the four zone-by-sex contrasts and `testes_effect_zonation` |
| `results/current/05_.../supplementary_tables/TableS13_selected_zonation_genes.csv` | the 173 published sex-polarised zonation genes and their four categories |
| `data/RNA/enzyme_panel/enzyme_panel_97_list.csv` | the a priori lipid-metabolic enzyme panel (secondary, no decision rule) |
| `data/published/annotation/gencode_vM23_genes_mm10.tsv.gz` | our gene loci (55,335 genes) |
| `data/published/annotation/mm9ToMm10.over.chain.gz` | the tracked UCSC liftOver chain |

### Inventoried but deliberately not used, and why

* `elife-91367-supp2` — whole-liver sex-biased **gene** lists. A transcriptome-to-transcriptome
  comparison, not the chromatin question asked; and the per-DHS target-gene sex
  bias is already carried in sheet 1A column AF.
* `supp3`, `supp5` — the raw per-DHS signal and the differential-DHS calls whose
  normalised values and categorical summaries are columns H, AI–AM and BF–BN of
  sheet 1A. Taking every condition from one consistently processed table is safer
  than stitching several.
* `supp4`, `supp6` — summary tables.
* `supp7`, `supp8` — other TF binding, histone marks and FoxA1/FoxA2 ChIP-seq: a
  different mechanism question.
* `supp9`, `supp10` — the four dynamic/static DHS sets and their gene mappings,
  identical to the sheet 1A column I classes. This workflow assigns DHS to genes
  with **its own** fixed rule (below) rather than importing the authors'.
* `GSE131848_*`, `GSE131852_*` (8 workbooks) — per-sample GEO DHS tables for the
  same conditions whose pooled, RiPPM-normalised values are in sheet 1A.

### Nothing is missing

Every input the estimands below need is present. No part of this plan is skipped
for want of a file. No proxy, no simulation, no reconstruction is used anywhere.

## 2. Genome build — established from the files, not assumed (`genome_build_check.csv`)

Required because our gene models and the published chromatin are not on the same
assembly.

* **The DHS table is mm9 (NCBI37).** Sheet 1A carries, per DHS, the coordinates of
  its target gene's TSS. For the 14,387 of those whose gene symbol matches exactly
  one protein-coding GENCODE vM23 locus and sits on the same chromosome, the
  supplied TSS is a median **187,362 bp** away from the GENCODE vM23 (mm10) TSS as
  given (4.7% within 1 kb), and a median **27 bp** away after lifting mm9 → mm10
  (83.6% within 1 kb). Decided by the smaller median.
* **The GSE130912 peak files are mm9 too.** 76.9–84.9% of their peaks overlap the
  DHS reference set in mm9; 9.4–10.0% overlap it after the reference is lifted to
  mm10. Decided by the larger overlap.
* **Our side is mm10 (GRCm38), GENCODE vM23.**

The liftOver chain is a **tracked** repository resource already used for Figure
S7E, so no liftover is improvised and nothing is restricted for want of one. DHS
that fail to lift are dropped and counted, never guessed.

## 3. The annotation rule — one rule, taken unchanged from Figure S7E

> A gene carries a site if **any** peak overlaps its GENCODE vM23 locus
> (gene start–end, over **all** loci with that `gene_name`) extended by **10 kb**
> on both sides.

This is deliberately not a new rule. It is the rule Figure S7E uses for AR and
ERα. Keeping it identical is what makes the head-to-head in §5.4 a fair one: the
same universe, the same windows, the same liftOver chain, the same test — only the
peak set changes.

Gene windows are mm10. DHS are lifted mm9 → mm10 and keep their identity: a DHS
that lifts into several fragments is still one DHS, and maps to a gene if any
fragment overlaps.

## 4. Definitions, all fixed here

**Universe.** The 20,123 hepatocyte pseudobulk genes, restricted to those whose
symbol is a GENCODE vM23 `gene_name` (Figure S7E's "matched" set).

**Our gene sets.**
* male-biased: `adj.P.Val < 0.05` and `logFC(testes vs ovaries) > 0`
* female-biased: `adj.P.Val < 0.05` and `logFC < 0`
* sex-polarised zonation: the **173** genes of Table S13 (Testes pericentral 93,
  Testes periportal 39, Ovaries periportal 24, Ovaries pericentral 17), intersected
  with the universe. This is the manuscript's own published list; it predates this
  analysis and is not re-derived here.
* the a priori 97-enzyme lipid-metabolic panel (secondary).

**DHS sets** (sheet 1A columns F and I, all stringency tiers):
male-biased **2,729** (834 GH-pulse dynamic / 1,895 static), female-biased **1,366**
(7 / 1,359), sex-independent **66,116**; STAT5-bound 14,283.
Robust-tier-only subsets are a prespecified sensitivity.

**Gene-level chromatin scores**, from the RiPPM-normalised counts summed over the
DHS assigned to a gene, pseudocount 1 on the sum:
* `score_sex` = log2(mean(male STAT5-hi, male STAT5-lo) + 1) − log2(female control + 1)
* `score_ghpulse` = log2(male STAT5-high + 1) − log2(male STAT5-low + 1)
* `score_hypox` = log2(male hypox + 1) − log2(intact male + 1)
* `score_gh240` = log2(hypox + GH 240 min + 1) − log2(hypox + 1)

These come from pooled samples, so they carry no within-condition replicate error.
They are used only in rank correlations across genes, where the interval comes from
the spread across genes, and that limitation is stated in the report.

## 5. Estimands

Every one gets an estimate, a 95% interval, a p where a test is defined, and an n.

### 5.1 P1–P2 Sex-bias alignment (primary)

Fisher 2×2 over the universe, with the exact odds-ratio interval and a Katz
log-risk-ratio interval for the fold enrichment:

* **P1** male-biased genes carrying ≥ 1 male-biased DHS, vs the rest of the universe
* **P2** female-biased genes carrying ≥ 1 female-biased DHS

Reported alongside, with no decision attached: the two **discordant** directions
(male-biased genes × female-biased DHS, and the converse); the robust-tier-only
sensitivity; a **negative control** (sex-biased genes × the 66,116 sex-independent
DHS, which should show little or nothing); and a logistic version adjusted for
log10 locus width, because a longer locus catches more peaks.

### 5.2 P3 Is the association GH-responsive? (primary — the actual question)

Tested **at the level of the DHS**, within the 2,729 male-biased DHS, which removes
gene-level confounding entirely. Each contrast asks whether a GH-responsive subset
of sex-biased chromatin lands at one of *our* male-biased genes more often than the
rest of the sex-biased chromatin does:

* **P3a** GH-pulse **dynamic** vs static
* **P3b** **STAT5-bound** vs not
* **P3c** **hypophysectomy-responsive** vs not (MHx vs male control: dDHS opened or closed)

Reported without a decision rule: GH-injection-responsive vs not (30/90/240 min);
the female-biased mirror of P3c; and the gene-level counterparts (genes carrying a
dynamic male-biased DHS, and genes carrying a static one, tested for being
male-biased in our data).

### 5.3 P4–P6 Continuous (primary, supporting)

Spearman ρ with a Fisher-z interval (Bonett–Wright SE), over the genes that carry
at least one lifted DHS:

* **P4** our gonadal-sex `t` vs `score_sex`
* **P5** our gonadal-sex `t` vs `score_ghpulse`, vs `score_hypox`, vs `score_gh240`
* **P6** a linear model `t ~ score_sex + score_ghpulse + log10(locus width)`:
  does GH-pulse responsiveness add anything **beyond** chromatin sex bias?

### 5.4 H1 Head-to-head with the steroid-receptor cistromes

The same test, same universe, same rule, three peak sets: sex-biased DHS, AR
sites, ERα sites — the last two read from the tracked Figure S7E table, so the
comparison cannot drift.

### 5.5 Z1–Z4 The sex-polarised zonation programme (primary)

* **Z1** the 173 zonation genes carrying ≥ 1 sex-biased DHS (Fisher)
* **Z2** the decisive one: logistic `carries a sex-biased DHS ~ zonation gene +
  |gonadal-sex t| + log10(locus width)`. This asks whether the zonation programme
  sits at sex-biased chromatin **beyond** what the gene's own gonadal-sex bias
  already explains. With 173 genes this is a low-powered test and the interval is
  expected to be wide; it is reported whatever it shows.
* **Z3** Spearman of our zone-by-sex interaction `t` (`testes_effect_zonation`)
  against `score_sex` and `score_ghpulse`, plus `portal_vs_Central` against
  `score_sex` as a specificity control (zonation per se is not a sex axis and
  should not track chromatin sex bias)
* **Z4** direction: testes-zonated genes × male-biased DHS, ovaries-zonated genes ×
  female-biased DHS

### 5.6 E1 The 97-enzyme panel (secondary, no decision rule)

### 5.7 D1 Strain, B6 vs CAST (descriptive, no decision rule)

Our Western-diet cohort is a *M. m. castaneus* × C57BL/6J F1. The GSE130912 merged
peak sets are mm9, as the sex-biased DHS are, so they are intersected directly with
no liftOver. Reported with Wilson intervals: the fraction of male-biased and of
female-biased DHS that are open in B6 liver of the same sex, in CAST liver, in
both, and in CAST **given** open in B6.

This is a generalisability note, not a test. The sex-biased DHS themselves were
called in B6; the CAST peak set is a single merged peak list with no differential
statistics, so it can say whether a site is detectable in CAST liver and cannot
say whether it is sex-biased there. Table S13, the source of every one of our
gene-level statistics, is the **FCG** cohort, not the F1 Western-diet cohort, so
nothing in §5.1–5.5 depends on the strain question either way.

## 6. Multiplicity

Benjamini–Hochberg across the odds-ratio tests of P1, P2, P3a–c, Z1 and Z2 — the
prespecified primaries, and only those. Everything else is reported with its raw p
and is explicitly labelled as carrying no decision. `multiplicity_primary.csv`.

## 7. Decision rule — fixed now, never revised

| Rule | Question | Prespecified threshold |
|---|---|---|
| **R1** sex-bias alignment | Do our gonadal-sex-biased genes sit at correspondingly sex-biased liver chromatin? | supported if **both** P1 and P2 have OR > 1 with the 95% CI lower bound > 1 |
| **R2** GH-responsiveness | Within the sex-biased chromatin, is the association carried by the GH-responsive subset? | supported if **≥ 2 of the 3** DHS-level contrasts (P3a dynamic, P3b STAT5-bound, P3c hypox-responsive) have OR > 1 with the 95% CI lower bound > 1; **"no GH specificity detected"** if none does; **mixed** if exactly one |
| **R3** zonation | Are the sex-polarised zonation genes at sex-biased chromatin beyond their own sex bias? | supported if the **Z2 adjusted** OR > 1 with the 95% CI excluding 1 |
| **R4** head-to-head | Is the GH/STAT5 chromatin association stronger than the AR / ERα cistromes? | supported if the sex-biased-DHS fold-enrichment 95% CI **lower bound** exceeds **both** the AR and the ERα point fold enrichments on the same universe and rule |

**Claim gate.** The reviewer letter may say that our gonadal-sex-biased programme
is associated with sex-biased, GH-responsive liver chromatin only if **R1 is
supported and R2 is not "no GH specificity detected"**. It may make the same
statement about the **sex-polarised zonation programme** only if **R3** is
supported. It may say the GH/STAT5 route is better supported than the steroid
cistromes only if **R4** is supported. If a rule fails, the letter reports the
estimate and its interval and says what the analysis cannot establish.

## 8. What this design can and cannot do, stated before the result

* It is an **association between two independent datasets**, not a perturbation.
  Nothing here shows that GH drives our phenotype.
* The published chromatin is **whole liver**, ours is **hepatocyte** pseudobulk.
* The published sex comparison is intact male vs intact female, which confounds
  gonadal hormones, sex chromosomes and the GH pattern. Our contrast is gonadal
  sex with the chromosome complement crossed (Four Core Genotypes). An agreement
  is therefore informative about the gonadal component; a disagreement would not
  by itself disprove a GH mechanism.
* `score_*` come from pooled, single-replicate normalised counts.
* Peak-to-gene assignment by a ±10 kb window is crude and will miss distal
  enhancer–promoter pairs; it is kept because Figure S7E uses it.
* The Z2 test has 173 genes and is low-powered by construction.

## 9. Everything is reported

Every estimate is written out whatever it shows, including every null, with its
interval. `all_statistics.csv` is one tidy row per statistic with estimate,
interval, p, n and a note. `gene_level_table.csv` and `sex_biased_dhs_annotated.csv`
carry the per-gene and per-DHS detail behind them, unfiltered.

## 10. Outputs

All in `results/revision_controls/task11_waxman_dhs/`:

| File | Contents |
|---|---|
| `input_inventory.csv` | every file read, its bytes, sha256, role, and why it was or was not used |
| `genome_build_check.csv` | the build determination for each public resource |
| `gene_level_table.csv` | one row per universe gene: our t statistics, zonation category, locus width, DHS indicators and the four chromatin scores |
| `sex_biased_dhs_annotated.csv` | the 4,095 sex-biased DHS with every annotation used and whether each landed at one of our genes |
| `enrichment_tests.csv` | every 2×2 test with OR, fold, intervals, p and counts |
| `multiplicity_primary.csv` | the BH correction over the prespecified primaries |
| `strain_b6_cast.csv` | the B6/CAST strain check |
| `decision_rule.csv` | R1–R4 evaluated against their prespecified thresholds |
| `all_statistics.csv` | one tidy row per statistic: estimate, interval, p, n, note |
| `Task11_waxman_dhs.pdf` | four panels, house style |
| `sessionInfo.txt` | R and package versions |
| `SECTION.md` | plan, result and the draft sentence for the reviewer letter |

Plus `data/published/rampersaud_2023/` — the minimal input slice (the sheet 1A
columns actually read, gzipped CSV, well under 50 MB), so that no number quotable
in the manuscript rests on a file outside the repository. No RDS is written.

House style for the panels: `theme_classic(base_size = 7, base_family = "Arial")`,
`axis.line`/`axis.ticks` linewidth .25, tick length .8 mm, legend key 3 mm, 2 mm
margin, PDF only via `grDevices::cairo_pdf`, plain "log2".

## 11. Run

```
Rscript scripts/workflows/46_waxman_dhs_sex_chromatin.R \
  [--output=results/revision_controls/task11_waxman_dhs] \
  [--public=data/published/rampersaud_2023] \
  [--supptable=results/current/02_.../gh_stat5_public_reanalysis/tables] \
  [--downloads=~/public_data_downloads/task11_waxman_dhs] \
  [--stage=all|inventory] [--flank=10000] [--seed=20261219]
```

Runtime is a few minutes, single-threaded, no forking. With another `--output`, the public slice
and the Table S32 sheets default to `public/` and `supplementary_tables/` below it.

## 12. Changes after the plan was fixed

Record here, dated, any change and its reason. **No threshold in §7 was revised,
before or after a result.** The three entries below add reporting; none changes a
decision, a threshold or an estimand of §5.

* **2026-12-19 — post-hoc diagnostics added to §5.2 (reporting only).** The
  prespecified R2 came back *inverted*: all three DHS-level contrasts had odds
  ratios significantly **below** 1. An inverted result demands that we ask whether
  it is an artefact of the ±10 kb window rule, so four diagnostics were added,
  labelled post-hoc in the script and in `all_statistics.csv`, each carrying no
  decision: (i) the rate at which male-biased DHS reach *any* GENCODE gene window,
  by dynamic / STAT5-bound / hypox-responsive; (ii) the three contrasts repeated
  conditional on reaching a window; (iii) median distance-to-TSS and DHS class
  composition by dynamic/static; (iv) the same dynamic-vs-static question asked
  entirely inside the published data, with the authors' own TAD-based target gene
  and their own sex-bias call and none of our data. R2's verdict is read from the
  three prespecified contrasts alone and is unchanged by any of them.
* **2026-12-19 — panel A switched from odds ratio to fold enrichment (display
  only).** The sex-independent-DHS specificity control has a 72% baseline rate, so
  its odds ratio (6.53) is large while its fold enrichment (1.31) is small, and an
  odds-ratio panel made the negative control read as the strongest effect. Fold
  enrichment is also the scale rule R4 is written on. Both scales are reported for
  every test in `enrichment_tests.csv`, and the ceiling caveat on fold enrichment
  at a saturated baseline is stated in `SECTION.md`.
* **2026-12-19 — the BH set was tightened to match §6 exactly.** A first
  implementation selected the primaries by their `part` label, which also caught
  the two discordant-direction tests that §6 excludes, giving 9 tests instead of 7.
  Corrected to select the seven quantities by name, with a `stopifnot` on the count
  so it cannot drift again. This made the adjusted p values slightly *smaller*; no
  verdict changed.
