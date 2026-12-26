# Task 11 — Sex-biased, GH-responsive liver chromatin behind our sex-biased and sex-polarised zonation genes

Script `scripts/workflows/46_waxman_dhs_sex_chromatin.R` (Workflow 46).
Plan `docs/workflow_plans/46_waxman_dhs_sex_chromatin.md`, fixed in writing after the
input inventory and the genome-build determination and before any estimand was
computed or printed. Seed 20261219.
Every number below is read from `all_statistics.csv`, `enrichment_tests.csv`,
`multiplicity_primary.csv`, `decision_rule.csv`, `genome_build_check.csv` and
`strain_b6_cast.csv` in this directory. None was typed from memory.

---

## The question

The manuscript reports a gonadal-sex-biased hepatocyte programme and a
sex-polarised zonation programme, and everywhere it reaches for mechanism it
reaches for published whole-liver **AR / ESR1 cistromes** (Figure S7E). The
reviewer is right that this is the weaker of the two available mechanisms: the
best-characterised driver of mouse liver sex bias is the **sex difference in the
plasma growth hormone secretion pattern** — pulsatile in males, near-continuous in
females — acting through STAT5.

Rampersaud, Connerney & Waxman (*eLife* 2023;12:RP91367) mapped that at chromatin
level: 70,211 liver DNase-hypersensitive sites (DHS), each classified for sex
specificity, for whether it opens and closes with endogenous GH pulses
(STAT5-high vs STAT5-low male liver: **dynamic** vs **static**), for STAT5
occupancy, and for its response to hypophysectomy and to a single GH injection.

## Inputs — inventoried first

28 files, 265 MB, every one with bytes and sha256 in `input_inventory.csv`,
including the 17 that were inventoried and **not** used, each with the reason.

**Used.** The eLife Supplementary File 1A reference set (70,211 DHS × 55 columns);
the four GSE130912 B6/CAST merged peak files (strain check only); and five tracked
repository files — `TableS7_AR_ERa_binding_overlap.csv` (our 20,123-gene universe,
the gonadal-sex limma `t`/`logFC`/`adj.P.Val`, the GENCODE-match flag and the AR
and ERα site flags), `TableS13_all_gene_t_statistics.csv`,
`TableS13_selected_zonation_genes.csv`, `enzyme_panel_97_list.csv`, plus the
tracked `gencode_vM23_genes_mm10.tsv.gz` and `mm9ToMm10.over.chain.gz`.

**Not used, with reasons given in full in the inventory.** eLife supplementary
files 2–10 and the eight GSE131848/GSE131852 per-sample workbooks: they are the
raw or per-sample forms of annotations that sheet 1A already carries in one
consistently processed table (supp 3, 5, 9, 10), summary tables (supp 4, 6), a
transcriptome-to-transcriptome gene list rather than the chromatin question asked
(supp 2), or a different mechanism entirely (supp 7, 8 — other TFs, histone marks,
FoxA1/2).

**Nothing needed was missing.** No part of the plan was skipped for want of a file,
and no proxy, simulation or reconstruction was used anywhere.

## Genome build — established from the files (`genome_build_check.csv`)

Required, because our gene models and the published chromatin are not on the same
assembly.

| Resource | Evidence | Build |
|---|---|---|
| eLife Suppl. 1A DHS reference | for the 14,387 DHS target-gene TSS that match exactly one protein-coding GENCODE vM23 locus on the same chromosome: median \|ΔTSS\| **187,362 bp** as given (4.7% within 1 kb) vs **27 bp** after lifting mm9 → mm10 (83.6% within 1 kb) | **mm9 (NCBI37)** |
| GSE130912 B6/CAST peaks | 76.9–84.9% of peaks overlap the DHS set in mm9; 9.4–10.0% overlap it after the DHS set is lifted to mm10 | **mm9 (NCBI37)** |
| our gene models | GENCODE vM23 | **mm10 (GRCm38)** |

The liftOver chain is a **tracked** repository resource, already used for Figure
S7E, so nothing was improvised and nothing had to be restricted for want of one.
**70,210 of 70,211 DHS lifted (100.00%)**; the one that did not was dropped, not
guessed.

## The rule — one rule, taken unchanged from Figure S7E

> A gene carries a site if any peak overlaps its GENCODE vM23 locus (all loci with
> that `gene_name`) extended by **10 kb** on both sides.

This is deliberately not a new rule. It is the rule Figure S7E uses for AR and
ERα, which is what makes the head-to-head below a fair one: same universe, same
windows, same chain, same test — only the peak set changes. 108,356 unique
(gene, DHS) pairs over 27,384 symbols.

Universe: **19,584** of the 20,123 hepatocyte pseudobulk genes match a GENCODE
vM23 `gene_name`; **2,694** male-biased, **1,348** female-biased (adj.P < 0.05),
**170** of the 173 sex-polarised zonation genes, **94** of the 97 a priori enzymes.
DHS: **2,729** male-biased (834 GH-pulse dynamic / 1,895 static), **1,366**
female-biased (7 / 1,359), **66,116** sex-independent.

---

## Result

All seven prespecified primaries survive Benjamini–Hochberg
(`multiplicity_primary.csv`); the largest adjusted p is 5.3 × 10⁻⁵.

### R1 — our gonadal-sex programme does sit at sex-biased liver chromatin. **SUPPORTED.**

| Test | Estimate | 95% CI | p | Counts |
|---|---|---|---|---|
| **P1** male-biased genes carry a male-biased DHS | OR **2.68** | 2.35–3.07 | 3.8 × 10⁻⁴³ | 347/2,694 (12.9%) vs 882/16,890 (5.2%) |
| **P2** female-biased genes carry a female-biased DHS | OR **5.97** | 5.04–7.05 | 3.9 × 10⁻⁷⁹ | 227/1,348 (16.8%) vs 598/18,236 (3.3%) |

It is directional, not a generic open-chromatin effect. The **discordant**
directions go the other way or are far weaker: male-biased genes carrying a
*female*-biased DHS, OR 0.50 (0.38–0.65); female-biased genes carrying a *male*-biased
DHS, OR 1.46 (1.19–1.79). Restricting to the authors' robust tier **strengthens**
both (OR 3.81, 3.11–4.64; and 8.20, 6.27–10.69), as it should. Adjusting for
log10 locus width changes nothing material (OR 3.31, 2.88–3.80; and 4.74, 4.00–5.61).

The continuous version is the cleanest statement of all. Across the 15,190 genes
carrying at least one lifted DHS, our gonadal-sex **t** and the gene's chromatin
sex score (log2 male/female accessibility, from the published normalised read
counts) correlate at **Spearman ρ = 0.226 (0.210–0.242), p = 1.3 × 10⁻¹⁷⁴**. Panel
C shows it is monotone across all ten deciles, from mean t = −1.01 in the most
female-accessible decile to +1.19 in the most male-accessible.

### R2 — but the association is **not** carried by the GH-responsive chromatin. **NO GH SPECIFICITY DETECTED**, and in fact it runs the other way.

Tested at DHS level **within** the 2,729 male-biased DHS, which removes gene-level
confounding entirely: does a GH-responsive subset of sex-biased chromatin land at
one of our male-biased genes more often than the rest?

| Test | OR | 95% CI | p | Counts |
|---|---|---|---|---|
| **P3a** GH-pulse **dynamic** vs static | **0.62** | 0.51–0.76 | 2.2 × 10⁻⁶ | 157/834 (18.8%) vs 515/1,895 (27.2%) |
| **P3b** **STAT5-bound** vs not | **0.57** | 0.48–0.69 | 1.0 × 10⁻⁹ | 253/1,307 (19.4%) vs 419/1,422 (29.5%) |
| **P3c** **hypophysectomy-responsive** vs not | **0.69** | 0.57–0.83 | 5.3 × 10⁻⁵ | 224/1,091 (20.5%) vs 448/1,638 (27.4%) |
| GH-injection-responsive vs not (no rule) | 0.88 | 0.73–1.07 | 0.21 | 198/858 (23.1%) vs 474/1,871 (25.3%) |
| female-biased DHS, hypox-responsive vs not (no rule) | 1.36 | 0.89–2.04 | 0.14 | 41/122 (33.6%) vs 338/1,243 (27.2%) |

Zero of the three prespecified contrasts qualify, and all three point **below 1**
with intervals excluding 1. The prespecified verdict is "no GH specificity
detected"; the honest description is an **inverse** association.

**Post-hoc diagnostics** (added 2026-12-19 after the inverted result, recorded in
§12 of the plan, carrying no decision and changing no threshold). An inverted R2
demands one question: artefact of the ±10 kb window, or in the data?

* **Not a window artefact.** The fraction of male-biased DHS that reach *any*
  GENCODE gene window is **77.7%** for dynamic (74.7–80.4) and **77.7%** for static
  (75.7–79.5); 76.5% vs 78.8% for STAT5-bound vs not. Conditioning on reaching a
  window leaves the result where it was: dynamic vs static OR 0.59 (0.48–0.74),
  STAT5-bound OR 0.57 (0.47–0.69), hypox OR 0.68 (0.56–0.83).
* **Not a distal-enhancer artefact.** Median \|distance to TSS\| is 26,122 bp for
  dynamic and 24,025 bp for static; the class mix is 96.0% / 2.0% / 1.9%
  enhancer / insulator / promoter for dynamic and 92.3% / 5.3% / 2.3% for static.
* **It is in the published data itself.** Asked entirely inside the eLife table,
  with *their* TAD-based target gene and *their* sex-bias call and none of our data:
  dynamic male-biased DHS target a male-biased gene in 14.7% of cases (123/834) vs
  17.8% for static (338/1,895), **OR 0.80 (0.63–1.00), p = 0.052**. Same direction,
  weaker — consistent with our result being a sharper read of a real property of
  the resource, not an artefact of our rule.

**What is true, and must not be overstated in either direction:** both classes of
sex-biased chromatin are enriched at our male-biased genes. Genes carrying a
**dynamic** male-biased DHS are male-biased at OR **2.28 (1.83–2.84)**; genes
carrying a **static** one at OR **2.89 (2.48–3.35)**. The GH-pulse-driven chromatin
is therefore associated with our programme — it is simply not *preferentially* so.

The continuous scores say the same thing with more nuance. Against our gonadal-sex **t**:

| Gene chromatin score | Spearman ρ | 95% CI | p |
|---|---|---|---|
| sex, log2 male / female accessibility | **0.226** | 0.210–0.242 | 1.3 × 10⁻¹⁷⁴ |
| GH pulse, log2 STAT5-high / STAT5-low | **0.010** | −0.007–0.027 | **0.23 (null)** |
| hypophysectomy, log2 hypox / intact male | **−0.073** | −0.089 to −0.056 | 3.7 × 10⁻¹⁹ |
| acute GH, log2 (hypox + GH 240 min) / hypox | **0.052** | 0.035–0.069 | 1.2 × 10⁻¹⁰ |

So the **pulse** axis is flatly null, while **pituitary dependence** and **acute GH
response** are non-null and in the GH-consistent direction (the more male-biased a
gene is in our data, the more its chromatin closes without the pituitary and
re-opens after a GH injection) — but at ρ ≈ 0.05–0.07 these are a twentieth the
size of the sex axis. And in a joint model, GH-pulse responsiveness adds nothing
at all beyond chromatin sex bias: coefficient on the sex score **1.443
(1.343–1.538)**, on the GH-pulse score **0.004 (−0.155 to 0.162), p = 0.96**.

### R3 — the sex-polarised zonation genes are at sex-biased chromatin, beyond their own sex bias. **SUPPORTED.**

| Test | Estimate | 95% CI | p | Counts |
|---|---|---|---|---|
| **Z1** the 170 zonation genes carry a sex-biased DHS | OR **4.56** | 3.24–6.34 | 9.5 × 10⁻¹⁷ | 57/170 (33.5%) vs 1,935/19,414 (10.0%) |
| **Z2** adjusted for \|gonadal-sex t\| and log10 locus width | OR **2.40** | 1.65–3.48 | 4.0 × 10⁻⁶ | 170 genes |
| **Z4a** testes-zonated genes carry a male-biased DHS | OR **3.98** | 2.49–6.16 | 3.0 × 10⁻⁸ | 27/130 (20.8%) vs 6.2% |
| **Z4b** ovaries-zonated genes carry a female-biased DHS | OR **21.0** | 10.6–41.2 | 3.4 × 10⁻¹⁶ | 19/40 (47.5%) vs 4.1% |

This was the test expected to be under-powered, and it is the one that came back
hardest. The zonation programme sits at sex-biased chromatin **of the matching
sex**, and does so over and above what each gene's own gonadal-sex bias explains.

The continuous zonation results are weaker and are reported as such: our
zone-by-sex interaction t against the chromatin sex score, ρ = 0.008
(−0.009 to 0.025), **p = 0.34, null**; against the GH-pulse score ρ = 0.035
(0.019–0.052). The one clear continuous signal is the mean difference in
interaction t between genes with and without a male-biased DHS: **+0.517
(0.364–0.671), p = 5.8 × 10⁻¹¹, n = 1,229**.

**The specificity control did not come back clean.** Our `portal_vs_Central` t —
zonation with no sex in it, which should not track chromatin sex bias at all —
correlates with the chromatin sex score at ρ = 0.039 (0.022–0.056),
p = 1.5 × 10⁻⁶. It is tiny, and six times smaller than the sex axis (0.226), but it
is not zero. Some of the zonation-to-chromatin association may therefore be a
general property of zonated loci rather than anything sex-specific, and we say so.

### R4 — the GH/STAT5 chromatin beats the steroid-receptor cistromes on our own genes. **SUPPORTED.**

Same universe, same ±10 kb rule, same liftOver chain, same Fisher test; only the
peak set changes.

| Peak set at our 4,042 sex-biased genes | % with a site | Fold enrichment (95% CI) | OR (95% CI) | p |
|---|---|---|---|---|
| **sex-biased DHS** (GH / STAT5 chromatin) | 18.0% vs 8.1% | **2.21 (2.04–2.41)** | **2.48 (2.25–2.74)** | 1.2 × 10⁻⁶⁷ |
| AR site | 28.1% vs 20.6% | 1.37 (1.29–1.45) | 1.51 (1.39–1.64) | 6.7 × 10⁻²⁴ |
| ERα site | 57.2% vs 44.0% | 1.30 (1.26–1.34) | 1.71 (1.59–1.83) | 3.5 × 10⁻⁵¹ |
| sex-**independent** DHS (specificity control) | 94.4% vs 72.2% | 1.31 (1.29–1.32) | 6.53 (5.68–7.53) | 2.5 × 10⁻²⁴³ |

The fold-enrichment lower bound for sex-biased DHS (2.04) clears both steroid
point estimates, so R4 is supported as prespecified; the odds-ratio scale, which
has no ceiling, agrees with non-overlapping intervals.

**Two things about this table must be said plainly.**

1. **Our AR and ERα recomputation reproduces Figure S7E exactly** — 1,137 of 4,042
   sex-biased genes with an AR site (28.1%), p = 6.7 × 10⁻²⁴; 2,314 (57.2%) with an
   ERα site, p = 3.5 × 10⁻⁵¹ — identical counts and p-values to the note in
   `scripts/figures/figure_s7.R`. The **fold** differs (1.37 here vs 1.27 there,
   and 1.30 vs 1.23) purely by definition: Figure S7E divides by the rate in *all*
   matched genes, this workflow divides by the rate in the *complement*. Both are
   right; they are not the same quantity. Per the house rule, the computation is
   reported and the difference flagged rather than reconciled by assertion.
2. **Do not read the control row as "AR is no better than nothing".** Its fold of
   1.31 looks like AR's 1.37, but with a 72.2% baseline the arithmetic ceiling on
   fold enrichment is 1.385, so that number is pinned against its ceiling and is
   not comparable with a fold computed at an 8% or 20% baseline. The honest version
   is the one in the OR column, where all four differ.

### Strain — are these sites open in CAST as well as B6? (descriptive, no rule)

Our Western-diet cohort is a *M. m. castaneus* × C57BL/6J F1. The GSE130912 peak
files are mm9, as the DHS are, so they were intersected directly.

| | open in B6 | open in CAST | open in both | open in CAST **given** open in B6 |
|---|---|---|---|---|
| male-biased DHS (n = 2,729) | 50.8% (48.9–52.6) | 50.9% (49.0–52.8) | 37.8% (36.0–39.7) | **74.5% (72.2–76.7)**, n = 1,385 |
| female-biased DHS (n = 1,366) | 22.2% (20.1–24.5) | 22.0% (19.8–24.2) | 12.8% (11.1–14.7) | **57.8% (52.1–63.2)**, n = 303 |

Read conservatively. The absolute rates are low because GSE130912 is a separate,
shallower merged peak list, not because half these sites are absent in B6. The
informative number is the conditional one: of the male-biased DHS detected in B6
liver, about three quarters are also detectable in CAST liver; for female-biased
DHS, about three fifths. The CAST peak list carries no differential statistics, so
it can say a site is detectable in CAST and cannot say it is sex-biased there.
Nothing in R1–R4 depends on this either way: Table S13, the source of every
gene-level statistic above, is the **FCG** cohort, not the F1 Western-diet cohort.

### Secondary, no decision rule

The a priori 97-enzyme lipid-metabolic panel: 22 of the 94 in the universe (23.4%)
carry a sex-biased DHS vs 10.1% of the rest, OR 2.72 (1.60–4.44), p = 1.9 × 10⁻⁴.

---

## The decision rule, evaluated

| Rule | Prespecified threshold | Value | Verdict |
|---|---|---|---|
| **R1** sex-bias alignment | both P1 and P2 OR > 1 with CI lower bound > 1 | P1 2.68 (2.35–3.07); P2 5.97 (5.04–7.05) | **SUPPORTED** |
| **R2** GH-responsiveness | ≥ 2 of 3 DHS-level contrasts OR > 1 with CI lower bound > 1 | 0 of 3; all three below 1 (0.62, 0.57, 0.69) | **NO GH SPECIFICITY DETECTED** |
| **R3** zonation | Z2 adjusted OR > 1 with CI excluding 1 | 2.40 (1.65–3.48), p = 4.0 × 10⁻⁶ | **SUPPORTED** |
| **R4** head-to-head | sex-biased-DHS fold CI lower bound above both steroid point estimates | 2.21 (2.04–2.41) vs AR 1.37, ERα 1.30 | **SUPPORTED** |

**Claim gate.** R1 is supported but R2 returned "no GH specificity detected", so
the gate as written is **CLOSED** on the sentence "our sex-biased programme is
associated with sex-biased, **GH-responsive** liver chromatin". The letter may say
that the programme sits at **sex-biased** liver chromatin, that it does so far more
strongly than at the AR or ERα cistromes, and that the same holds for the
**sex-polarised zonation programme** beyond its own sex bias (R3). It may **not**
say that the GH-pulse-responsive fraction is what carries it.

## What this does and does not establish

* It **does** show that our gonadal-sex-biased hepatocyte genes, defined with the
  sex-chromosome complement crossed out by the Four Core Genotypes design, sit at
  liver chromatin that is sex-biased in the matching direction — monotonically,
  across the whole transcriptome, not just at the tails.
* It **does** show the same for the sex-polarised zonation programme, and that this
  survives adjustment for each gene's own gonadal-sex bias.
* It **does** show that this association is roughly twice the size of the AR and
  ERα cistrome associations we currently cite, on an identical universe and rule.
* It **does not** show that GH drives any of it. The GH-pulse-dependent fraction of
  sex-biased chromatin is, if anything, slightly *less* associated with our genes
  than the GH-pulse-independent fraction, and this is a property of the published
  resource, not of our annotation. Pituitary dependence and acute GH response do
  track our t in the expected direction, but at ρ ≈ 0.05–0.07.
* It is an **association between two independent datasets**, not a perturbation.
* The published chromatin is **whole liver**; ours is **hepatocyte** pseudobulk.
  The published sex comparison is intact male vs intact female, which confounds
  gonadal hormones, sex chromosomes and the GH pattern; ours is gonadal sex alone.
* The chromatin scores come from **pooled, single-replicate** normalised counts and
  carry no within-condition replicate error; their intervals come from the spread
  across genes only.
* A ±10 kb window will miss distal enhancer–promoter pairs. It was kept because
  Figure S7E uses it.
* The zonation specificity control is not clean (ρ = 0.039 for a sex-free zonation
  axis), so part of the zonation association may be a property of zonated loci.

## Could not be checked

* **Whether the sex bias of these DHS holds in CAST**, and therefore in the F1
  background of the Western-diet cohort. GSE130912 supplies merged peak lists per
  sex and strain with no differential statistics, so presence/absence is the only
  answerable question. Nothing here depends on it.
* **Chromatin in our own animals.** There is no ATAC-seq or DNase-seq in either of
  our cohorts, so every chromatin statement rests on the published resource.
* **Which gene each DHS actually regulates.** Neither the ±10 kb rule nor the
  authors' TAD rule is a measurement; no contact data (Hi-C, capture) for this
  question is in the repository.

## Draft sentence for the reviewer letter

> We agree that the sex-specific growth hormone secretion pattern, rather than
> direct steroid-receptor binding, is the best-characterised driver of mouse liver
> sex bias, and we have tested our programme against it directly. Using the
> Rampersaud et al. (2023) reference set of 70,211 mouse liver DNase-hypersensitive
> sites and the same gene-assignment rule we used for the AR and ERα cistromes
> (plan and decision rule fixed before any estimate; Workflow 46,
> `results/revision_controls/task11_waxman_dhs/`), our gonadal-sex-biased
> hepatocyte genes are strongly enriched for correspondingly sex-biased liver
> chromatin — male-biased genes for male-biased DHS, odds ratio 2.68 (95% CI
> 2.35–3.07); female-biased genes for female-biased DHS, 5.97 (5.04–7.05) — with a
> monotone relationship across the whole transcriptome between our gonadal-sex t
> statistic and the male/female accessibility ratio (Spearman ρ = 0.23,
> 0.21–0.24). The enrichment is about twice that obtained with the AR or ERα
> cistromes on the identical gene universe and rule (fold 2.21, 2.04–2.41, vs 1.37
> and 1.30). The sex-polarised zonation genes show the same association in the
> matching direction, and it survives adjustment for each gene's own gonadal-sex
> bias (odds ratio 2.40, 1.65–3.48). We note, however, that the association is
> **not** specific to the GH-pulse-responsive fraction of that chromatin: among
> male-biased DHS, the pulse-dynamic, STAT5-bound and hypophysectomy-responsive
> subsets are if anything slightly less likely to lie at our male-biased genes than
> their counterparts (odds ratios 0.62, 0.57 and 0.69), a direction also present in
> the published resource's own gene assignments. We therefore now cite the
> GH/STAT5-associated chromatin landscape, rather than the steroid-receptor
> cistromes, as the better-matched published correlate of our programme, while
> stating explicitly that these data are associative and do not establish that
> growth hormone drives the gonadal-sex effect we report.

---

### Files

| File | Contents |
|---|---|
| `input_inventory.csv` | 28 files, bytes, sha256, role, and why each was or was not used |
| `genome_build_check.csv` | the build determination for each public resource |
| `gene_level_table.csv` | 19,584 rows: our t statistics, zonation category, locus width, every DHS indicator and the four chromatin scores |
| `sex_biased_dhs_annotated.csv` | the 4,095 sex-biased DHS, every annotation used, and whether each landed at one of our genes |
| `enrichment_tests.csv` | 25 two-by-two tests with OR, fold, both intervals, p and all counts |
| `multiplicity_primary.csv` | BH over exactly the seven prespecified primaries |
| `strain_b6_cast.csv` | the B6/CAST strain check with Wilson intervals |
| `decision_rule.csv` | R1–R4 against their prespecified thresholds |
| `all_statistics.csv` | 84 rows, one per statistic: estimate, interval, p, n, note |
| `Task11_waxman_dhs.pdf` | four panels: head-to-head enrichment, the GH-responsiveness contrasts, the decile relationship, the zonation tests |
| `sessionInfo.txt` | R and package versions |

Public input slice: `data/published/rampersaud_2023/` (3.1 MB gzipped CSV), so no
number quotable in the manuscript rests on a file outside the repository.
