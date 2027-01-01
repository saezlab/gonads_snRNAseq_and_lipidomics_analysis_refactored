# Workflow 00G: FACS-sorted 2n / 4n liver nucleus sci-RNA-seq preprocessing

**Script:** `scripts/workflows/00g_ploidy_sorted_preprocessing.R`
**Lines:** ~620
**Purpose:** Imports the three sci-RNA-seq runs of FACS-sorted 2n and 4n liver nuclei from eight mice, merges them, filters, clusters, removes doublets, annotates broad cell types, assigns sex from expression, assigns hepatocyte zonation with the published UCell score and reports the pericentral share by sex within each ploidy fraction.

**Runtime status:** External/HPC reference, not executed by the public pipeline. The
script expects raw alignment output, the sorting metadata workbook and absolute project
paths outside this repository. Heavy; submit through LSF. Reads
`data/RNA/zonation/current/Zonation_Genes.csv`, so run from the repository root.

## Why this workflow exists

Goldfarb et al. 2022 (*Endocrinology* 163(7):bqac059, PMID 35512247) report the same
direction we do — a higher pericentral share in female liver — and raise in their
Discussion an alternative explanation that is specific to counting nuclei: binucleated
hepatocytes are more prevalent in female liver and would inflate female pericentral
nuclei counts. Figure S14G's measure is a per-nucleus proportion, so the objection applies
to it.

The revision has already stood down from the compartment-size reading of Figure S14G: the
proportions depend in part on zonal markers that are themselves sex-biased, rescoring
with sex-neutral markers keeps the direction but not the significance, and the RNA FISH
of Figure S13H finds no significant sex difference. This workflow therefore is **not** an
attempt to rescue that claim. It characterises a second, independent property of the
same measure — whether the zonation call is ploidy-dependent, and whether the female
bias survives within nuclei of a single known ploidy.

## What this cohort can and cannot answer

**It does not measure binucleation.** FACS on DNA content sorts *nuclear* ploidy. A
binucleated hepatocyte contributes two 2n nuclei; a mononuclear polyploid hepatocyte
contributes one 4n nucleus. The two are not distinguished by this sort, and nothing in
this script separates them. The binucleation hypothesis of Goldfarb et al. is tested, if
at all, by cell-level data (the Xenium segmentation), not here.

**Total nuclei per mouse are not comparable.** Sorting was stopped per sample, so the
total (2n + 4n) differs between mice for technical reasons. Within each sample the 2n:4n
proportion is unbiased at the sorter (James, 25 December 2026). Comparisons therefore use
shares, the percentage of pericentral and of periportal nuclei, and not absolute numbers.

**The sequenced nuclei do not keep the 2n:4n proportion.** Per mouse, eight reverse
transcription wells were loaded with 2n nuclei and four with 4n nuclei, 10,000 per well
(`n_expected_cells` 8000 and 4000 in the sample sheets). This was done on purpose, to
recover similar numbers of 2n and 4n *hepatocyte* nuclei, because the 2n fraction also holds
the non-parenchymal nuclei. No 2n:4n share is therefore reported. The script reports how
large a composition difference between the sexes *would have to be* to give the published
difference, which needs only the within-fraction pericentral shares.

**The fractions are not pure.** All eight animals were sorted on a BD FACSDiscover S8 image
sorter (James, 25 December 2026), with image parameters, radial moment among them, to
exclude doublets. By X-chromosome paint FISH on one replicate, doublets of 2n nuclei made up
about 6% of the 4n fraction; conventional sorting on a FACSAria III, used only in
pre-experiments, gave about 20%. In the same test about 23% of the image-sorted 2n nuclei
appeared to have three X signals, against about 5% after conventional sorting. They were of
intermediate size, and the experimenter considers them possibly 4n nuclei gated wrongly, so
the purity of the 2n fraction is uncertain. Mixing in either direction makes the two fractions more alike and would
shrink a 4n-to-2n difference, not create one.

Source for the wet-lab facts: the laboratory report of the experimenter, not in the
repository.

**These are not the Figure S14G animals.** Eight separate mice (four female, four male by
the sorting record), not the 43 FCG animals. Supporting evidence about the behaviour of
the measure; never a re-analysis of Figure S14G.

**It is underpowered for the published effect.** Four animals per sex. From the 43-animal
cohort the per-animal `pc_all` difference is 6.9 percentage points with a pooled SD of
0.0369 (Cohen *d* = 1.87), which gives 60% power at *n* = 4 per sex; the smallest
difference detectable at 80% power is 8.8 points. On `pc_assigned` the published
difference is 4.2 points (*d* = 0.91) and power at *n* = 4 is 19%. An interval that
includes zero here is weak evidence of absence, and is reported as such. This mirrors the
reasoning recorded in 00F, which declines a compartment-proportion comparison at three
animals per sex for the same reason.

## Design

| | |
|---|---|
| Animals | 8 (`mouse2`, `mouse3`, `mouse4`, `mouse5` female; `mouse15`, `mouse19`, `mouse20`, `mouse21` male) |
| Libraries | 16 — each animal sorted into a `-2n` and a `-4n` fraction |
| Sequencing runs | 3 (`45097`, `45144`, `45178`), merged as additional nuclei |
| Design | ploidy paired within animal; sex between animals |
| Replicate unit | the **animal**, in every test |

The three runs carry the same sixteen libraries but **disjoint p5/p7 PCR index ranges**
(p5 column 09 / 11 / 10; p7 row H / G / H), so they are three PCR sub-libraries of one
RT+ligation pool and their nuclei are different nuclei, not the same library resequenced.
They are merged as additional nuclei and counts are **not** summed per barcode — exactly
the treatment 00F gives the two P14 batches, and the same barcode-disjointness assertion
is made before merging.

Sex is not in the samplesheet. A sorting record exists
(`james_misc/oskar/20251103/metadata.xlsx`, `sex_group`) and is preferred over inference,
but as in 00F it is kept as `recorded_sex` and the call is made from the data — chrY gene
counts (all of chrY except `Sry` and `Erdr1y`) against `Xist`, per library, with a
10-fold separation required on both markers — and then compared with the record. Because
each animal has two libraries, the call is additionally required to agree across both
ploidy fractions and across all three runs of the same animal; a disagreement would be a
sample swap and is refused rather than resolved by majority.

## Zonation rule

Part 1 is `00b_fcg_zonation_preprocessing.R` lines 225–414 with the cohort constants
changed, so the rule is the current one (release `expanded_markers_20261116`, marker set
`published30`) and not the retired two-gene `Cyp2e1`/`Cyp2f2` assignment: full PC/PP
marker panel from `data/RNA/zonation/current/Zonation_Genes.csv`, 5–95% detection filter
re-derived on this dataset, UCell on the counts layer with `maxRank` re-derived on this
dataset, `scorable` = at least one kept marker detected at each pole,
`zonation_score = scale(PC_UCell) − scale(PP_UCell)` standardised over all hepatocytes
(`scale_on_scorable = FALSE`), Pericentral if the score exceeds zero. The headline metric
`pc_all` is pericentral nuclei over **all** hepatocyte nuclei of that animal, as in
Figure S14G.

Part 2 re-runs the identical rule through a factored `assign_zonation()`, which is
checked against Part 1's own output before use.

## Departures from the 00B–00F pattern

Everything not listed here follows 00F step for step: the 500 UMI floor, the per-dataset
mean + 3 SD ceiling, `FindNeighbors(dims = 1:20)`, `FindClusters(resolution = 0.03)`,
`scDblFinder(dbr = .02, clusters = Idents())`, the five-marker-set cluster scoring for
cell types, the sex call, the pseudobulks and the QC summary.

1. **`sample_name` is a library, not an animal.** Every other cohort has one sample per
   animal. Here each animal contributes a `-2n` and a `-4n` library, so `mouse` is added
   as the animal identifier and `ploidy_group` as a sample-level covariate. All tests use
   `mouse` as the replicate unit and ploidy as a within-animal factor.
2. **Three runs rather than one or two**, merged by 00F's rule.
3. **Part 2 is new.** A 4n nucleus carries several times the UMIs of a 2n nucleus, and
   the zonation call depends on detecting markers, so depth is a candidate confound no
   other cohort has. Part 2 re-runs the assignment in a within-2n score space, a within-4n
   score space, and a depth-matched space produced by binomial thinning to the 2n median
   UMI — using 00F's `thin()` routine verbatim — and tabulates assignability and
   pericentral rate by UMI decile within each fraction. The Part 1 assignment is
   unchanged.
4. **Part 3 is new**: the per-animal composition table, the sex and ploidy tests, and the
   sensitivity calculation.
5. **Import annotation.** 00B and 00F pass gencode vM34 although the alignments were made
   against vM31. This cohort was also aligned against vM31 and is likewise imported with
   vM34, so the gene universe, the gene-type filter and the chrY panel match the other
   cohorts. The mismatch is inherited deliberately; correcting it here alone would break
   commensurability.
6. **The cell-type assignment rule, though not the marker panels.** 00F z-scores each
   marker across clusters and calls anything below z = 0.5 "Unassigned". That cut assumes
   whole-liver composition. In a FACS-sorted hepatocyte prep most clusters are
   hepatocytes, so the hepatocyte score is pinned near zero by its own ubiquity while the
   rare types trivially reach z = 4, and the cut then discards the hepatocytes it was
   meant to find. Run verbatim here it left **nine of eighteen clusters unassigned and
   kept 47,000 of 143,422 nuclei**; because the clustering is unintegrated and tracks
   libraries, the loss fell on whole animals, leaving four libraries with 4–74
   hepatocytes — three of them female. A per-animal proportion over 4 nuclei is not a
   measurement, and it would have decided the sex comparison.

   Clusters are matched instead on **absolute marker detection**: the fraction of a
   cluster's nuclei detecting at least one marker of a set, assigned to the set with the
   highest value provided it clears 0.10 and is at least twice the runner-up. "At least
   one" rather than a mean over the set, because the panels mix an abundant transcript
   with a transcription factor (Alb with Hnf4a) and a mean is dominated by snRNA-seq
   dropout of the TF. All eighteen clusters now resolve, at ratios of 5.2 and above, and
   **115,800 nuclei are kept**.

### The annotation is checked against the sort

Polyploid nuclei in liver are hepatocytes; non-parenchymal cells stay diploid. So a 4n
gate must come back nearly pure hepatocyte, and the endothelial, stellate and immune
nuclei should sit almost entirely in the 2n gates. That is a fact about the FACS and about
liver biology, independent of the marker panel, so it is a genuine external check rather
than a restatement — the role the husbandry record plays for the sex call. The script
asserts it, and the corrected annotation satisfies it:

| | 2n | 4n |
|---|---|---|
| Hepatocytes | 62,655 | 53,145 |
| Endothelial cells | 15,114 | 532 |
| Stellate cells | 7,596 | 293 |
| Immune cells | 3,902 | 185 |

Hepatocyte share: **4n 96.1–99.9%, 2n 60.6–88.9%**; 96.3% of non-parenchymal nuclei fall
in a 2n gate; the smallest hepatocyte population in any library is 3,774 nuclei. A fourth
assertion puts a floor of 500 on that last number, because 00F's rule did not fail loudly
here — it failed by quietly producing per-animal proportions from a handful of nuclei.

### Not a departure, but it bears on the result

`import_samples_seurat_raw()` applies a 500–10000 UMI window by default and every other
cohort takes that default. At a 4n median UMI of up to 6676 that ceiling removes a large
and strongly ploidy-dependent share of the 4n fraction — in effect a ploidy filter that
no cohort in this paper was designed to apply. **The default is kept in the primary
path**, because changing it would make these numbers incomparable with Figure S14G's. The
script imports without the ceiling, re-applies it immediately, and reports in
`ploidy_diagnostics/umi_ceiling_effect_per_sample.csv` what it removes per animal, per
ploidy and per sex. The assignment is not re-run without it: that would require the
clustering and cell-type pass to be repeated on a different nucleus set, and the
diagnostics that bear on the zonation call are the within-fraction, depth-matched and
UMI-decile ones.

## Named outputs

Written under `ploidy_sci/`:

- `annotated.rds` — all nuclei, with `cell_type`, `sex`, `mouse`, `ploidy_group`, `batch`
- `pcppheps_score.rds` — hepatocytes with the zonation score and call
- `ploidy_zonation_pseudobulks_score.rds` — library × zone × sex pseudobulks
- `ploidy_pseudobulks.rds` — library × cell type × sex pseudobulks
- `zonation_score_marker_detection.csv`, `zonation_score_per_nucleus.csv.gz`
- `glul_counts_per_nucleus.csv.gz` — Glul counts of the hepatocyte nuclei that have any
- `sex_assignment.csv`, `sex_assignment_per_run.csv`, `sex_assignment.pdf`
- `qc_summary.csv`, `qc_umi_cap_effect.csv`, `doublet_rate_per_sample.csv`,
  `cell_type_by_library.csv`
- `per_mouse_zonation.csv` — the per-animal × ploidy table all tests are run on
- `test_sex_within_ploidy.csv`, `test_ploidy_paired.csv`, `test_sex_by_ploidy.csv`,
  `test_lmer_sex_by_ploidy.csv`, `sensitivity_composition_needed.csv`
- `ploidy_diagnostics/per_nucleus_all_score_spaces.csv.gz`,
  `ploidy_diagnostics/umi_decile_assignability.csv`,
  `ploidy_diagnostics/umi_ceiling_effect_per_sample.csv`

Intermediate checkpoints (`imported_uncapped.rds`, `imported.rds`, `filtered.rds`,
`clustered.rds`, `doubletless.rds`) follow the 00F convention. `PLOIDY_STAGE=import`
runs the import alone; `PLOIDY_STAGE=main` resumes from `imported_uncapped.rds`.

## Downstream use

Figure S14D, drawn by Workflow 29 `--nuclear-ploidy`
([plan](29_zonation_sex_neutral_markers.md)) from the byte copies of
`zonation_score_per_nucleus.csv.gz`, `per_mouse_zonation.csv` and
`glul_counts_per_nucleus.csv.gz` in `data/cohorts/ploidy_sorted/`; copy them again after any
rerun. The Glul file was added after the run of 25 December 2026, by running its lines on the
saved `pcppheps_score.rds`. Nothing here reinstates a compartment-size interpretation of the Figure S14G
proportions — the sex-biased-marker problem is untouched by it, because these are the
same markers.

## Caveats

- Registered in `docs/workflow_dependencies.json` and `docs/manuscript_index.json`.
- An earlier run (`james_misc/oskar/20250928`, sequencing run 44699) holds 16 libraries of
  eight mice, six of them not in this workflow (mouse1, 6, 7, 16, 17 and 18). It is a
  pre-experiment and not used here; its sample sheet records "image" and "conventional" sorts.
- Doublet calls are uneven: 25% and 27% of the 4n nuclei of mouse5 and mouse4 were removed,
  against 0.4–11% in the other 4n libraries (`doublet_rate_per_sample.csv`). This is not the
  FISH figure above. The calls are transcriptomic, and 90% of these nuclei lie in four
  hepatocyte clusters that hold little else than one of the two mice, so scDblFinder
  probably reads a mix of two such clusters as a doublet. The result does not depend on them:
  with all called doublets kept, the 4n − 2n difference among assigned nuclei is +18.8
  points (95% CI +7.3 to +30.2, p = 0.006; one-off check, 25 December 2026).
- Not wired into `PIPELINE.md`; there is no argument parser or validate-only mode.
- Absolute paths are those of the original analysis environment.
- Reruns overwrite the named outputs in place.
