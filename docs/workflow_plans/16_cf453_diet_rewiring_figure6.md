# Workflow 16: Diet shifts in selected sex-specific zonation programmes

## Current parents, modes and layout entry (18 November 2026)

Defaults are `analysis_current("cf453_models/models.rds")`,
`analysis_current("cf453_direct_diet/diet_analysis.rds")` and output
`analysis_current("cf453_rewiring")`. Both generated parent caches are mandatory;
the selected Workflow14 parent's adjacent `provenance_sha256.csv` is also read,
unless `--parent-provenance` overrides it. The two parents must contain identical
metadata and modeled RNA. Supplying `--parent` alone does not redirect `--direct`
to a sibling fresh run: specify both explicitly when reproducing elsewhere.
The code does not run14 or15 when a cache is absent.

CLI accepts `--parent`, `--direct`, `--parent-provenance`, `--output` and either
`--models-only` or `--plot-only`. There is no `--validate-only`, bootstrap-count
or seed CLI option. Default/full execution computes all anchor/edge/class/LOO and
999-bootstrap statistics before plotting/reporting. `--models-only` saves this
complete numerical analysis as `rewiring_analysis.rds` plus tables/provenance;
it is not a cheap input/model check. `--plot-only` reads that object from
`--output` and rewrites exports, without reading another supplied parent.
New analyses reject nonempty destinations except a lone `QA/` directory.

Public RNA inputs are CSV transports; expected frozen RDS hashes are verified
against their exact exports with original identity and opened-file provenance
kept separate. Generated model/analysis caches are ignored. A public clone
must run14 models-only, then15 models-only from that parent, then16 with both
fresh parent paths. It does not need the historical30-panel network output.

The separate `scripts/reports/cf453_figure6a_layouts.R` accepts only
`--parent=<rewiring_analysis.rds>` and `--output`; defaults are current rewiring
and `analysis_current("cf453_layouts")`. It reads saved anchors/effects, preserves
selection and creates two independent layout alternatives. It does not fit or
resample. It calls `analysis_assert_not_approved_output()` before writes, so the approved
root/descendants are rejected even when model caches are absent. The declared
default output is an approved lookup location and rendering needs an explicit
fresh `--output`. Outside the protected root there is no general nonempty-output
guard, so existing review exports can be overwritten. Retained-original
hashes are checked through the relocation/CSV identity resolver. PNG/PDF/SVG
packaging/review scripts are separate tools, not implicit statistical stages.

Production parent reuse checks the recorded input-data identities, not every
mutable code/plan row in a historical provenance file. New exports record current
code/docs hashes. Historical strict export-QA can separately compare all recorded
source/plan hashes and therefore report source-snapshot drift after documentation
edits. Preserve approved manifests/results; do not refresh them to hide that drift.

## Revised manuscript Figure 6

Run `Rscript scripts/reports/cf453_revised_figure6.R` from the repository root
with a fresh `--output=PATH`; add `--full-edges=PATH` to verify against the complete ledger and draw the network reference. The renderer adapts the
four diet sections of the original `figure_6.R` (now 6E, S20C, old 6L and old 6M; source SHA256
`eacda6c1e51df01634456eccfa5bbf8a7fe6c4e8ce5cee8a3db4919c259e4249`). It reads
saved tables and produces 6E and S20C, plus the Heatmap6J_two_blocks and Network6K_reference views when the full ledger is given. Figure 6A (study design) is drawn by `scripts/reports/cf453_study_design_panel.R`; 6C (H&E) and Figure S18C by `scripts/reports/cf453_histology_panel.R`; S20A, 6B and Figure S18B come from [Workflow 19](19_manuscript_cohort_panels.md).
See [the revised Figure 6 index](../../results/current_panels.md#section-06).

| Panel | Saved input | Display |
| --- | --- | --- |
| 6E | Workflow 15 `tables/lipid_results.csv` (`--lipids`) | `sex_diet` log₂ effect and BH q. Positive means a more positive WD-minus-SD change in males. Label the three smallest q values per significant signed group, using the saved row order at ties. Plain plotmath axis titles (no ggtext). |
| S20C | Workflow 16 `source_data/Fig6A_anchor_gene_shifts.csv` (`--anchors`) | One column per gene for the 35 genes of the 40 selections, grouped by class and ordered by own-sex zonation; PP-minus-PC moderated t in females above and in males below. Filled SD and open WD. All 35 genes are named; those with direct diet × sex × zone BH q ≤ 0.05 are in bold and carry a star. |
| old 6L, two-block reference | Workflow 16 `source_data/Fig6B_lipid_class_shift.csv` (`--classes`) and Workflow 03 `enrichment/lipid_class_enrichment_gonadal.csv` (`--class-order`) | Two heatmap blocks follow the Figure 1 order and show classes with at least five species (FAHFA species are in FA; 18 December 2026). Labels round saved signed percentage-point shifts. Greyscale shading caps the magnitude at 25, with the colour bar on the right. The source export preserves all class estimates and intervals. |
| Network reference | Workflow 16 `source_data/Fig6C_network_gain_loss.csv` (`--network`) and full `tables/edges.csv` (`--full-edges`) | One gene per sex/zone with up to six saved partners. Boxes show each pair's Pearson r on SD → WD. Black and grey lines indicate higher and lower absolute r on WD, respectively. |

The defaults use the five shipped CSVs. Supply the matching full ledger from a
local result or a new Workflow 16 run. The shipped `tables/network_edges.csv`
is a selected subset. The renderer checks complete coverage of the eligible
lipids crossed with the selected context/gene programmes, reproduces the pooled
BH adjustment from saved p values and verifies the plotted correlations and
p/q values against the ledger. Those tests concern within-diet correlations.
The changes in old 6L and old 6M are exploratory. Workflow 03 contributes class order to
Old 6L and all association estimates come from the standalone diet cohort.

Each run writes PDF, SVG and 300-dpi PNG files, plotted CSVs, a panel manifest
with placement dimensions, input SHA256 hashes, verification counts and R session
information. Rendering uses ggplot2 ≥ 3.5, ggrepel, scales, svglite, ragg and
digest, with Quartz PDF on macOS and Cairo PDF elsewhere. The approved release
and legacy trees are protected. See the replay examples in
[the pipeline](../../PIPELINE.md#standalone-diet-execution). Run
`Rscript tests/test_cf453_revised_figure6.R` with an optional full current edge
ledger path to check the saved estimates and reject inconsistent inputs.

## Trajectory view of old Figure 6M and November A4 layouts

The correlation-by-diet view is exported as `Trajectories6K`.
Index 6E and 6G under `6BE_revised`, and 6L, 6M, S19F and S19G under workflow 16. Use fresh runs of both renderers. Older network runs
claim Figure6E and predate the relettering. The old 6M ledger
retains the input basename and adds the path required for replay validation.

`scripts/reports/cf453_manuscript_panels.R` renders the approved A4 panels from
the Workflow15 `tables/lipid_results.csv` and Workflow16
`source_data/Fig6C_network_gain_loss.csv`. The defaults read the shipped
tables. For a fresh run, pass both `--lipids=` and `--edges=`. Supply an explicit
fresh `--output=` outside the published and legacy roots. Workflow17 supplies
the two paths from its own 15/16 stages. Rendering uses ggplot2 ≥ 3.5, scales,
ragg, digest and ggrepel for labels on alternate selections.

The November 5B layout uses female and male moderated WD-minus-SD t statistics with
asinh(t/2) display axes. The fixed Figure 5A display rule requires absolute
diet-by-sex t above 4.4 and absolute t below 1 in the opposing sex. The
published categories contain 9 female decreases, 2 female increases and
5 male increases among 966 eligible lipids. The low-t band is descriptive.
The saved interaction BH q values remain available in the source table.

The November 5E layout uses the saved representative and up to six saved partners in
each context. Each pair uses the same lipid ID for the within-sex abundance
effect and both correlations. Each arrow connects open SD to filled WD at a
fixed log2(WD/SD) on square panels with shared scales. The current genes are
Fmo3, Cyp3a41a, Col27a1 and Osbpl3. The source edge selection and its inference
limits are documented below. For other valid selections the renderer lays out
the saved partners, with empty contexts shown explicitly.

The saved November A4 exports are under `analysis_current("cf453_manuscript_panels")`.
The native anchor, class and network filenames below retain their Workflow16
numbers. Run `Rscript tests/test_cf453_manuscript_panels.R` to verify selection
counts, arrow geometry and source-table replay.

Requested 2 November 2026 as three independent Figure 6 panel groups closer
to Figure 5. Preserve workflows 14/15 and their outputs. This is a standalone
analysis of 28 approximately 10-month-old wild-type mice: seven per sex and
standard-diet (SD)/Western-diet (WD) group. No original FCG data enter the
analysis and no cross-cohort conservation claim is intended.

## Inputs and RNA selection

Read validated Workflow 14 models.rds and Workflow 15 diet_analysis.rds.
Verify every recorded parent input against Workflow14 provenance; retain its
data-driven eligible-gene/lipid ledgers and the balanced 56-zone-profile roster.
Reuse the eight-cell mouse-blocked limma fit and declared FDR families.

For each selection diet and sex, require sex x zone q<=.05 (Workflow 14
primary family), own-sex zonation q<=.05 (secondary zonation family), and
other-sex absolute zonation t<1. The latter is a descriptive specificity
gate, not evidence of no zonation/equivalence in the other sex. Positive
PP-minus-PC effect defines PP, negative defines PC. Select five genes per
sex/zone, ranking decreasing absolute own-sex zonation effect, then
interaction q, own zonation q, gene symbol. Selection uses only anchor-diet
RNA, not the diet shift or lipid correlations. Never relax gates to fill a
panel. Track the same genes in the other diet regardless of its significance.

## Three panel groups

A: two scatter facets, SD-selected SD->WD and WD-selected WD->SD, each with
up to20 selected genes (underfilled bins retain all eligibility gates). Female PP-PC t is x, male PP-PC t is y, matching Figure5A.
Open endpoints are SD; filled endpoints WD. Arrow starts in selection diet.
Colour encodes anchor sex/zone. Solid arrows have direct three-way diet x
sex x zone q<=.05 from Workflow 15's genes x three direct contrasts family;
other arrows are dashed. Export raw effects and direct interaction evidence.
In this balanced model each gene has exactly the same moderated SE across
the four simple zonation contrasts: its t trajectories are effect trajectories
divided by that common gene-specific SE. Across genes the SE scaling differs.
Selection can induce regression to weaker destination estimates. Arrows
themselves are not tests of diet differences.

B: four-context heatmap (female/male x PP/PC), using the union of A-selected
genes in that context, fixed in both diets. Correlate matched per-zone RNA
and whole-liver lipids across seven mice per sex/diet. No lipid spatial
measurement or duplicate lipid replication is implied. At |r|>=.65, define
E = class pair-hit rate minus pair-hit rate across all other lipid classes.
Display E_WD-E_SD in percentage points. Export both class/rest rates, counts
and denominators, raw density changes and continuous mean-|r| excess change.
This describes relative class association in selected programmes, not a
genome-wide enrichment test. Do not treat dependent edges as independent.
Recalculate nominal Pearson p and global BH over the explicitly selected
context/diet/gene/lipid family for transparency, not selection.

Use 999 independent-arm mouse bootstrap draws (seed 20261102), resampling
matched RNA/lipid vectors together. The same indices apply to both zones
and all features in a sex/diet group. If any modelled gene or lipid is constant
in a context/draw, mark the entire context/draw invalid, preserving fixed
denominators. Export valid/undefined counts, conditional percentile intervals
and directional sign fractions. Optional markers indicate >=.90 bootstrap
directional stability, not significance. Table-only threshold sensitivities
.60/.65/.70/.80 and observed broader all-strict-eligible programme sensitivity
do not create extra figure panels.

C: up to four gene-centred example networks, one per sex/zone. Genes must
come from the same A-selected union. Gained edge: |r_SD|<=.4, |r_WD|>=.8,
and change in |r|>=.5; lost is the reverse. Require all seven high-diet
leave-one-mouse-out correlations |r|>=.65 with the full-data sign and all
seven low-diet omissions |r|<=.65. Export min high-minus-max low strength
(equivalent to minimum across all49 independent-arm omission combinations).
Require >=90% of 999 bootstrap draws defined and >=.90 directional stability
for the change in |r|. Examples remain exploratory, selected from the same
data, without calibrated rewiring p values or causal interpretation.
Rank genes by eligible edge count, maximum absolute strength change, best
anchor interaction q, then symbol. Select up to three gained and three lost
partners, fill to six from remaining eligible edges. Show identical partners'
SD and WD r values, gain/loss colours, gene-above-lipid-boxes motif. Leave an
unsupported context empty rather than lower thresholds.

## Implementation, outputs and verification

Entry: scripts/workflows/16_cf453_diet_rewiring_figure6.R. Core, plots and
report: scripts/core/cf453_diet_rewiring*.R. Output directory:
`analysis_current("cf453_rewiring")` (use a fresh output for reproduction). Save rewiring_analysis.rds, bootstrap
indices, eligibility/selection/edge/class ledgers, three source CSVs, three
PDF/SVG/300-dpi PNG groups, manifest, legends/methods and portable ZIP.
No assembled manuscript figure or extra supplementary plots.

Run every new/modified R script immediately. Independently verify anchor
eligibility/ranking, exact r against stats::cor, matched mouse order, fixed
denominators, class/rest definitions, bootstrap invalidity and pairing,
LOO gates and all49 separation, source-table joins, direct q annotations,
input/code hashes and CLI replay. Render and inspect all PDFs, check bounds,
vector SVG and PNG resolution. Report small n, conditional selection and
resampling limits. Supplied normalized RNA is not raw counts; aggregation,
nuclei/batch/litter and randomisation provenance remain unestablished.

## Historical two-marker three-panel results (2 November 2026)

Both anchor diets support all four five-gene bins: 40 selections, 34 distinct
genes. Fixed context unions are female PP10/PC7 and male PP8/PC9 genes.
Six SD-selected and three WD-selected arrows have the direct three-way
q<=.05 annotation. All 1,129 primary-QC lipids vary in both diets.

The explicit selected family contains 76,772 correlations; none passes BH
q<=.05. Class ΔE spans -33.41 to +72.43 percentage points. All 120 conditional
95% bootstrap ranges include zero. Two cells have >=.90 directional fractions;
the largest shift is female-PC LPG, represented by only one lipid species.
Class-summary paired-diet draws are defined for 993/999 female and 991/999
male draws, using the entire-context gate. Edge-specific valid counts are
separate and can be higher. No class shift is presented as confirmed enrichment.

LOO and bootstrap gates retain 228/136/232/255 display-eligible edges in
female PP/PC and male PP/PC respectively. Ranked examples are Fmo3,
Cyp3a41a, Col27a1 and Osbpl3, with six partners each (Fmo3 five gained/one
lost, others three/three). Their percentile ranges and full conditional
stability ledgers remain available; threshold-defined gain/loss is exploratory.

Independent numerical audit passes 677 check groups, maximum discrepancy
1.67e-15, including all 76,772 correlations, 537,404 omission coefficients,
2,033,964 candidate-edge bootstrap coefficients, complete class bootstrap
arrays/invalidity, all49 omission separation and deterministic selection.
A fresh CLI model run reproduces all 16 saved top-level components exactly.
All three PDFs were rendered and individually inspected; page bounds,
vector-only SVGs and 300-dpi PNG dimensions pass. Source and CLI-export
checks and bundle verification are recorded under QA/ and the completion
manifest. Exact historical reproduction needs matching historical14/15 parent
paths; defaults now use the expanded-marker release. With explicit parents and
a fresh --output,
--models-only exports numerical results, --plot-only regenerates panels from
saved rewiring_analysis.rds. Package with
`python3 scripts/reports/package_cf453_diet_rewiring.py`.

## Historical two-marker Figure5A layout production, 4 November 2026

The user requested two review candidates without replacing the existing
figure: a four-state heatmap and row-wise SD/WD paired dots. Read the saved
Workflow 16 anchors only; no model fitting, reselection, RNA resampling or
network changes. Export under `results/cf453_diet_rewiring_figure6/`
`layout_comparison_20261104/`, using a separate report entry
`scripts/reports/cf453_figure6a_layouts.R` and matching core modules.

Deduplicate the 40 anchor selections to 34 genes, preserving each gene's
sex/zone programme and its SD/WD/both selection membership. Within each
programme, order by decreasing absolute direct three-way effect, then gene;
this is display ordering only. Both views use this same order, four fitted
female/male x SD/WD PP-minus-PC effects (natural-log normalized-expression
differences, not log2FC), and the same direct three-way q<=.05 marker.
Nine of34 genes carry that marker; it tests sex-dependent diet modification
of zonation and is distinct from anchor selection.

Option1: 34 aligned gene rows, Female SD/WD then Male SD/WD columns; one
common symmetric signed effect scale, no row standardization or clipping.
Use a zone-direction palette distinct from female/male colours; show programme
row blocks, SD/WD/both selection annotation and direct-q marks separately.
Option2: four programme blocks in2x2 layout; each gene has separate female
and male tracks, SD open and WD filled, joined by horizontal segments. The
same signed effect axis applies to every block, with zero and PC/PP direction
labels; names are aligned outside the point field. All movement reads SD->WD.

Export each candidate as independent PDF/SVG/300dpiPNG with source CSV,
plus common34-gene ledger, manifest, short legends, provenance and ZIP.
Retain original panels/B/C, analysis object and main bundle unchanged.
Verify exact saved-effect/q joins, deduplication and membership, all136
plotted values in each candidate, common scales, no row transformation,
nine test markers, graphic bounds/vector/dimensions, and inspect both PDFs.

## Versioned score-zonation update (16 November 2026)

Workflow 16 derives parent provenance beside its supplied model cache (or uses
`--parent-provenance=PATH`). All statistical, FDR, anchor and resampling gates
remain fixed. Anchor-bin availability/selected/requested counts are exported;
underfilled bins retain their eligibility gates rather than forcing five genes.
Gene and lipid counts and both 5A layout counts are data-driven; historical
34-gene/9-marker assertions and labels no longer constrain new fitted inputs.
Current defaults now select the approved expanded-marker parents/output;
explicit historical parents remain supported.

The new full result is `results/current/06_western_diet_and_gene_lipid_circuitry/cf453_rewiring/`.
All eight bins still support five anchors: 40 selections, 35 distinct genes,
fixed female PP9/PC7 and male PP9/PC10 programmes. Four SD-selected and six
WD-selected arrows have direct three-way q<=0.05. There are 79,030 selected-family
correlation tests, none BH-significant. Class Delta-E ranges -27.13 to +72.96
percentage points; all 120 conditional 95% ranges include zero and two cells
meet the descriptive directional marker. Class-valid draws remain 993/999 for
female and 991/999 for male contexts.

Full omission/bootstrap gates retain 169/138/242/216 eligible display edges
in female PP/PC and male PP/PC. Representative genes remain Fmo3, Cyp3a41a,
Col27a1 and Osbpl3, with six partners each; individual partner lists are compared
without assuming that unchanged representative names imply unchanged networks.
Independent full numerical replay passes 678 groups. Both 5A alternatives are
under `cf453_layouts/` in the version root, retaining all 140 fitted effects and
ten direct-q marks; independent layout/export checks pass 70 groups. All five
PDF panels were rendered and visually inspected, with vector/bounds/resolution
checks passing. The original panels and statistical artifacts remain intact.

`scripts/reports/compare_cf453_zonation_update.R` writes 15 old/new audit CSVs,
including RNA/FDR, anchor membership, class denominators and network examples.
Matched-programme class comparisons additionally use identical intersection
genes/pairs, separating coefficient changes from programme-reselection effects;
these extra comparisons are observed tables, without new significance tests.

### Historical two-marker layout geometry verification (4 November 2026)

Those original candidates were exported at6.8x9.5in (heatmap) and9x8in (paired dots),
each with a136-row source table. The gene ledger retains34 unique genes,
six selected in both diets and nine direct three-way q marks. The heatmap
uses a common symmetric colour domain +/-2.58409055449904. Dots use one
common asymmetric effect axis covering the complete raw range
[-2.58409055449904,1.30430984547253] with padding and a separate label gutter;
no per-facet numeric rescaling is used. Selection badges and gene order agree.
Both PDFs were rendered and individually inspected, with no off-page text,
vector-only SVGs and exact300dpiPNG dimensions. Independent source/geometry
checks pass70 check groups, recorded in `QA/` within the comparison folder.
Eight original analysis/panel/source/bundle files have retained SHA256 records.
Use `Rscript scripts/reports/cf453_figure6a_layouts.R` to regenerate only these
candidate layouts, followed by `scripts/reports/review_cf453_figure6a_layouts.py`
with the bundled Python runtime for rendering and optional `--package`.

### Persistence of the 40 anchor selections: audit of the manuscript text (12 December 2026)

The December manuscript says that "33 of 40 selections retained both the sex
bias and the zonal assignment of their sex polarisation on the opposite diet
(versus 67% for random zonated genes, exact binomial p = 0.04), and only 10 of
the 35 genes showed a direct diet × sex × zone interaction at BH q ≤ 0.05".

- **33 of 40 reproduces** from `source_data/Fig6A_anchor_gene_shifts.csv` with
  this rule: on the opposite diet, the selected sex's PP-minus-PC effect keeps
  its sign *and* stays larger in magnitude than the other sex's. Keeping the
  sign alone gives 36 of 40. 35 distinct genes, and 10 `supported` direct
  three-way tests, also reproduce.
- **The 67% baseline has no tracked code and does not reproduce under any
  definition tried.** Applying the same rule to every gene in a pool, from the
  `rna_results` of a fresh Workflow 14 `--models-only` fit (all four sex ×
  diet anchors pooled):

  | Pool | Genes | Retained |
  | --- | ---: | ---: |
  | Zonated in the selected sex (zone q ≤ 0.05) | 13,537 | 56.6% |
  | ... and \|t\| < 1 in the other sex | 2,472 | 64.1% |
  | Zonated in either sex | 19,746 | 45.8% |
  | Full anchor-eligible pool (all gates, before top-5) | 362 | 81.2% |

  The two-sided binomial p for 33/40 is 0.043 against 0.67, 0.013 against
  0.641 and 1.00 against 0.812. In particular, the top five per bin persist
  at the same rate as the whole eligible pool they were drawn from. The text
  should either name its baseline or use one of these.

The pooled rates count a gene once per sex × diet anchor. Reproduce them with
the `cfdr_anchors()` contrasts (`zone_<sex>_<diet>`, `sex_zone_<diet>`) from a
Workflow 14 model object.

Resolution (12 December 2026): the manuscript now drops the unsupported 67%
baseline and reports the split instead (all 20 selections made on standard
diet and 13 of 20 made on Western diet are retained). The eight-gene
"concordance 0.54/0.58 (Cyp2c38 0.62/0.64)" sentence, which had no code or
definition and did not reproduce, was removed. The counts are computed by
[`scripts/reports/cf453_anchor_persistence.R`](../../scripts/reports/cf453_anchor_persistence.R)
from the tracked Figure S20C source data (`Fig6A_anchor_gene_shifts.csv`) and published in
`results/current/06_western_diet_and_gene_lipid_circuitry/anchor_persistence/`
(`anchor_persistence_per_selection.csv`, `anchor_persistence_summary.csv`).

**Reprocessed hepatocytes (16 December 2026).** The tracked S20C, old 6L and old 6M results now come from the hepatocytes of
`scripts/reports/cf453_reprocessing.R` (workflow 00d plan). The counts above (33 of 40, 35 genes, 10 interaction genes) did
not change, and 35 of the 40 selections are the same. The programmes hold 8 female PC, 9 female PP, 10 male PC and 8 male PP
genes (39,515 pairs, 79,030 tests, none at q ≤ 0.05). One old 6M pair changed: *Osbpl3* with TG(15:0_16:1_18:2) replaces
BMP(18:1_20:3). Older counts in this plan refer to the original labels. The quality-control images, completion manifest
and bundle check of the November run were removed with the results they described; both independent QA tables were rerun.

**All eligible genes (added 16 December 2026).** Without the limit of five genes per group, 299 of 357 selections (84%,
312 genes, 178 on SD and 179 on WD) are retained. The table is `cf453_reprocessing/tables/anchors_all_eligible_rebuilt.csv`,
computed from the Workflow 14 and 15 models.

## Figures old 6L, old 6M, S19F and S19G (16 December 2026)

`scripts/reports/cf453_gene_lipid_stability.R` asks which sex- and zone-resolved gene-lipid associations are the same on both
diets and which differ. It keeps the gene sets, lipids and expression values of this workflow and checks its correlations
against the saved edge table.

**S19F, agreement.** For each sex and zone, the correlations on SD are correlated with those on WD over all gene-lipid pairs.
The null reassigns whole lipid profiles among the seven WD mice (4,999 draws).

| Sex and zone | Agreement | 95% by chance | p | q |
| --- | ---: | --- | ---: | ---: |
| Female pericentral | 0.16 | -0.13 to 0.14 | 0.014 | 0.038 |
| Female periportal | -0.02 | -0.13 to 0.14 | 0.60 | 0.60 |
| Male pericentral | 0.14 | -0.14 to 0.14 | 0.033 | 0.044 |
| Male periportal | 0.14 | -0.13 to 0.14 | 0.019 | 0.038 |
| Mean of the four | 0.10 | -0.07 to 0.07 | 0.0022 | |

The mean stays above chance with rank correlations, log2 CPM, without triglycerides and without any one mouse (p at most
0.021). The single blocks are less secure: without male cf453-21, neither male block is significant.

**Change.** No block changes between diets more than expected when the diet labels are reassigned (all 3,432 reassignments;
p = 0.16 to 0.64). With seven mice per group this does not show that nothing changes.

**Old 6M, links.** A tile gives |r| with a drawn triangle for the sign (up, positive). Stable: uncorrected p <= 0.05 on both diets in the same direction (71 links, 48 expected by chance, p = 0.073).
The excess is in males (pericentral 32 against 16, p = 0.060; periportal 25 against 9, p = 0.041); in females the number is no higher
than by chance (7 against 10, 7 against 12). Diet-sensitive: the saved examples of this workflow, rule unchanged. Both kinds are examples; no
single correlation passes BH q <= 0.05.

**S19G, FCG cohort.** With the sexes pooled, the Figure 3 network (93 matched links) and the Figure 5 genes (8,119 pairs with
FCG |r| >= 0.65) agree with the FCG cohort on both diets (p at most 0.0046). These associations largely reflect sex differences
that genes and lipids share. Within one sex, the 796 matched Figure 5 links are not reproduced on either diet (p = 0.46 and
0.098; 51% and 54% in the same direction).

**Order of the tests.** The comparison with the FCG cohort and the test of change were run first. The test of agreement was
added because the results pointed towards stability. Pooled partial correlations over all 28 mice gave no link at q <= 0.05.

**Old 6L** shows the same estimates as before in one block of four rows.

## Lipid class harmonisation (18 December 2026)

See the Workflow 14 plan. The independent QA replays pass (`qa_cf453_diet_impact.R` 170 check groups,
`qa_cf453_diet_rewiring.R` 678). `--exports-only` was not rerun: it needs a `QA/cli_replay` copy that the 16 December release
did not keep either, so `QA/independent_actual/independent_export_checks.csv` is still the 16 December file.
The class summary has 108 rows (27 classes x 4 contexts) instead of 120. Every class other than FA and CoQ has identical estimates.
FA (70 species) in old Figure 6L: female PC -3 (before -3), female PP -7 (-6), male PC +1 (-3), male PP -8 (-4); FAHFA alone was
-1, -8, +18 and -24. CoQ (3 species) is computed but not shown. All 108 bootstrap ranges include zero. LPI (3 species) is no
longer shown in old 6L. Edges, gains, losses, networks and old 6M are unchanged; two old 6M/5C edges now carry class FA instead of FAHFA.

## Re-run on the deduplicated lipidome (22 December 2026)

Workflows 14 to 16 and the old 6L, old 6M, S19F and S19G tables were re-run on the Workflow 49 CF453 lipids. The section "Figures old 6L, old 6M, S19F and
S19G" above gives the re-run values; the dated sections before it keep the numbers of their time. Genes, anchors and retention
(33 of 40) did not change.

| Quantity | Before | After |
| --- | --- | --- |
| Lipids, pairs, within-diet tests | 1,129; 39,515; 79,030 | 966; 33,810; 67,620 |
| Tests at BH q <= 0.05 | 0 | 0 |
| Class shifts whose 95% interval includes zero | 108 of 108 | 108 of 108 |
| S19F agreement, mean of the four | 0.11, p = 0.0022 | 0.10, p = 0.0022 |
| S19F q, female PC / female PP / male PC / male PP | 0.033 / 0.64 / 0.033 / 0.033 | 0.038 / 0.60 / 0.044 / 0.038 |
| old 6M stable links, all | 88, 56 by chance, p = 0.046 | 71, 48 by chance, p = 0.073 |
| S19G Figure 5 links within one sex, SD / WD | p = 0.49 / 0.076 | p = 0.46 / 0.098 |

The number of stable links over all four blocks is therefore no longer above chance at p <= 0.05.

## Figures 6F to 6I (1 January 2027)

`scripts/reports/cf453_gene_lipid_by_diet.R` repeats the Figure 5 analysis within the diet cohort, and
`scripts/reports/cf453_gene_lipid_by_diet_panels.R` draws it. They replaced old 6L and 6M. Tables and their columns:
[README](../../results/current/06_western_diet_and_gene_lipid_circuitry/cf453_gene_lipid_by_diet/README.md).

- **6F, genes.** One limma model of all 28 mice and both zones, with the diet as a term. Selected: |t of the sex x zone
  interaction| > 4.4 and |t| < 1 in the other sex, as in Figure 5A. 111 genes.
- **6G, lipid classes.** A lipid counts as associated on one diet when a selected gene reaches |r| >= 0.94 over the seven mice of
  its sex, the value with the p of |r| = 0.65 at n = 21 in Figure 5C. No class differs between the diets (q >= 0.92, 37 tests).
- **6H and 6I, networks.** Links with uncorrected p <= 0.05 on each diet and one sign. The same gene stands in both networks.
  Female pericentral genes have fewer such links than expected by chance (6 against 15.9).
- **Change of the drawn links.** Fisher's z on the 20 links drawn on both diets: smallest uncorrected p = 0.21.

The correlations rest on seven mice each, and single links should not be interpreted.

## Figures S19H to S19P (1 January 2027)

`scripts/reports/cf453_fcg_networks.R` computes and `scripts/reports/cf453_fcg_networks_panels.R` draws them. Tables:
[README](../../results/current/06_western_diet_and_gene_lipid_circuitry/cf453_fcg_networks/README.md).

- **S19H to S19J, zonation.** The model of Figure 6F on the 14 mice of one diet. The colored genes are the 111 of Figure 6F; nothing is
  selected again. All 111 keep the direction of their zonation on both diets. In the other sex, 18 on SD and 19 on WD lie outside |t| < 1.
- **S19K to S19M, the Figure 3C network.** Both sexes pooled, 14 mice per diet, |r| >= 0.765 (the p of |r| = 0.65 at n = 21). 3 of its 10
  lipids are measured, so 9 of 25 links can be tested: 7 are kept on SD and 6 on WD. Shuffling within each sex gives as many
  (p = 0.998 and 1.0), so the sex difference alone explains them.
- **S19N to S19P, the Figure 5D network.** Within sex and zone, 7 mice, |r| >= 0.65. 16 of 24 links can be tested: 2 are kept on SD and 1 on
  WD, as expected by chance (p = 0.24 and 0.53).
- **Change between diets.** Fisher's z on 9 and 22 pairs: smallest BH q 0.23 and 0.067. No diet effect on a link is shown.

The page stands at one scale, 0.737, set by its height (929 pt), so 7 pt type prints at 5.2 pt. `results/figure_panels/supp_figure_layout.csv`
holds the scale, the place of every panel and letter, and the page height; `assemble_supplementary_figures.py` reads it and stops when a
panel changes its page size. The panel script divides the line widths measured in print by the scale.
