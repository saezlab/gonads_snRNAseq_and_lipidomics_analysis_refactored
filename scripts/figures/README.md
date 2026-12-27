# Manuscript figure scripts

The scripts that render every main and supplementary figure panel of the manuscript,
and that carry several analyses which exist nowhere else in this repository. Copied
from the local copies as they stood on 2026-12-04, with four later changes:

- 2026-12-08: the dead `source()` path to the old local script folder was replaced.
  Each script now finds its own folder (`FCGL_FIGDIR` environment variable, else
  `--file=`, else `getwd()`) and sources `fcgl_theme.R` from there; a comment at each
  replacement records the old path.
- 2026-12-09: `figure_s1.R` and `figure_s7.R` drop their manual `logFC` negation and
  invert their sign assertions, following the contrast fix in `3c7a135`.
- 2026-12-23: `figure_1.R`, `figure_s1.R`, `figure_s2.R` and `figure_s3.R` read the
  FCG liver lipid matrix from
  `data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv` (1,069 features)
  instead of the superseded `data/metabolomics/Lipid_data_file_JPC_cleaned.csv`
  (1,254). The 22 December deduplication (Workflow 49) refitted every saved lipid
  result on the smaller matrix, so these four scripts were loading a superseded
  matrix and a current result table side by side and could not run. The two files
  have the same layout, so only the path changed; every hard-coded count in them was
  re-measured by running the code against the new matrix. A dated comment in each
  affected section records what changed and gives the superseded value. No shipped
  panel changes: `scripts/reports/saved_panels_lipids.R` and
  `scripts/reports/cohort_panels_*.R` are the canonical renderers and already read
  the canonical matrix. `figure_3.R` got the same treatment for the two counts that
  the deduplication moved.
- 2026-12-24: `figure_3.R` runs to the end again (its other ten references dated from
  before the deduplication), and `figure_6.R` no longer has to be started from the
  repository root. Every script here ran to the end that day except `figure_s12.R`,
  which stops at its own check: it draws a frozen network whose lipid LPC(18:0/0:0) was
  merged into another feature by the deduplication. The published Figures S12A and S12C
  come from [MOON_MANUSCRIPT](../../docs/workflow_plans/moon_factor1_manuscript_panels.md).
- 2026-12-25: `figure_s12.R` and `figure_s13.R` both draw Aurelien's frozen expanded fit
  on the 1,254-lipid MOFA model (138 edges / 94 nodes at four layers, 177 / 117 at six,
  with a signed route to all three PA species). That fit is no longer what the manuscript
  shows. Since 22 December 2026 Figures S12A and S12C and Table S17 come from the refit on
  the 1,069-lipid deduplicated panel, `results/causal_modelling/factor1_current/`: 16 edges
  and 16 nodes at both depths and two PA species, rendered through MOON_MANUSCRIPT. Both
  scripts are kept as the record of the superseded fit; neither is a current producer.
- 2026-12-24: the three hormone-replacement blocks of `figure_s8.R` (Data 3, Data 4 and
  the S8C-D panel) were retired. They were a second producer of Tables S10a and S10b,
  and the two stopped agreeing when the three vehicle-only contrasts moved to the
  22-mouse rule-B fit (`docs/corrections/2026-12-24_sham_vs_gdx_quoted_from_the_hormone_fit.md`).
  Data 3 and Data 4 still run the 38-mouse fit but write nothing: each now checks the
  canonical table instead and stops if the four hormone contrasts it can legitimately
  speak for have drifted, so the duplicate producer has become a test. `panel_ha()`
  stops with the reason if it is called. Tables S10a-b and Figures S5C-D come from
  `scripts/reports/cohort_panels_gdx.R` through Workflow 19. The script still runs to
  the end: Table S9 and the sheet assembly below are unaffected.

The data folders these scripts named by absolute path (`fcgl_paper/figure_source_data/`,
the cohort folders) were moved locally on 2026-12-12. The analysis files the scripts read are now tracked
in this repository, and the scripts resolve them through `fcgl_paths.R`; see "Inputs and runtime status" below.

`fcgl_theme.R` holds the shared ggplot theme; `figure_1.R` ... `figure_6.R` and
`figure_s1.R` ... `figure_s24.R` and `figure_s26.R` render the panels; `assemble/` lays the supplementary
panels out into sheets; `run_on_cluster.sh` submits the heavy scripts to LSF.

The file names and figure numbers here are those before 16 December 2026, when the
supplementary figures were combined from 24 to 19. The
[renumbering note](../../docs/handoffs/2026-12-16_supplement_renumbering.md) maps old to new.
The one exception is `figure_s26.R` (added 20 December as `figure_s25.R`), which draws the
CF453 annotation panels and writes `FigS26*.pdf`. Its S26A and S26B are the manuscript's
Figures S18D and S18E; its S26C and S26D are in no figure and are kept in
`results/figure_panels/_candidates/`.

## Why these matter beyond rendering

When the scripts were added, `results/current_panels.md` marked 26 panels "External handoff"
and 27 "Partial trace", meaning this repository could not reproduce them from its own code.
For most of those, the analysis is implemented here. Verified mappings:

| Analysis previously absent | Script | Panels / tables |
| --- | --- | --- |
| AR and ERα binding-site overlap (Li et al. 2012, E-MTAB-805) | `figure_s7.R` | Figure S7E, Table S7 |
| Liver-selective ERα knockout reanalysis (GSE36514, Matic et al. 2013) | `figure_s7.R` | Discussion statement; no panel |
| Human plasma lipidome comparison (Beyene et al. 2020) | `figure_1.R`, `figure_s3.R` | Figures 1I–1L, S3A |
| Knockdown off-target assessment | `figure_s15.R` | Figures S15C–S15D, Tables S19, S20 |
| MALDI-MS imaging zonation and sex bias | `figure_4.R`, `figure_s22.R` | Figures 4G–4J, S22A–S22B |
| Spatially sorted hepatocytes | `figure_s22.R`, `figure_s3.R`, `figure_s24.R` | Figures S22C–S22D, S3B |
| Cyp2c38 hetKO proteomics | `figure_3.R` | Figure 3I |
| Cyp2c38 hetKO body and liver weight | `figure_s16.R` | Figure S16B |
| XO versus XX lipidomics | `figure_s2.R` | Figure S2B |
| Chromosome assignment from Xist and Y-linked expression | `figure_s4.R` | Figure S4E |
| Cell-type composition by gonadal sex | `figure_s6.R` | Figure S6A |

Reproducibility spot-check (2026-12-07): the AR/ERα enrichment in `figure_s7.R`
recomputed from `figure_source_data/TableS7_AR_ERa_binding_overlap.csv` gives
1.2705-fold (AR) and 1.2253-fold (ERα) over 19,584 of 20,123 expressed genes matched to
GENCODE vM23, reproducing the 1.27- and 1.23-fold values reported in the Results.

## Inputs and runtime status

Each script sources `fcgl_paths.R` right after locating its own folder. It defines
`FCGL_REPO` (the repository root) and `fcgl_path()`, which takes an old path relative
to DO-0012 (with `fcgl_paper/misc/data/` written `fcgl_paper/`), looks it up in
`fcgl_ported_paths.csv` and returns the tracked repository copy. Origin paths and
SHA-256 of the imported files are in
`docs/provenance/offrepo_data_import_20261212.csv`. Spreadsheets were converted to
CSV: two roster sheets are read with `read.csv()`, and the Beyene 2020 and Surma 2021
workbooks through `fcgl_read_sheet()`, which gives the same data frames as `readxl`
on the original files. Tables the scripts write (S3a–c, S8, S10a–b, the S7D, S11,
S22C, P14, hormone-replacement and Figure 6 source tables) are written to their
tracked copies, except Tables S9 and S10b (see below).
`figure_s10.R` (enzyme panel) writes a copy of Table S15, and `figure_s14.R` (knockdown
efficiency) Table S20b. Table S3c has no other producer than `figure_s3.R`.
The TFN29 sorted-hepatocyte counts and the Ben-Moshe 2019 CPM table that
`figure_s22.R` reads for S22C are tracked in `data/RNA/sorted_hepatocytes/tfn29/` and
`data/external/ben_moshe_2019/` (released with Oskar's agreement, 12 December 2026).

Paths not in the map resolve to the local folders (`FCGL_ROOT`, default
`DO-0012/fcgl_paper/misc/data`; `FCGL_DO_ROOT`, default `DO-0012`). These remain local:

- the cohort Seurat and pseudobulk `.rds` objects (`fcg_sci/`, `gdx_sci/`, `p14_sci/`,
  `gdx_sci/hormone_arms/`), produced by Workflows 00B–00F;
- the panel output folders (`figure_panels/`, `supp_figures/.build/panels/`);
- the XO lipidomics `.zip` archives read by `figure_s2.R` (Table S5 is tracked);
- the figure-script copies of Tables S5, S9, S10b, S19 and S23, which are written locally
  because their tracked versions come from Workflows 19 and 07. S9 and S10b joined them on
  24 December 2026: `figure_s8.R` still wrote its older versions over the tracked ones
  (380 sham-sex lipids on the 1,207-lipid table, now 351 on 1,129).

They are not wired into `PIPELINE.md` and are not a turnkey entry point: the scripts
that load cohort `.rds` objects need those objects locally (set `FCGL_ROOT`). They are published for transparency of method and
because they are the only implementation of the analyses listed above.

Several load the 2.7 GB `pcppheps_score.rds` and run Seurat over 466,412 nuclei
(`figure_4.R`, `figure_s4.R`, `figure_s5.R`, `figure_s6.R`, `figure_s18.R`,
`figure_s19.R`); run those through `run_on_cluster.sh`, since a local run is
OOM-killed and the half-written panels then feed the assembler.

`.cluster_logs/` from the original folder is deliberately not included: LSF job logs
carrying internal hostnames, of no scientific value.
