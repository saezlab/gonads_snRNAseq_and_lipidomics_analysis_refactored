# CF453 chronic Western diet cohort: per-mouse inputs

F1 hybrid mice (*M. m. castaneus* mothers × C57BL/6J fathers), standard or Western diet for about
35 weeks, from about 7 to about 42–43 weeks of age, n = 7 per sex and diet (28 mice).

**The timeline, from the dates themselves (corrected 1 January 2027).** An earlier version of this
file asserted a 32-week diet from 6 to 38 weeks of age and dismissed the day-252 schedule in
`CF453-Protokoll.xlsx` as a misreading. That was the wrong way round: the recorded dates support the
schedule, and the 32/38-week figures are superseded. The dates are:

| | date | source |
| --- | --- | --- |
| Birth | 2022-08-29 (6 mice) and 2022-09-04 (22 mice) | the `Tiere` sheet of `CF453-Protokoll.xlsx`, and, independently, the CSB35 TV2-CF453 mouse-transfer list; the Design sheet records the range as "29.8. – 4.9." |
| Arrival | 2022-10-10 (day −14) | `Gewichte` sheets; the Design sheet gives "Ankunft: 2 Wochen vor Behandlungsbeginn" |
| Diet start | 2022-10-24 (day 0) | day −14 plus the two weeks of the Design sheet |
| Necropsy | 2023-06-28 and 2023-06-29 (day 247 and day 248) | `Necropsy-overview-table_20230706.xlsx`, "Sacrifice date" |

So the mice were **7.1 weeks old** (born 2022-09-04) or **8.0 weeks old** (born 2022-08-29) at the
start of the diet, were on it for **35.3–35.4 weeks**, and were **42.4 weeks** or **43.3 weeks** old
at necropsy. Round these as "about 7 weeks at diet start, about 35 weeks of diet, about 42–43 weeks
at necropsy". The protocol's weight calendar runs on to day 252 (week 36, 2023-07-03), which is the
planned end; necropsy came four or five days earlier. Two further details of the protocol agree with
the corrected reading and not with the old one: the `Tiere` sheet records the mice as 5 weeks old at
registration, and the Design sheet schedules the first serum bleed "im Alter von 6–8 Wochen".

**Knock-on for CSB343.** The pure C57BL/6J cohort CSB343 (Workflow 51, Figures S19A and S19B) is
38 weeks old, which is correct and is not affected by this correction. It was, however, ordered at
38 weeks in order to age-match CF453 as CF453's age was then understood. On the corrected dates the
two cohorts differ by about four to five weeks, so they are of similar age rather than exactly
matched. Workflow 51 and its plan, and the Workflow 51 results README, therefore describe CSB343 as
an independent cohort "of similar age"; this file is the place where the two ages are spelled out.
The 38-week figure for CSB343 itself is correct and unchanged.

The files here feed Workflow 19 `--cohort=cf453` (Figure S20A, 6B and S18B plots and
S18A) and the histology tiles of Figures 6C and S18C.

| File | Content |
| --- | --- |
| `Mouse_phenotypes.csv` | Per-mouse phenotype table (the `Mouse_phenotypes` sheet of the handoff workbook `Supplementary_file_1.xlsx`): composite pathology score, body weight, absolute liver weight (missing for one female WD mouse) and five of the seventeen histopathological scores. The five are the ones the figures use; they are a subset, so they do not add up to the composite. |
| `Histopathology_scores.csv` | All seventeen scored items per mouse and the composite, read from the pathologist's scoring sheet `Befund_Cleland_v0840_2023.xlsx` (Tanja Poth, CMCP, 2023). The composite is the row sum, and equals the `Sum of Score` row of that sheet for all 28 mice. `CMCP slide ID` carries the slide numbering (`v0840-02` … `v0840-164`) so the scores can be traced back to the sheet. The five columns shared with `Mouse_phenotypes.csv` agree cell for cell. |
| `Supplementary_file_1.csv` | The same table as exported earlier; kept because `scripts/figures/figure_s24.R` reads it. |
| `reprocessed/` | Nuclei behind Figure 6 and S18A since 16 December 2026, from `scripts/reports/cf453_reprocessing.R`: cell type per nucleus (`nuclei.csv.gz`, 345,861), zonation scores of the hepatocytes (`zonation_score_per_nucleus.csv.gz`, 272,037), marker detection, cluster names and removed clusters. |
| `mt_score_genes.csv` | The gene universe of the mitochondrial score: 28,857 Ensembl IDs. `scripts/reports/cf453_reprocessing.R` draws the score's expression-matched control genes from this pool, so the score is computed over the same gene set as the upstream preprocessing it inherits its QC thresholds from. See "The mitochondrial score gene pool" below for how the pool is defined. |
| `histology/cf453_histology_panel.png` | Representative liver per group (F-SD, F-WD, M-SD, M-WD): whole liver on 5 mm grid paper, H&E and Sirius Red, 600 dpi. Scale bars, 100 µm. Added 15 December 2026. |

## The mitochondrial score gene pool

`mt_score_genes.csv` holds the gene universe over which the mitochondrial gene score is computed. The score is a
nucleus filter: `scripts/reports/cf453_reprocessing.R` keeps the nuclei scoring at most 0, so the pool decides which
nuclei are analysed, and it is kept rather than rederived for that reason.

The pool is the gene set of the merged CF453 object built in the upstream preprocessing of this cohort (J. Lee,
step 01; that code is not in this repository). That object is assembled in two concatenations, each an inner join on
genes: first sequencing run 40064 with run 43035, then the result with the sorted-nuclei polyploidy object. The
polyploidy object carries fewer genes than the two sci-RNA-seq3 runs, so it is the second inner join that sets the
size of the pool — hence 28,857 genes rather than the full feature table. Mitochondrial genes are those whose BioMart
`chromosome_name` is `MT`; counts are normalised to 1e4 per nucleus and log1p-transformed, and scanpy's
`sc.tl.score_genes` then draws its expression-matched control genes from that same pool.

`cf453_reprocessing.R` reproduces that sampling: it restricts to the pool, takes the chrM genes within it (asserting
that 11 remain), bins the pool by mean expression into 24 bins and samples up to 50 control genes from each bin a
mitochondrial gene falls in.

Histopathology (H&E and Sirius Red) was scored by Tanja Poth (Center for Model System and Comparative
Pathology, Institute of Pathology, Heidelberg University Hospital), blind to group except for four designated
standard-diet controls that the scoring sheet names (cf453-1, cf453-2, cf453-15 and cf453-16), on a panel adapted from
Kleiner et al., *Hepatology* (2005) as modified by Liang et al., *PLOS ONE* (2014). Seventeen items are scored:
macrovesicular and microvesicular steatosis with their zonal location, hepatocellular hypertrophy, fibrosis,
lobular and portal inflammation, microgranulomas, large lipogranulomas, necrosis of cell groups, ballooning,
apoptotic hepatocytes, megamitochondria, oval cell proliferation, glycogenated nuclei and neoplasia (foci of
cellular alteration). The composite pathology score is the sum of all seventeen, as `Histopathology_scores.csv`
records; `Mouse_phenotypes.csv` carries only the five items the figures plot.

Figure 6C uses the H&E row and Figure S18C the other two; `scripts/reports/cf453_histology_panel.R` lays both out. `scripts/reports/cf453_histology_tiles.py` cuts
the twelve tiles unchanged (`Figure6C_{Live,HE,SiriusRed}_{group}.png`) into
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology/`.

**Deposit.** The histology of Figures 6C and S18C (H&E, Sirius Red and the whole-liver photographs) goes into the data deposit of
this paper. It has no accession yet. This repository
holds only the assembled panel and the tiles cut from it. The original 40× slide scans are
still with the pathology core and have to be obtained from there; no other file here records where they are.

`histology/cf453_histopath_key.csv` (added 25 December 2026) is the original key from pathology slide number
(`cmcp_id`) to mouse (`cf453_id`), for Figures 6C and 6B. All 28 pairs equal the `CMCP slide ID` column of
`Histopathology_scores.csv`. Origin and SHA-256 are in `docs/provenance/source_data_import_20261225.csv`.
