# CF453 chronic Western diet cohort: per-mouse inputs

F1 hybrid mice (*M. m. castaneus* mothers × C57BL/6J fathers), standard or Western diet for 32 weeks,
from 6 to 38 weeks of age, n = 7 per sex and diet (28 mice).

**32 weeks is confirmed, and the animal protocol must not be read as contradicting it.** James,
25 December 2026: "CF453: 6 week old mice were given WD for 32 weeks, for sure". The schedule in
`CF453-Protokoll.xlsx` runs to a day 252, which is 36 weeks and would make the mice 43–44 weeks
old; that reading was briefly taken as the record on 25 December and it is wrong. The ages the
rest of the repository derives — 6 weeks at the start, 38 weeks at necropsy — follow from the
32 weeks here and are correct. The files here feed Workflow 19 `--cohort=cf453` (Figure 7B, 7C and S18B plots and
S25A) and the histology tiles of Figures 7D and S18C.

| File | Content |
| --- | --- |
| `Mouse_phenotypes.csv` | Per-mouse phenotype table (the `Mouse_phenotypes` sheet of the handoff workbook `Supplementary_file_1.xlsx`): composite pathology score, body weight, absolute liver weight (missing for one female WD mouse) and five of the seventeen histopathological scores. The five are the ones the figures use; they are a subset, so they do not add up to the composite. |
| `Histopathology_scores.csv` | All seventeen scored items per mouse and the composite, read from the pathologist's scoring sheet `Befund_Cleland_v0840_2023.xlsx` (Tanja Poth, CMCP, 2023). The composite is the row sum, and equals the `Sum of Score` row of that sheet for all 28 mice. `CMCP slide ID` carries the slide numbering (`v0840-02` … `v0840-164`) so the scores can be traced back to the sheet. The five columns shared with `Mouse_phenotypes.csv` agree cell for cell. |
| `Supplementary_file_1.csv` | The same table as exported earlier; kept because `scripts/figures/figure_s24.R` reads it. |
| `reprocessed/` | Nuclei behind Figure 6 and S25A since 16 December 2026, from `scripts/reports/cf453_reprocessing.R`: cell type per nucleus (`nuclei.csv.gz`, 345,861), zonation scores of the hepatocytes (`zonation_score_per_nucleus.csv.gz`, 272,037), marker detection, cluster names and removed clusters. |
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

Figure 7D uses the H&E row and Figure S18C the other two; `scripts/reports/figure_7d_histology_panel.R` lays both out. `scripts/reports/cf453_histology_tiles.py` cuts
the twelve tiles unchanged (`Figure6D_{Live,HE,SiriusRed}_{group}.png`) into
`results/current/06_western_diet_and_gene_lipid_circuitry/cf453_phenotype/histology/`.

**Deposit.** The histology of Figures 7D and S18C (H&E, Sirius Red and the whole-liver photographs) goes into the data deposit of
this paper. It has no accession yet. This repository
holds only the assembled panel and the tiles cut from it. According to the
[resume note of 25 December 2026](../../../docs/handoffs/2026-12-25_evening_resume.md), the original 40× slide scans are
still with the pathology core and have to be obtained from there; no other file here records where they are.

`histology/cf453_histopath_key.csv` (added 25 December 2026) is the original key from pathology slide number
(`cmcp_id`) to mouse (`cf453_id`), for Figures 7D and 7C. All 28 pairs equal the `CMCP slide ID` column of
`Histopathology_scores.csv`. Origin and SHA-256 are in `docs/provenance/source_data_import_20261225.csv`.
