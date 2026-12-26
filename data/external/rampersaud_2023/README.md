# Rampersaud et al. 2023 sex-biased mouse liver DNase-hypersensitive sites

Minimal public-data slice for Workflow 46 (revision control Task 11).

`elife91367_supp1A_dhs_reference_slice.csv.gz` (3.1 MB): the 34 columns of the eLife 91367 Supplementary File 1A
reference set of 70211 mouse liver DHS that Workflow 46 reads, plus the three
derived flags the workflow computes (whether the DHS lifts to mm10 and whether it
lands at one of our male-biased, female-biased or sex-polarised zonation genes).

Coordinates are mm9 (NCBI37), exactly as published.

Source: Rampersaud A, Connerney J, Waxman DJ. eLife 2023;12:RP91367,
Supplementary File 1 (sheet '1A_70,211 Reference set DHS').
sha256 of the source workbook is in results/revision_controls/task11_waxman_dhs/input_inventory.csv.

The GSE130912 B6/CAST merged peak files used for the strain check are NOT copied
here: they are public GEO supplementary files and the workflow reads only their
coordinates; `strain_b6_cast.csv` in the results directory carries every number
derived from them.
