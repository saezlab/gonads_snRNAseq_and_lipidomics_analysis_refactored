# XO and XX female liver lipidomics (curated MS-DIAL tables)

Input of Workflow 19 `--cohort=xo` (Figure S2B, Table S5) and of the XO row of Table S30.

The facility delivery is under `raw/`; the analysis-ready tables built from it,
`xx_vs_xo_20260619_lipids.csv` and the per-mode tables, sample key and Workflow 49 feature
ledger beside it, are in this folder.

The two MS-DIAL deliveries `20260619_Lipidomics_YS_XXvsXO_{neg,pos}.zip` (48.5 and 54.2 MB) are mostly
elution-pattern TIFF images. The analysis reads only the curated TIC table (primary fit) and the curated
BMIS table (sensitivity fit) of each archive, so only those four members are tracked here, byte for byte,
under `raw/<mode>/` and their path inside the archive:

| File | Archive SHA-256 |
|---|---|
| `raw/neg/Normalized_{TIC,BMIS}/Normalized-*_curated.txt` | `bb7fe443…2eec` |
| `raw/pos/Normalized_{TIC,BMIS}/Normalized-*_curated.txt` | `c1c3ae19…eab2` |

Full hashes of the archives and of each file are in `docs/provenance/offrepo_data_import_20261212.csv`.
Rebuilding from these files reproduces Table S5 and the Figure S2B panel byte for byte (checked 2026-12-13).
The first header row of each table holds the sample class (14 XO, 10 XX, 9 QC).

    Rscript scripts/workflows/19_manuscript_cohort_panels.R --cohort=xo --output=FRESH_DIRECTORY

An original archive can still be given with `--xo-neg=PATH.zip --xo-pos=PATH.zip`.

`raw/<mode>/RawData/RawData_curated.txt` (added 25 December 2026) holds the curated MS-DIAL peak areas before
normalisation. No script reads them; they are the measurements the two normalised tables were computed from. Origin
and SHA-256 are in `docs/provenance/source_data_import_20261225.csv`.
