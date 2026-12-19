# 17 December 2026 — C22:0 ceramide chain specificity (since 4aea0fd)

For Aurélien, before the next push. One commit on `james/first-submission-style`,
on top of `4aea0fd`. Nothing was pushed from here.

## Why

The CSB335 lipid-treatment result (only Cer(d18:1/22:0) of six applied lipids
remodels the hepatocyte transcriptome and lipidome) sat in the supplement as an
isolated in vitro observation. James asked to emphasise it. These analyses supply
the missing premise and the controls, from saved tables only — no model was
refitted and no existing result changed.

## New analysis

`scripts/reports/c22_ceramide_chain_specificity.R`, registered as evidence of
Workflow 07 and documented in its plan under "Chain specificity of the C22:0
response". Outputs:

| Panel | Claim |
|---|---|
| Figure 3L (new main panel) | Over the 148 chain-resolved sphingolipids of the FCG lipidome, C22 is the only N-acyl length with a positive median gonadal t (+4.56, n = 24); every other length with n ≥ 3 is female-biased. C22 is also the only applied chain that changed transcription (1,726 genes). |
| Figure S14C | The same C22 peak in CF453, an independent cohort, on both diets. Cer(18:1;O2/22:0): standard diet t = 8.54 (q = 7.2e-08), Western diet t = 5.83 (q = 2.4e-05). |
| Figure S14D | Delivery does not explain the specificity: C18:0 ceramide reached 39.8-fold over vehicle and changed nothing, against 23.8-fold and 1,726 genes for C22:0. |
| Figure S14E | Hallmark GSEA of the C22:0 arm: MYC, E2F, G2M, mTORC1 and the unfolded protein response up; xenobiotic, bile-acid, coagulation, peroxisome and fatty-acid metabolism down. |

Tables are in
`results/current/03_gonadal_sex_biased_regulatory_circuitry/in_vitro_validation/chain_specificity/tables/`
(`manuscript_numbers.txt` holds every number quoted above).

Chain parsing follows `saved_panels_lipids.R::msp_lipid_chains`, the rule behind
Figure S11, and reproduces its 148 chain-resolved sphingolipids.

## What these data do NOT support

Recorded in the Workflow 07 plan so it is not overclaimed later:

- The C22:0 response does **not** masculinise the hepatocyte transcriptome.
  Against the FCG gonadal hepatocyte effect, Spearman ρ = +0.06 over 13,163
  matched genes but +0.02 (p = 0.7) over the 388 robustly sex-biased ones;
  male- and female-biased sets shift alike (median t −0.44 and −0.62, p = 0.73).
- It does not reproduce the in vivo Western-diet response (ρ −0.09 to +0.04).
- Lipidome masculinisation is weak, though the strongest of the six arms
  (ρ = +0.16, p = 4e-04).
- decoupleR ULM on the MSigDB GTRD collection was run and **rejected**: 194 of
  409 TFs pass BH, led by chromatin factors (HSD17B8, DIDO1, KAT5, SETD1A),
  which is GTRD's promoter-proximity bias rather than a result.

## Correction in the same commit

`docs/corrections/2026-12-17_c24_ceramide_arm_mislabelled.md`: the C24 arm
received Cer(d18:1/24:1(15Z)) but is labelled "C24:0 Cer" by
`cohort_panels_assay_transcripts.R` and `figure_s16.R`, and therefore by the
published Figure S14A. Label maps are fixed in both scripts; **the canonical
`FigureS14A.pdf` still shows the wrong label and must be regenerated at the next
Workflow 19 run**, with its `panel_manifest.csv` hash. The renderers were not
rerun here. No number is affected.

## Placement, still open

Panel letters are provisional. 3L assumes Figure 3 (the gene-lipid perturbation figure, A–K) gains a twelfth
panel; S14C–E extend the lipid-treatment supplementary figure, whose A is the
transcriptional response and whose B is the Cyp2c38 hetKO weight panel. James places them; the manuscript index and
`current_panels.md` must follow if he moves them.

## Validation run

- `Rscript scripts/reports/c22_ceramide_chain_specificity.R` — clean, panels and
  tables regenerated from the committed inputs.
- `python3 scripts/maintenance/verify_repository_organization.py` — passed
  (1,051 files hashed, 0 byte mismatches).
- `python3 scripts/maintenance/build_workflow_documentation.py` and
  `audit_github_readiness.py --strict` — passed (ready=True). Both were run in a
  **detached worktree at `4aea0fd`** with only these files added, because the
  shared checkout currently carries another session's in-progress GDX RNA-FISH
  work, and the builder hashes untracked files.

## Note on the working tree

This commit stages only the paths listed above. The checkout also holds
uncommitted GDX RNA-FISH and hormone-arm work from parallel sessions
(`scripts/core/gdx_rna_fish/`, `scripts/workflows/23_gdx_rna_fish_zonation.sh`,
`data/RNA_FISH/cyp2c38ko_csb327/`, `data/RNA/cell_type_counts/gdx_hormone_*`,
`scripts/maintenance/export_cell_type_counts.R`,
`docs/workflow_plans/23_gdx_rna_fish_zonation.md`). Those are deliberately not
part of this commit.
