# Sham-versus-GDX statistics were quoted from the 38-mouse hormone fit

Found 24 December 2026. Fixed in this branch.

## What was wrong, and since when

Six of the 21 csb177 males were found without an osmotic pump at collection:
their cage-mates had pulled them out. Three were vehicle animals (csb177_19,
csb177_26, csb177_35) and three were hormone animals (csb177_29, csb177_31,
csb177_37).

James settled the policy on 24 December 2026
(`docs/handoffs/2026-12-24_csb177_deposit_scope.md`):

- **Rule A**, comparisons involving hormone supplementation: the six are
  excluded, leaving 38 mice.
- **Rule B**, sham versus gonadectomised vehicle comparisons: no mouse is
  excluded, because no hormone was ever intended for a vehicle animal and the
  comparison controls for the surgery. That is 22 mice, 6 sham and 5 GDX per sex.

The code applied both rules correctly wherever a comparison stood alone. It did
not where a sham-versus-GDX contrast shared a panel or a table with hormone
contrasts: there the whole panel came from one model, and that model was the
38-mouse one. Three published statistics were therefore rule-A numbers answering
a rule-B question. They have been so since each panel was built: Table S10a and
Figure S8C–D since 1 December 2026, Figure 5G since 17 December 2026, Figure
S10A since 20 December 2026.

## How it was found

James read the audit of the csb177 deposit scope and asked for it to be fixed
(24 December 2026), having been told that the Figure S10A and Figure 5G
sham-versus-GDX statistics came from the hormone fit.

## What was affected

| Statistic | Was (rule A, 38 mice) | Now (rule B, 22 mice) |
|---|---|---|
| Figure S10A, *Pnpla3*, male GDX vs sham | t = 2.138, p = 0.0399 (4 vs 4) | t = 3.400, p = 0.00264 (6 vs 5) |
| Table S10a, `sham_sex`, *Pnpla3* | t = −2.209, p = 0.0342 (4 vs 6) | t = −2.762, p = 0.0115 (6 vs 6) |
| Figure 5G, `zon_m_gdx` | ρ = −0.841, 1.8% towards male | ρ = −0.871, 4.0% towards male |
| Figure 5G, `zon_f_gdx` | ρ = +0.446, 73.7% | ρ = +0.409, 72.7% |
| Figure S8C, male GDX vs sham | ρ = −0.842, 2.1% | ρ = −0.863, 2.4% |
| Figure S8C, female GDX vs sham | ρ = +0.517, 79.3% | ρ = +0.353, 71.6% |
| Figure S8D, male GDX vs sham | ρ = −0.755, 2.1% | ρ = −0.759, 7.6% |
| Figure S8D, female GDX vs sham | ρ = +0.205, 82.6% | ρ = +0.313, 85.0% |

Every direction and every significance call is unchanged; the rule-B *Pnpla3*
numbers are stronger, not weaker. Three whole contrasts of Tables S10a and S10b
(`m_gdx_vs_sham`, `f_gdx_vs_sham`, `sham_sex`) are refitted, so every gene and
lipid row of those three changes.

**Not affected.** Every hormone contrast is byte-identical to the previous run:
`m_testo_vs_veh`, `m_e2_vs_veh`, `f_testo_vs_veh`, `f_e2_vs_veh` in Tables S10a
and S10b, the four hormone rows of Figures S8C–D and 5G, Figure 5H, Figure S8E,
`zonation_amplitude.csv`, `fig5_zonation_replication.csv` and the Factor 1 and
TF-activity tables. Figures 1C, 2D, 4B, S1C, S7A, S10B, S11B and Tables S2 and
S11 were already rule B and are untouched.

## What was done

- `scripts/reports/cohort_panels_gdx.R` fits the three vehicle-only contrasts of
  Tables S10a–b on 22 mice and the four hormone contrasts on 38. Every row of
  both tables and both panel source tables now carries `fit` (`vehicle_22` or
  `hormone_38`) and `n_mice`.
- The gene rule-B fit reads the tracked `gdx_cell_types` transport
  (`gdx_sci/gdx_pseudobulks.rds`), because the three pumpless vehicle males are
  absent from the eight-group object. That is the fit every other vehicle-only
  GDX number in the paper already rests on.
- `scripts/workflows/33_gdx_hormone_zonation.R` fits a second, rule-B zonation
  model on a new tracked transport, `gdx_zonation` (22 vehicle mice, 44 paired
  zone profiles), and takes `zon_m_gdx` and `zon_f_gdx` from it.
- `scripts/reports/pnpla3_candidate_panels.R` draws the two gonadectomy pairs of
  Figure S10A from the 22 vehicle mice (6 sham, 5 GDX) and reads its p values
  from the rule-B rows of Table S10a.

**Each row's restoration ρ is measured against the sham sex axis of its own
fit**, so no correlation crosses the two models. The cost is that Figures 5G and
S8C–D now draw rows from two fits, over different gene sets (99 vs 57 zonation
genes; 654 vs 902 hepatocyte genes; 314 vs 351 lipids) and, for the genes, two
alignments of the same cohort. The alternative — one fit per panel — is what was
wrong in the first place. The panel titles and the `fit` column say which row is
which, and the Methods sentences already agreed for rules A and B cover it.

## How the fix was checked

`verify_repository_organization.py`, `python3 -m unittest discover -s tests`,
`build_workflow_documentation.py` (plain and `--check`) and
`audit_github_readiness.py --strict --skip-history` all pass.
`33_gdx_hormone_zonation.R --validate-only` passes against the updated
`HZ_REGRESSION`, which now also pins the vehicle fit's 12,883 genes, 22 mice and
99 sex-biased zonation genes.

## Outside the repository

The manuscript and the reviewer-response Doc still quote the old values. They are
listed with their replacements in the handover for this fix; they are not edited
here.
