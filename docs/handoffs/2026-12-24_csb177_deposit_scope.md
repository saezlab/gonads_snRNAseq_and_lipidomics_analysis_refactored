# csb177: which mice are analysed, and which are deposited

Settled by James, 24 December 2026.

## The roster
`data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv` holds 44 mice in
eight arms. `pump_status` is `yes` for 38 and `no` for 6; there is no other failure field. All six
without a pump are male.

| Group | Roster | In Figure S8C-D | Without a pump |
|---|---|---|---|
| f_s_v | 6 | 6 | - |
| f_g_v | 5 | 5 | - |
| f_g_e | 6 | 6 | - |
| f_g_t | 6 | 6 | - |
| m_s_v | 6 | 4 | csb177_19, csb177_26 |
| m_g_v | 5 | 4 | csb177_35 |
| m_g_e | 4 | 3 | csb177_31 |
| m_g_t | 6 | 4 | csb177_29, csb177_37 |
| **Total** | **44** | **38** | **6** |

Lipidomics was acquired for all 44 (`data/lipidomics/gdx_hormone_csb177/gdx_hormone_csb177_samples.csv`,
44 injections, same per-arm counts). The 38 is an analysis set, not what was measured.

## Two rules, and why they differ (James, 24 December 2026)
Males housed in groups removed one another's osmotic pumps, so a missing pump marks a disturbed
animal as well as an undelivered hormone.
- **Hormone replacement (Figure S8C-D, Table S10): 38 mice.** A mouse in a hormone arm without a
  pump received no hormone, so it cannot report on hormone replacement.
- **Vehicle-only analyses (Figures 1C, 2D, 4B, S1C, S7A, S11B; Tables S2 and S11): all 22 vehicle
  mice**, csb177_19, csb177_26 and csb177_35 included. No hormone was intended for a vehicle mouse,
  so a missing pump changes nothing about it, and the comparison controls for the surgery.
  csb177_19, _26 and _35 are in the Figure 4B source data by name.

## Deposit: 41 mice
All 44 except the three hormone-arm mice that lost their pump: **csb177_29, csb177_31 and
csb177_37**. Those three are in no analysis in the paper.

E-MTAB-17108 currently holds the 22 vehicle mice (sham and gonadectomised). The deposit still to be
made therefore covers **19 hormone-treated mice**: the 22 hormone-arm animals minus those three.

## The Methods sentences (agreed by James, 24 December 2026; landed as a tracked suggestion)
> Males housed in groups removed one another's pumps, and six of the 21 males, but no female, were
> found without a pump at collection. All six were excluded from every comparison involving hormone
> supplementation, leaving 38 mice (Table S10). Comparisons of sham-operated with gonadectomized
> vehicle-treated mice retain them, since no hormone was intended for a vehicle animal and the
> comparison controls for the surgery.

The cohort is 21 males and 23 females. No female lost a pump. The six males are two m_s_v, one
m_g_v, one m_g_e and two m_g_t: three vehicle and three hormone, which is why the rule splits.

## Where the two rules meet in one panel (24 December 2026)

Three places quoted a sham-versus-GDX statistic from the 38-mouse fit, because
every contrast in the panel came from one model: Figure S10A (*Pnpla3*), the
`sham_sex` row of Table S10a, and `zon_m_gdx` in Figure 5G. James: "fix it
please". They now come from a rule-B fit of all 22 vehicle mice, and so do the
other vehicle-only contrasts beside them (`f_gdx_vs_sham`, `zon_f_gdx`, and the
same three rows of Table S10b and Figure S8D). The hormone contrasts are
unchanged, to the byte.

Figures 5G and S8C-D therefore draw rows from two fits. Each row's restoration
rho is measured against the sham sex axis of **its own** fit, so no correlation
crosses the two models; `fit` and `n_mice` on every row say which. See
`docs/corrections/2026-12-24_sham_vs_gdx_quoted_from_the_hormone_fit.md` for the
old and new values.

## The manuscript
Both rules and the reason are stated in the Methods and nowhere else in the paper (James, 24
December 2026: "that kind of detail can easily be in the Methods and nowhere else"). Legends,
Results and Table S30 carry only the n; Table S30's exclusion cells point to the Methods.
