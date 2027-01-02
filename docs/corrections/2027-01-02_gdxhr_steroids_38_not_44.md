# GDXHR plasma steroid results were computed on 44 animals, not the cohort's 38

**Found** 2 January 2027, by James, while the plasma steroids were being folded into the
paper: *"for the steroids, exclude any mice that lost their pump ... it should be the same
mice excluded from the GDXHR analysis already."*

**Status** fixed, in the same branch as this note. Nothing had reached the manuscript, the
reviewer responses or the cover letter: the affected numbers lived only in working reports
in scratch space. No published figure, table or sentence has to change.

## What was wrong

Every plasma steroid summary of the CSB177 gonadectomy / hormone-replacement cohort —
arm medians, pump fold changes, dose-response slopes — was computed on **all 44 assayed
animals**. The cohort the rest of the paper analyses is **38**: six mice lost their pump and
are excluded by `pump_status` in
`data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv`
(csb177_19, _26, _29, _31, _35 and _37, all male). Including them mixes animals that never
received their intended hormone into the arms whose hormone levels were being summarised.

Two of the six make the error visible in the data itself. csb177_29 and csb177_37 are in the
male testosterone arm and their plasma testosterone sat at castrated-vehicle level
(9.2e-05 and 3.6e-05 area ratio against a vehicle median of 4.3e-05). One does not:
csb177_31 still carried high estradiol (1.3e-04), so a lost pump did not always mean lost
exposure, and the flag must not be described as "no delivery".

## What the numbers are now

| quantity | on 44 | corrected |
| --- | --- | --- |
| male testosterone pump vs castrated vehicle | 6.2x | **19.5x** (complete-case median, 38); 13.6x [2.4, 75.6] by the censored fit |
| male estradiol pump vs castrated vehicle | 11.7x | **12.0x** (complete-case median, 38); 10.6x [3.2, 35.5] censored, n = 3 |
| male sham vs castrated vehicle, testosterone | 9.3-fold fall | **30.1-fold fall [8.1, 112]**, rule B, censored fit |
| female sham vs ovariectomised vehicle, estradiol | 1.7-fold fall | **1.71-fold fall [0.62, 4.72]**, unchanged |
| testosterone pump "restores ~67% of intact sham" | — | **wrong**: the pump leaves testosterone well below intact sham |

Two further errors were found and fixed at the same time, both in the same working reports.

**A four-animal median was quoted as a fold change.** The complete-case male sham /
castrated-vehicle testosterone ratio on the 38 is 137.9x, from four animals spanning
1.77e-04 to 1.88e-02 — a hundredfold range. That number must never be quoted bare. The
censored geometric-mean estimate, 30.1-fold with an interval, replaces it.

**Non-detects were dropped complete-case.** 11 of 44 estradiol and 5 of 44 testosterone
values are `n.d.`, and they fall on the two arms that make the ovariectomy contrast (2 of 6
sham and 2 of 5 ovariectomised females). Dropping them analyses each arm among the animals
in which the analyte happened to clear the limit. Workflow 59 now fits a Tobit model with
per-animal detection limits instead. The female contrast turns out to be unchanged by this
(1.70 to 1.71), which is worth knowing; the male one was not a median at all.

## How it is prevented from recurring

- `gs_assert_exclusion()` in `scripts/workflows/59_gdxhr_steroid_response.R` **enforces** the
  excluded set and both rules' arm sizes, and stops if either moves. The exclusion reads the
  recorded `pump_status` and never a hormone value.
- The workflow follows the repository's existing two rules rather than inventing a third:
  **rule A**, the 38 pump-retaining mice, for the four replacement contrasts; **rule B**, all
  22 vehicle mice, for sham-versus-gonadectomy and sham male versus sham female. Both are
  defined in `gdx_hormone_fit()` (`scripts/reports/cohort_panels_gdx.R`). Every output row
  carries `rule` and `n_mice`.
- `tests/test_plasma_steroids.R` asserts the excluded set, both rules' arm sizes, and that
  permuting every hormone value leaves the membership of both rules untouched.
- `--all-animals` reproduces the 44-animal numbers on demand, so the superseded values can
  be regenerated rather than half-remembered.

## Open

- The GDXHR run has no external calibration, so all its values are area ratios. Re-quantifying
  against standards would change no conclusion but would make the table usable in absolute
  units. Not requested.
- The GDXHR DHT channel is flat across all eight arms, including the testosterone-pump arms
  that carry a 13.6-fold rise in testosterone. It is almost certainly a non-specific peak.
  Query the facility, or drop it?
- Hydroxyprogesterone is empty in all six workbooks. Was it ever measured?
- The plasma steroids are not part of any MetaboLights submission so far. Deposit, and where?
