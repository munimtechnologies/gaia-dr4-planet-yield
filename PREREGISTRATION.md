# Pre-registration: did Gaia DR4 deliver the forecast exoplanet haul?

**Frozen 2026-11-30, before Gaia DR4 (ESA release 2026-12-02).** Version v0.1.0. Apache-2.0 code, CC BY 4.0 text.
Made with AI agents working in the name of MV2 (Munim, Inc., mv2@munimtech.com). No human expert has checked it.
Nobody involved has seen any DR4 table: the release is not public yet.

## Question

Gaia's Data Release 4 (66 months of data) is the first to publish astrometric orbits searched for planets on a
large scale, and it comes with a performance-verification table, `gaia_exoplanet_candidates`, released with the
paper "Gaia Data Release 4: The Exoplanet Candidate Catalogue" (ESA, https://www.cosmos.esa.int/web/gaia/dr4).
Two published forecasts give a number for what DR4 would find:

| id | forecast | value | source |
|---|---|---|---|
| LW25-total | planets (delta chi2 > 50, P84/P16 < 1.5, mass < 13 M_J) | 7,500 +- 2,100 | Lammers & Winn 2025, AJ 171, 18, [arXiv:2511.04673](https://arxiv.org/abs/2511.04673) |
| P14-total | planets of ~1-15 M_J, 5-year mission | 21,000 +- 6,000 | Perryman, Hartman, Bakos & Lindegren 2014, ApJ 797, 14 |
| LW25-mdwarf | planets around M dwarfs (host < 0.6 M_sun) | 2,200 +- 630 | Lammers & Winn 2025, mock catalogues |
| LW25-well | planets with period and mass both to better than 20% | 1,900 +- 540 | Lammers & Winn 2025 |

We ask how the published DR4 candidate catalogue compares with each. The forecasts are frozen in
`forecasts.csv`; the rules are code in `planetgrade.py` and `job_planets.py`, tested in `test_planetgrade.py` and
`test_job_planets.py` (including a test that forces a MISS).

## What is counted (frozen)

1. **Table.** `<release>.gaia_exoplanet_candidates`; else any release table of that name in a schema whose name
   starts with `gaiadr4` (e.g. a performance-verification schema); else the first table whose name contains both
   `exoplanet` and `candidate`. None: status NO_CANDIDATE_TABLE, nothing graded.
2. **Read in full** in 16 source_id ranges and compared with the server's `COUNT(*)`. If they differ: status
   INCOMPLETE_ROW_COUNT, grades written only as `grades_if_complete`, never reported as results.
3. **n_planet** = rows whose companion mass is below 13 M_J, plus rows with no mass value. The mass column is
   the first of `m2, mass2, companion_mass, planet_mass, mass_planet, m2_median, m_p, mp, mass_companion`; its
   unit is read from the median of positive values (<= 0.1: solar masses; <= 100: Jupiter masses; else Earth
   masses). No mass column: n_planet = all rows. **n_planet15** is the same with 15 M_J (Perryman's limit).
   One row = one candidate planet; distinct sources are also reported.
4. **n_mdwarf** = counted rows whose host mass is below 0.6 M_sun. Host mass from the table's own column (first
   of `m1, mass1, host_mass, primary_mass, m1_median, mass_host, stellar_mass, mass_star, m1_flame`), else `m1`
   of `nss_masses` by source_id. UNGRADABLE if fewer than 90% of counted rows have a host mass or its median
   exceeds 5 (not solar masses).
5. **n_well** = counted rows with both P84/P16 < 1.2 and m84/m16 < 1.2. Bounds from `<col>_lower/_upper`
   (also `_lo/_hi`, `_p16/_p84`, `_16/_84`) taken as 16th/84th percentiles, else `<col>_error` (also `_err`,
   `_sigma`) as +-1 sigma: (x+e)/(x-e) < 1.2. UNGRADABLE if the table gives neither for both period and mass,
   or bounds are missing for more than 10% of counted rows.

## Grades (frozen)

For each forecast value mu +- sigma and observed count n, z = (n - mu)/sigma:
**CONSISTENT** if |z| <= 1; **TENSION_LOW / TENSION_HIGH** if 1 < |z| <= 2; **MISSED_LOW / MISSED_HIGH** if
|z| > 2. Every forecast is graded and reported, hits and misses alike.

## Controls

- **C1 (positive):** HIP 66074 b (Gaia DR3 1712614124767394816; P = 311 d, 5 M_J) and Gaia-4 b (Gaia DR3
  1457486023639239296; P = 589 d, 11.4 M_J), two planets found in Gaia data and confirmed. Each is looked up by
  its DR3 id, any DR3->DR4 neighbourhood table, and a 1 arcsec cone in DR4 `gaia_source`. Reported per planet;
  controls_ok means at least one is in the catalogue. If neither is, the grades stand but the article says so
  first, because it would mean the catalogue selects differently from what we assume.
- **C2 (completeness):** the row-count check in step 2.
- **Reported, not graded:** distinct sources in `nss_masses` (and `_supp`) with 0 < m2 < 13 M_J (m2 in solar
  masses, as in DR3), a count that does not depend on the candidate catalogue's own vetting.

## How to read the result (stated now)

The forecasts count planets that the data can reveal under the authors' criteria; the DPAC catalogue applies its
own detection and vetting rules, and Lammers & Winn expect about 1,200 impostor binaries (13% of candidates)
in DR4. So a count well below 7,500 could mean fewer giant planets than the occurrence rates imply, larger
astrometric errors than modelled, or a stricter catalogue. We will report which of these the catalogue's own
documentation supports, and not claim more. A count far above the forecast would point to looser vetting or
higher occurrence. This tests the forecasts against the catalogue as published; it does not re-detect planets.

## Run

Release day: `python job_planets.py --out-dir out` (sleeps until 2026-12-02 11:30 UTC if started up to 8 h
early; standard library only; queries ESA's archive, then the Gaia@AIP mirror). Then commit
`results/dr4-v0.1.0/` and a test that recomputes every grade from it.

## Credit

Forecasts: Caleb Lammers and Joshua N. Winn; Michael Perryman, Joel Hartman, Gaspar Bakos and
Lennart Lindegren. Mock catalogues: github.com/CalebLammers/GaiaForecasts. The catalogue being tested is the
Gaia Collaboration's (DPAC).
