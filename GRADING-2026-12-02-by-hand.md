# Gaia DR4 release day: what could be graded by hand (2026-12-02, 12:00-13:40 UTC)

> **Corrected the same day (14:40-15:10 UTC): see CORRECTION-2026-12-02-supplementary-tables.md.** This pass read
> only the main `nss_two_body_orbit` and `nss_multiple_orbits` tables. DR4's supplementary "bright source" tables
> hold an orbit for upsilon Andromedae at planet d's period (**ups And d: FGS_REFUTED**, R = 0.38, not
> NO_DR4_ORBIT as written below), a second HD 202206 row that makes its refutation hold under the strict rule, and a
> seventh Xiao et al. host (pi Men b, CONSISTENT). The HIP 5763 result below is unchanged. The text below is kept as
> written at 13:40 UTC; the grade table `results/dr4-by-hand-2026-12-02/grades.csv` and its test are the corrected record.

Status of the pre-registered tests in this repository on the day Gaia DR4 opened. The release-day jobs
(gaia-dr4-planets-v1 and siblings) were still queued; the ESA archive rate-limited every query (HTTP 429);
the frozen by-hand fallback was run on the Gaia@ARI mirror instead. Raw rows, grades and a test that
re-derives every number are in `results/dr4-by-hand-2026-12-02/`. The job output, when it comes, supersedes
this where the two differ. Everything below is "by hand, same frozen rules" unless marked otherwise.

## Do O et al. 2026 outer giants (AMENDMENT-2026-11-30-doo26-outer-giants.md)

**H2, HIP 5763 (the sharpest candidate): CONSISTENT.** Gaia DR4 gives HIP 5763 an astrometric orbit
(`nss_multiple_orbits`, OrbitalAlternativeAcceleration): P = 968.9 +- 7.0 d, e = 0.767 +- 0.063,
i = 35.8 +- 9.0 deg, a0 = 0.5456 +- 0.05 mas, parallax 31.102 mas, significance 7.6, 268 good transits. It is
not the known 30.0-day planet b. The dark-companion mass at Do O's host mass (0.75 Msun) is **7.97 M_J**
(7.75 at 0.72 Msun) at 1.75 au, against the prediction 7.0 (+1.6/-1.3) M_J at 2.5 (+3.2/-0.7) au: z = 0.57.
The separation sits just below their 68% range (1.8-5.7 au). The RUWE-only upper limit of 29.2 M_J
(Wallace et al. 2024, arXiv:2411.06705, Table 1) is 3.7 times too high.

**Not pre-registered, and it matters: the radial velocities.** The DR4 orbit implies K of about 180 m/s
(7.97 M_J, i 35.8, e 0.767, P 2.65 yr, Mtot 0.76 Msun) with periastron 368 d after Gaia's reference epoch, i.e.
about July 2018 if the epoch is J2017.5. Do O et al. (section III.2.1) summarise the discovery data of planet b
as 19 CHIRON velocities from 2017-11-20 to 2019-12-17 with 16.2 m/s post-fit residuals and no reported trend.
A ~360 m/s peak-to-peak passage inside that baseline does not sit with 16 m/s residuals unless the sampling
missed mid-2018. So: the DR4 alternative-model orbit is wrong in period, phase or size; or the companion is
lighter / more face-on than the dark-companion reading; or the RVs missed the passage. The frozen grade is
what it is (astrometric mass vs predicted mass); the CHIRON data re-fitted with the DR4 orbit fixed decide.

**H1 and H3: not gradable by hand.** They need the DR4 acceleration tables (not at ARI; ESA rate-limited)
and the control counts (ESA only). What the orbit tables alone say: none of the 29 candidates has a
`nss_two_body_orbit` row; two have `nss_multiple_orbits` rows: HIP 5763 (above; counts as flagged) and
HIP 109384 (P = 481.6 +- 5.3 d, within 10% of the known planet b at 499.48 d, so excluded by the frozen rule;
its fit also carries an acceleration of -0.029 +- 0.007 mas/yr^2 in declination, not pre-registered).

## Xiao et al. 2026 coplanarity (AMENDMENT-2026-11-30-xiao26-coplanarity.md)

Six of the 19 hosts have a DR4 astrometric orbit at the Xiao companion's period (frozen expectation: 4-7).
Every one agrees with Xiao's inclination and mass within 1.5 sigma (approximate sigma(dI) = DR4
inclination_error; the frozen Monte Carlo sigma comes with the job):

| Companion | P Xiao / DR4 (d) | dI Xiao / DR4 (deg) | z(dI) | mass Xiao / DR4 (M_J) | z(mass) |
|---|---|---|---|---|---|
| TOI-2537 c | 1886 / 1415.8 | 36 / 9.7 | -1.06 | 8.9 / 7.31 | -0.23 |
| TOI-1736 c* | 569.98 / 566.95 | 8 / 0.9 | -0.20 | 8.34 / 9.47 | 0.36 |
| Kepler-94 c | 815.76 / 804.2 | 19 / 22.4 | 0.19 | 9.5 / 10.62 | 0.47 |
| TOI-2295 c | 965.9 / 1018.1 | 16 / 6.6 | -0.29 | 5.39 / 4.85 | -0.29 |
| HD 50554 b | 1223.1 / 1278.4 | 21 / 8.6 | -1.49 | 4.88 / 3.87 | -1.12 |
| WASP-81 c* | 1296.7 / 1303.4 | 36 / 20.0 | -0.76 | 64 / 65.38 | 0.08 |
| pi Men b (added 14:55 UTC, `nss_two_body_orbit_supp`) | 2088.79 / 2171.9 | 32.8 / 26.7 | -1.60 | 11.39 / 10.84 | -0.50 |

\* Under the rules exactly as frozen these two are NO_THIELE_INNES (their closest-period DR4 row is an
`Orbital` row, which in DR4 carries Campbell elements only); graded here on the catalogue's semi_major_axis
and inclination. H2 (population): 0 of 5 (strict, pi Men b included) or 0 of 7 beyond 2 sigma, so XIAO_INCLINATIONS_HOLD either
way. H3 (Rayleigh 15.8 deg vs isotropic), by-hand grid approximation: ln B about 2.1 on the strict four
(INCONCLUSIVE, threshold ln 10 = 2.30) and about 3.2 on the first six (COPLANAR_FAVOURED); the job's Monte Carlo
sigmas decide. HD 73344 has only a 1.35-day OrbitalAlternativeAcceleration solution (OTHER_PERIOD); the other
11 hosts have no orbit in any of the four tables.

## Hubble FGS masses (AMENDMENT-2026-12-01-hst-fgs-masses.md)

- **ups And: corrected to FGS_REFUTED (d), see the correction note.** Original 13:40 UTC text: NO_DR4_ORBIT (c and d
  UNGRADED, OTHER_PERIOD). No `nss_two_body_orbit` row. The only DR4 solution [in the main tables] is an
  OrbitalAlternativeJerk with P = 1.894041 d, a0 = 0.381 mas, i = 72.6 deg, significance 5.2. Taken at face value it
  would be a 0.23 Msun companion on a 1.9-day orbit (about 30 km/s in radial velocity), which three decades of radial
  velocities exclude; for this G = 3.97 star it is not a companion. [Corrected: `nss_two_body_orbit_supp` holds an
  Orbital solution at 1247 +- 87 d, a0 = 0.533 +- 0.066 mas, i = 100.4 +- 7.9 deg: R = 0.38, **ups And d FGS_REFUTED**,
  DR4 mass about 4 M_J against the FGS 10.25. c: still no orbit near 240.9 d.]
- **HD 202206 B: FGS_REFUTED** (corrected: also under the strict rule, on the `nss_multiple_orbits`
  OrbitalAlternativeJerk row, R = 0.266; the AstroSpectroSB1 row, P = 253.9 +- 1.6 d, a0 = 0.310 +- 0.038 mas,
  i = 121.3 +- 7.0 deg (folded 58.7 deg), K1 = 0.571 km/s, gives R = 0.310 / 1.399 = 0.22). DR4 mass 20-24 M_J, not 93.6.
  HD 202206 c: no DR4 orbit. Mutual inclination: UNGRADED.
- **HD 128311: NO_DR4_ORBIT** (all four tables).

Frozen expectations (playbook, 2026-12-01) scored: Xiao 4-7 orbits (hit, 7 after the correction); Xiao H2 HOLD (hit);
Xiao H3 INCONCLUSIVE (strict hit, borderline); Do O supports HIP 5763 at about 7 M_J (hit);
HD 202206 REFUTED (hit); ups And d "lean REFUTED" (hit after the correction; "neither" at 13:40 UTC).

## Feng et al. 2022 masses: not done by hand (no Hipparcos cross-match table at ARI).

Made with AI agents working in MV2's name (Munim, Inc.); no human expert has checked it yet.
