# Grading, 3 December 2026: upsilon Andromedae c and d from Gaia DR4 epoch astrometry

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0. Written by AI agents working in
MV2's name; no human expert has checked it yet.

**Result: FGS_REFUTED for both planets.** Gaia DR4's own per-transit positions of upsilon Andromedae,
fitted with the radial-velocity ephemeris fixed, do not show the 0.62 mas photocentre orbit that the
2010 Hubble Fine Guidance Sensor solution (McArthur et al. 2010, ApJ 715, 1203) predicts for planet c,
and show an orbit for planet d 0.38 times the size the same solution predicts. Under rules frozen before
any DR4 data were public, both Hubble orbits are refuted. The 29.9-degree mutual inclination is
ungraded, because planet c is not detected.

## Rules (unchanged)

`AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md` (v0.9.0, frozen 1/2 December 2026, before the DR4
archive opened at 11:00 UTC on 2 December) and `AMENDMENT-2026-12-03-ups-and-epoch-datalink.md`
(v0.16.0: download through ESA DataLink and a stdlib re-implementation `upsand_ea.py`; rules unchanged).
In short: one along-scan abscissa per transit; five astrometric parameters plus two acceleration terms;
four Thiele-Innes constants per planet with P, e, T_p fixed (Harada et al. 2025 periods and
eccentricities, McArthur et al. 2010 periastron times); jitter added until reduced chi^2 = 1; 4,000
draws (seed 20261202) from the fitted covariance. Gates: at least 20 transits; fitted parallax within
3 mas of 74.19. Detection: delta chi^2 >= 30 for a planet's four constants. R = a0 / a0_FGS.
FGS_REFUTED if R(97.5%) < 0.60, or detected and R(2.5%) > 1.67. FGS_SUPPORTED if detected and
0.70 <= R(50%) <= 1.43. Otherwise INCONCLUSIVE. Mutual inclination only if both are detected.

What we expected before the job ran (recorded in MV2's working notes around 00:30 UTC on 3 December,
not in a committed file): d REFUTED about 85% (the DR4 catalogue orbit for d was already known);
c REFUTED 65%, INCONCLUSIVE 30%, SUPPORTED 5%.

## The run

Job `upsand-ea-v1`, sealed container, Python 3.12, 1 CPU, 2026-12-03 03:32-03:49 UTC. Tests passed
first (`python -m unittest -v test_upsand_ea`). Download: the DATAMODEL_GAIA and INDIVIDUAL DataLink
requests were closed by the server; the third, DATAMODEL_STANDARD, returned 143,586 bytes: 69 transits,
690 per-CCD rows. 176 per-CCD rows with `used_by_agis_al` false were dropped under the frozen rule; the
514 kept (all finite) were merged into 59 transits spanning 2015-01-01 to 2020-01-09 (10 transits had no CCD used). Files in
`results/upsand-ea-2026-12-03/`: the raw DataLink CSV exactly as served, the merged transit table, the
full results JSON and the job's stdout.

| Gate | Value | Pass |
|---|---|---|
| transits >= 20 | 59 | yes |
| parallax within 3 mas of 74.19 | 74.262 +- 0.080 mas | yes |

Jitter 0.231 mas added in quadrature (median per-transit error 0.153 mas); chi^2 = dof = 44.

## Grades

| Planet | delta chi^2 | detected | a0 (mas) | R point | R 2.5% / 50% / 97.5% | a0_FGS (mas) | grade |
|---|---|---|---|---|---|---|---|
| c (241 d) | 2.15 | no | 0.096 | 0.154 | 0.116 / 0.304 / 0.547 | 0.6235 | **FGS_REFUTED** (upper limit) |
| d (1281 d) | 50.32 | yes | 0.509 | 0.365 | 0.271 / 0.380 / 0.505 | 1.3944 | **FGS_REFUTED** |

Headline: **FGS_REFUTED** (both planets agree). Mutual inclination: **MUTUAL_UNGRADED** (c not detected).
The prediction for c fell in the 65% branch; for d in the 85% branch.

Planet d from the epoch fit: inclination 95.4 deg (draws 67.8-121.4, 95%), node 163.1 deg (mod 180),
3.73 Jupiter masses as a dark companion, 4.35 from m sin i / sin i. This independently reproduces
DR4's own catalogue orbit for the star (`nss_two_body_orbit_supp`: a0 0.533 +- 0.066 mas, i 100.4 +-
7.9 deg; graded 2 December in `CORRECTION-2026-12-02-supplementary-tables.md`), now with RV-fixed
period and phase.

## Reported only (never graded; all agree)

| Variant | c delta chi^2 | c R 97.5% | d delta chi^2 | d R 50% |
|---|---|---|---|---|
| EA (graded) | 2.15 | 0.547 | 50.3 | 0.380 |
| EA_noacc (no acceleration terms) | 2.52 | 0.547 | 58.3 | 0.405 |
| EA_curiel (Curiel et al. 2011 ephemeris) | 2.15 | 0.546 | 50.2 | 0.379 |
| EA_d_only | - | - | 58.4 | 0.400 |
| EA_per_ccd (514 single-CCD points) | 4.65 | 0.408 | 120.7 | 0.398 |

## By hand, after grading (post hoc, not part of the frozen test)

All are checked in `test_grading_upsand_ea_2026_12_03.py`.

1. **Thiele-Innes to a0 and i.** From the stored constants, u = (A^2+B^2+F^2+G^2)/2, v = AG - BF,
   a0 = sqrt(u + sqrt(u^2 - v^2)), cos i = v / a0^2. c: a0 0.0959 mas, i 30.9 deg; d: a0 0.5089 mas,
   i 95.4 deg. Same as the code.
2. **The Hubble predictions.** a0_FGS = plx * a_rel * m/(M+m), a_rel^3 = (M+m) P^2, plx 74.2501 mas,
   M 1.31 Msun, 1 M_J = 0.000954792 Msun: c 0.6235 mas (13.98 M_J, 241.201 d), d 1.3944 mas
   (10.25 M_J, 1281.4 d).
3. **Would Gaia have seen Hubble's planet c?** A photocentre orbit of a0 = 0.6235 mas at i = 7.87 deg
   has A^2+B^2+F^2+G^2 = a0^2 (1 + cos^2 i) = 0.770 mas^2. With the fit's Thiele-Innes errors (mean
   variance 0.00805 mas^2) that is a delta chi^2 of roughly 96 (ignoring correlations), against the
   detection line of 30 and the measured 2.15. The data could see it; it is not there.
4. **Upper limit on c.** The 97.5th percentile of the drawn c orbit sizes, 0.341 mas, is a planet of
   at most about **7.6 Jupiter masses** (dark companion, same constants), against Hubble's 13.98. With
   the radial-velocity minimum mass of 1.98 M_J this puts c's orbit at least 15 degrees from face-on;
   Hubble's was 7.9 +- 1.0. The draws are biased upward by noise for an undetected signal, so this
   limit is conservative.
5. **Both planets near their minimum masses.** The measured c orbit (0.096 mas) is what an edge-on c
   at its minimum mass would give (0.089 mas); the measured d orbit (0.509 mas) is 0.86 times the
   edge-on minimum-mass value (0.591 mas), within its errors.

## What this does and does not say

- It refutes the Hubble FGS inclinations and true masses of both c (7.9 deg, 13.98 M_J) and d
  (23.8 deg, 10.25 M_J). The 29.9-degree mutual inclination was computed from those two orbits and is
  no longer supported; DR4 does not yet give a replacement, because c is not detected.
- It does not say the Hubble data were wrong: the published solution is what is tested.
- Limits: Gaia's calibration at G ~ 4 is less complete than for fainter stars (DPAC, Sahlmann et al.
  2026, arXiv:2612.02820, sec. 5.2: unmodelled systematics lift the residuals below G ~ 6). The jitter
  term absorbs that on average but not any systematic that happens to share c's 241-day period. The
  ephemeris is fixed, not fitted. Host mass 1.31 Msun. Companions treated as dark.

## Credit

McArthur, Benedict, Barnes, Martioli, Korzennik, Nelan & Butler 2010 (the solution tested; the first
measured mutual inclination between two exoplanet orbits); Harada et al. 2025 and the radial-velocity
surveys of upsilon Andromedae; Curiel et al. 2011; Deitrick et al. 2015 (arXiv:1411.1059); Barnes et al.
2011 (arXiv:1011.2216); the DR4 epoch-astrometry descriptions in arXiv:2611.41873 and arXiv:2611.06915;
Sahlmann et al. 2026 (arXiv:2612.02820), DPAC and the Gaia Collaboration. This work has made use of data
from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the
Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium).
