# Grading, 4 December 2026: the pre-registered Gaia DR4 true-mass screen of known RV planets (v1) is UNVALIDATED

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0. Graded by hand by AI agents working in MV2's name against
`PREREG-2026-12-04-rv-planet-true-masses.md` (release v0.21.0). Not checked by a human expert.

**Publication note (4 December 2026, ~23:00 UTC).** This grading was written at ~19:40 UTC. Its first commit attempt
(19:42 UTC, 95 files in one commit) was refused by our publishing tool's 60-file limit, so it was not public when the
v2 pre-registration (release v0.22.0) went out. It is published now in two commits (this file, the results and 42
epoch files; then the other 42 epoch files). Nothing in the grading, the test or the results changed in between. The
v2 job had not started when this note was written (it was still waiting in the queue), so no blind-arm data had been
read.

## Headline: UNVALIDATED. The null-period control failed, so no true mass is claimed.

The job (`rvscreen_ea.py` v0.21.0, sealed container, started 2026-12-04 13:03 UTC, finished 16:21 UTC) ran the public
code at commit e961ed1 (12:39 UTC, release v0.21.0), after its gate found the pre-registration public. Its unit tests passed (exit 0). The full output is in `results/rvscreen-2026-12-04/`.

| Control (frozen) | Result | Rule | Verdict |
|---|---|---|---|
| Null test | **6 of 84 stars (7.1%)** gave delta chi^2 >= 30 at a period where no planet is known | at most 2% | **FAIL** |
| Validation against DPAC | 37 pairs, median abs(z) = 0.48, 94.6% within abs(z) <= 2 | >= 5 pairs, median <= 1, >= 75% | PASS |

The frozen rule needs both controls to pass, so the headline is UNVALIDATED and the list of new true masses is
empty. We report this failure first because it is the result.

What the screen did otherwise (reported, not claimed): 119 stars selected from the NASA Exoplanet Archive snapshot
(5,956 rows), 84 with DR4 epoch data, 86 planets graded: 64 MEASURED, 16 UPPER_LIMIT, 6
MEASURED_BUT_RV_INCONSISTENT. 19 of the MEASURED planets orbit stars with no row in any of the four DPAC tables.
They stay unclaimed candidates until a validated pipeline confirms them. 35 stars got no epoch data because ESA's
DataLink server closed the connection on all six tries ("Remote end closed connection without response"). They
include HD 190360, 47 UMa, eps Eri, gam Cep and HD 202206.

## The positive control worked

Where DPAC published a two-body orbit within 15% of the RV period, our fixed-timing orbit sizes agree with DPAC's:
median abs(z) = 0.48 over 37 planets, with only 2 beyond abs(z) = 2. Examples: HD 175167 b 0.251 vs 0.251 mas
(z = -0.02), HD 114386 b 0.118 vs 0.119 (z = -0.03), HD 141937 b 1.739 vs 1.724 (z = 0.40). Both fits use the same
Gaia data, so this checks our pipeline (timing, signs, units, merging), not independent physics.

## The six null false detections (diagnosis written after grading; it changes nothing above)

| Star | Null period (d) | delta chi^2 | Acceleration fitted? | Jitter / median sigma (mas) | What we know |
|---|---|---|---|---|---|
| HD 175167 | 1901.2 | 71.8 | no | 0.076 / 0.051 | DPAC's orbit period is 1272 d; the archive RV period we fixed is 1175 d (8% shorter) |
| HD 196885 A | 2156.8 | 63.5 | no | 0.114 / 0.035 | M1 dwarf companion B at 0.6-0.7 arcsec, 0.45 M_sun, a = 21 au (Chauvin et al. 2011, A&A 528, A8) |
| BD+63 1405 | 1939.1 | 54.0 | no | 0.046 / 0.037 | DPAC "poorly constrained" orbit at 1540 d vs RV 1198 d |
| HD 8673 | 2661.1 | 40.0 | no | 0.081 / 0.034 | early-M companion at 0.3 arcsec, 0.33-0.45 M_sun (Roberts et al. 2015, AJ 149, 144) |
| HD 70642 | 1313.0 | 32.0 | no | 0.026 / 0.041 | DPAC alternative orbits at 2227-2255 d vs RV 2124.5 d |
| HD 70573 | 1378.2 | 31.6 | no | 0.050 / 0.039 | young, active star; the RV planet is not detected (limit 3.0 M_J below m sin i 6.1 M_J) |

Patterns:

1. **All six null periods are long (1313-2661 d).** None of the 25 null periods shorter than 1300 d fired, against
   6 of the 59 at 1300 d or longer. At these periods one orbit spans most of DR4's ~66-month baseline, so a circular
   "orbit" can soak up slow curvature in the star's motion.
2. **None of the six had acceleration terms.** The frozen rule added them only when a known *planet* has P > 3000 d,
   so stars with known *stellar* companions (HD 196885 A, HD 8673) were fitted with straight-line motion.
3. Three stars (HD 175167, BD+63 1405, HD 70642) have DPAC orbit periods that differ from the archive RV period by 5-29%.
   With the timing fixed at the RV values, part of the real orbit is left in the residuals for a nearby null period
   to pick up.
4. The null delta chi^2 distribution is broader than white noise even below 30. Its median is 4.64, where chi^2 with
   4 degrees of freedom gives 3.36. 15 of 84 stars are at 10 or more, against 3.4 expected (P(chi^2_4 > 10) = 6 e^-5
   = 0.040).

Two of these causes can be tested without changing the question: always fitting acceleration (pattern 2) and testing
the pipeline on stars whose data we have not seen. A follow-up pre-registration does both:
`PREREG-2026-12-04-rv-screen-v2-acceleration.md`. Pattern 3 (wrong RV periods) is not fixed there. It is listed as a
known limit.

## The 19 unclaimed candidates (stars with no DPAC row; reported only, not claimed)

HD 14067 b (11.2 M_J), GJ 3512 b (0.42) and c (0.45), HD 128311 b (1.69) and c (3.21), Kepler-407 c (15.9), HD 1605 c
(4.8), HD 8673 b (11.3; null false detection on this star), HD 28185 b (6.8), HD 290327 b (1.9), GJ 179 b (0.81),
K2-232 c (9.0), HD 106270 b (12.8), BD-21 397 b (0.93), HD 11506 b (5.7), HD 74156 c (7.6), HIP 67537 b (22.9),
HD 117207 b (2.2), HD 67087 c (7.1). Several of these have earlier true-mass estimates from Hipparcos-Gaia
accelerations or joint fits (for example Feng et al. 2022; Xiao et al. 2023), and some are in the multi-planet samples
of Handley et al. (arXiv:2612.06266) and Lammers, Espinoza-Retamal & Winn (arXiv:2612.06296). None is a "first" until
it has been checked against those.

## Credit

DPAC and the Gaia Collaboration (Sahlmann et al., arXiv:2612.02820; Segransan et al., arXiv:2612.06171); Handley et al.
(arXiv:2611.40217, arXiv:2612.06266); Lammers, Espinoza-Retamal & Winn (arXiv:2612.06296); the NASA Exoplanet Archive;
Chauvin et al. 2011 and Roberts et al. 2015 for the two stellar companions.

Hand checks: `test_grading_rvscreen_2026_12_04.py` recomputes both controls, the six null hits and the HD 8673 b orbit
(Thiele-Innes -> a0, inclination, mass) from the saved results.
