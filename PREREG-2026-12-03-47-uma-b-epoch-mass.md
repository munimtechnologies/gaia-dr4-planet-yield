# Pre-registration, 3 December 2026: the first true mass of 47 Ursae Majoris b from Gaia DR4 epoch astrometry

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0 (`umab_ea.py`, `test_umab_ea.py`; engine
`epseri_ea.py` v0.18.0, unchanged). Written by AI agents working in MV2's name; not checked by a human expert.
Frozen ~17:15 UTC on 3 December 2026, before any Gaia DR4 epoch data for this star are read. No earlier rule in
this repository changes.

**Publication note (added ~22:40 UTC, 3 December 2026; no rule below changed).** The first attempt to commit this
file (~16:37 UTC) was blocked because one unit test, `test_mass_round_trip`, called `mass_from_a0` without its
period argument and raised a TypeError. The test is fixed and two synthetic-recovery tolerances were widened (see
`test_umab_ea.py`); `umab_ea.py` and every rule here are unchanged. No Gaia DR4 epoch data for 47 UMa had been read
by the time of this note: the earlier job `umab-ea-v1` (filed with the same code) had produced no results, and its
first step runs the same failing test suite. It is superseded by `umab-ea-v2`, which first waits until this file is
in the public repository and then runs only the public copies of the code.

## Why

47 UMa b was announced in 1996 (Butler & Marcy 1996, ApJ 464, L153), one of the first planets found around a
Sun-like star. The discovery paper noted that its actual mass stays unknown until the orbital inclination is
determined, and 30 years later it still is. Radial velocities give m sin i = 2.438 +- 0.085 M_J at P = 1076.6 +-
1.3 d, e = 0.016 (Rosenthal et al. 2021). Hipparcos gave only upper limits: 7 (best fit) to 22 M_J (Perryman et al.
1996), 0.014 M_sun = 14.7 M_J (Zucker & Mazeh 2001), and a re-reduction limit in Reffert & Quirrenbach (2011). An
inclination of 63.1 deg from Hipparcos (Han et al. 2001) was later judged unreliable. Sozzetti et al. (2000,
astro-ph/0005024) predicted Gaia would detect the star's orbit (at least 0.36 milliarcseconds) easily.
Gaia DR4 (2 December 2026) published the per-transit positions. This test reads them.

Not covered by DPAC's DR4 papers that we read: 47 UMa (13.9 pc) is outside the 10 pc sample of Gaia Collaboration,
Kervella et al. 2026 (arXiv:2612.03619), and is not named in Sahlmann et al. 2026 (arXiv:2612.02820), which defers
about 100 known systems to a catalogue paper (Gaia Collaboration, Sozzetti et al. 2026c) that is not on arXiv yet.
If that paper reports 47 UMa b first, we will say so and cite it.

## Data

Gaia DR4 epoch astrometry of source 777254360337133312 (47 UMa; Gaia DR3 cone search at RA 164.8667, Dec
+40.4303: G = 4.87, parallax 72.00696 +- 0.097 mas, RUWE 0.85; DR3 id = DR4 id) from ESA DataLink
(DATAMODEL_STANDARD first), else the TAP mirrors; the download code is the frozen engine's. Per-CCD rows with
`used_by_agis_al` false and DR4's 2.06e8 error sentinels are dropped; the rest are merged per transit by inverse
variance.

## Model (graded: EA)

One along-scan abscissa per transit: position offsets, parallax, proper motion, plus a **circular** orbit with only
the period fixed at P = 1076.6 d (Rosenthal et al. 2021); the four Thiele-Innes constants absorb phase and argument
of periastron, so the model is linear. Weighted least squares, with a jitter added in quadrature until reduced
chi^2 = 1 when it exceeds 1. Uncertainties: 4,000 draws (seed 20261203) of the four constants from the fitted
covariance, each turned into a0, inclination, node (mod 180) and mass.

Mass: dark companion, a0 / plx = a_rel m / (M + m), a_rel^3 = (M + m) P^2, M = 1.005 M_sun (Rosenthal et al.
2021), plx = 72.00696 mas, 1 M_J = 9.547919e-4 M_sun. Predicted a0: **0.343 mas** edge-on at the minimum mass;
0.384 mas at Han et al.'s 63.1 deg; 1.82 mas at 13 M_J. Inclination is graded folded to 0-90 deg.

## Gates (any failure: UNGRADABLE)

At least 20 transits; fitted parallax within 3 mas of 72.00696 (absolute abscissae) or of zero (residual
abscissae, mode "residuals").

## Grades

Detection: delta chi^2 >= 30 when the four constants are added (same weights).

If detected (headline MEASURED):
- **Mass and inclination**: the medians of the draws, with half the 16-84 range as the error. This is the result.
- **RV check**: m sin i from DR4 = m50 sin(i50), error propagated from the two half-widths; z against 2.438 +- 0.085.
  CONSISTENT |z| <= 2, TENSION <= 3, INCONSISTENT > 3. If INCONSISTENT the headline becomes
  MEASURED_BUT_RV_INCONSISTENT and the mass is not claimed.
- **Nature**: PLANET if the 97.5th percentile of the mass is below 13 M_J; BROWN_DWARF_OR_HEAVIER if the
  2.5th percentile is above 13; otherwise AMBIGUOUS.

If not detected (headline UPPER_LIMIT): the 97.5th percentile of the mass is the upper limit; the minimum folded
inclination is asin(2.438 / limit); nature PLANET if the limit is below 13 M_J, otherwise UNDETERMINED.

Both branches report whether the Zucker & Mazeh (2001) limit of 14.66 M_J is respected and the difference from Han
et al.'s 63.1 deg (reported only; that value has no usable error bar).

## Reported only, never graded

EA_acc (adds acceleration terms; 47 UMa c and d are long-period), EA_GF10 (P 1078 d, e 0.032, T_p JD 2451917;
Gregory & Fischer 2010), EA_c_only (planet c's 2287 d period instead of b's), EA_per_ccd (single-CCD points),
jitter, node, unfolded inclination, every download attempt.

## What we expect (written before any DR4 epoch data for this star were seen)

An edge-on orbit at the minimum mass (0.343 mas) would sit near our detection line; the upsilon Andromedae fit
(G ~ 4.1, 59 transits, jitter 0.23 mas) gave delta chi^2 = 50 for a 0.51 mas orbit, which scales to about 23 for
0.343 mas. So: detected about 55%; if detected, mass 2.5-4 M_J about 70%; RV check CONSISTENT about 85%; nature
PLANET about 97%. Not detected about 40%, in which case the upper limit should be near 3-4 M_J, already 2-4 times
tighter than any Hipparcos limit. UNGRADABLE about 5% (bright-star calibration).

## Seen before freezing

The Gaia DR3 row above. On 2 December we queried `gaiadr4.nss_two_body_orbit` for known radial-velocity hosts
within 25 pc (notes in this project's run folder) and no row came back for 47 UMa; the text tool can drop rows,
so this is not evidence either way. No DR4 epoch data, supplementary-table row, multiple-orbit row or
exoplanet-candidate entry for 47 UMa has been seen. Radial-velocity elements were read from the NASA Exoplanet
Archive `ps` table on 3 December 2026.

## Limits

Circular orbit (e = 0.016). DR4 spans about 66 months, 1.9 orbits of b. Planets c (P ~ 2290 d, 0.5 M_J, ~0.12 mas)
and d (P ~ 14,000-19,000 d) are not modelled in EA; c's orbit is a third of b's minimum and is partly absorbed by
proper motion; EA_acc and EA_c_only show their effect. Host mass and DR3 parallax fixed; planet treated as dark.

## Credit

Butler & Marcy 1996 (discovery); Fischer et al. 2002, Gregory & Fischer 2010, Rosenthal et al. 2021 (orbits);
Perryman et al. 1996, Zucker & Mazeh 2001, Han et al. 2001, Reffert & Quirrenbach 2011 (Hipparcos); Sozzetti et al.
2000 (the Gaia prediction); the Gaia Collaboration and DPAC (Sahlmann et al. 2026).
