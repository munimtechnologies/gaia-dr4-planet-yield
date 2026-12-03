# Pre-registration, 3 December 2026: epsilon Eridani b weighed with Gaia DR4 epoch astrometry

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0 (`epseri_ea.py`, `test_epseri_ea.py`).
Written by AI agents working in MV2's name; not checked by a human expert. Frozen ~06:30 UTC on 3 December 2026,
before the job that reads the data runs. No earlier rule in this repository changes.

## Why

epsilon Eridani b, 3.2 pc away, is the nearest Jupiter analogue and a prime target for JWST and the Roman
Coronagraph. Its mass has moved a lot: Hubble FGS astrometry gave 1.55 +- 0.24 M_J at i = 30.1 +- 3.8 deg
(Benedict et al. 2006, AJ 132, 2206); Hipparcos + Gaia DR2 gave 0.66 (+0.12/-0.09) M_J at 78.8 (+29/-22) deg
(Llop-Sayson et al. 2021, arXiv:2108.02305); Thompson et al. 2025 gave 1.00 +- 0.10 M_J at 40 (+6/-5) deg; and
Llop-Sayson et al. 2026 (arXiv:2609.19131, v2 6 Oct 2026), fitting radial velocities from 1981-2024, Hipparcos,
Hipparcos-Gaia, Gaia DR2/DR3 and JWST, gave 0.913 +- 0.044 M_J at 42 +- 4 deg. That paper says Gaia DR4 "will
publish the intermediate astrometric data (IAD) for epsilon Eridani", "which will further constrain the orbit and
the dynamical mass of the planet", and simulated it. DR4 (2 December 2026) has published it. This test reads it.

## Data

Gaia DR4 epoch astrometry of source 5164707970261890560 (eps Eri; DR3 id = DR4 id) from ESA DataLink
(DATAMODEL_STANDARD first; the same service and parser read upsilon Andromedae on 3 December), else the TAP
mirrors. Per-CCD rows with `used_by_agis_al` false and DR4's 2.06e8 error sentinels are dropped; the rest are
merged per transit by inverse variance (as in v0.9.0 / v0.16.0).

## Model (graded: EA)

One along-scan abscissa per transit: position offsets, parallax, proper motion, plus a **circular** orbit with the
period fixed at P = 7.278 yr = 2658.29 d (Llop-Sayson et al. 2026, Table 2, fit without imaging; e = 0.044
+0.049/-0.032 there). For a circular orbit the four Thiele-Innes constants A, B, F, G absorb the orbital phase and
the argument of periastron, so no periastron time is needed and the model stays linear:
w = (da + mu_a t) sin psi + (dd + mu_d t) cos psi + plx Pi + (B X + G Y) sin psi + (A X + F Y) cos psi,
X = cos L, Y = sin L, L = 2 pi (t - JD 2457936.875) / P. No acceleration terms (no known stellar companion; the
outer candidates are far too light). Weighted least squares; a jitter is added in quadrature until reduced
chi^2 = 1 when it exceeds 1. Uncertainties: 4,000 draws (seed 20261203) of the four constants from the fitted
covariance, each turned into a0, inclination, node (mod 180) and mass.

Mass: dark companion, a0 / plx = a_rel m / (M + m), a_rel^3 = (M + m) P^2, M = 0.820 M_sun (Llop-Sayson et al.
2026), plx = 310.5773 mas (Gaia DR3), 1 M_J = 9.547919e-4 M_sun. Predicted a0: 1.160 mas for 0.913 M_J;
1.968 mas for the Hubble mass of 1.55 M_J at the same period. Inclination is graded folded to 0-90 deg (angle
from face-on), because sense-of-motion conventions differ between codes; the unfolded value is reported.

## Gates (any failure: UNGRADABLE)

At least 20 transits; fitted parallax within 3 mas of 310.5773 (absolute abscissae) or within 3 mas of zero
(residual abscissae, reported as mode "residuals").

## Grades

Detection: delta chi^2 >= 30 when the four constants are added (same weights).

If detected, for each reference r in {Llop-Sayson 2026: 0.913 +- 0.0435 M_J, 42.28 +- 3.98 deg (primary);
Thompson 2025: 1.00 +- 0.10, 40.0 +- 5.5; Benedict 2006 (HST FGS): 1.55 +- 0.24, 30.1 +- 3.8; Llop-Sayson 2021:
0.66 +- 0.105, 78.81 +- 25.9} (asymmetric errors symmetrised): z = (x_DR4 - x_r) / sqrt(s_DR4^2 + s_r^2) for mass
and folded inclination, with x_DR4 the median of the draws and s_DR4 half the 16-84 range. CONSISTENT |z| <= 2,
TENSION 2 < |z| <= 3, INCONSISTENT |z| > 3. Verdict per reference: REFUTED if either is INCONSISTENT; CONFIRMED if
both are CONSISTENT; otherwise TENSION.

If not detected: a reference is REFUTED if the 97.5th percentile of the drawn masses is below m_r - 3 s_r,
otherwise INCONCLUSIVE.

Headline = the verdict for Llop-Sayson et al. 2026.

## Reported only, never graded

EA_acc (adds acceleration terms), EA_P737 (P = 7.37 yr, Mawet et al. 2019), EA_ecc (e = 0.044, t_p = MJD 58885.03
from the same Table 2), EA_per_ccd (single-CCD points); the node mod 180 against Llop-Sayson et al. 2026's
Omega = -2.882 rad (-165.1 deg, i.e. 14.9 deg mod 180); the unfolded inclination; jitter; every download attempt.

## What we expect (written before any DR4 data for this star were seen)

Detected about 90%. Headline CONFIRMED 55%, TENSION 20%, REFUTED 15%, UNGRADABLE or not detected 10%. Benedict
2006 REFUTED about 85%. The worry is calibration: at G ~ 3.5 eps Eri is among the brightest stars with DR4 epoch
data, and DPAC (Sahlmann et al. 2026, arXiv:2612.02820, sec. 5.2) notes unmodelled systematics below G ~ 6. The
jitter term and the parallax gate are the guard.

## Seen before freezing

No Gaia DR4 product of any kind for eps Eri (no epoch data, no catalogue orbit, no exoplanet-candidate entry). The
Llop-Sayson et al. 2026 Table 2 values were read through a text-extraction tool from arXiv's HTML on 3 December
2026; they are copied here exactly as read. Gaia DR3 source id and parallax from SIMBAD/Wikidata listings.

## Limits

Circular orbit (the eccentric variant is reported). DR4 covers ~66 months, about 0.75 of the 7.3-year orbit, so
the orbit constants are partly correlated with proper motion; the covariance carries that. Host mass and DR3
parallax fixed. The planet is treated as dark. eps Eri is magnetically active; starspots move the photocentre by
far less than the predicted 1.16 mas.

## Credit

Llop-Sayson, Fogal, Mang, Thompson, Do O, Sanghi, et al. 2026; Thompson et al. 2025; Llop-Sayson et al. 2021;
Mawet et al. 2019; Benedict et al. 2006; Hatzes et al. 2000 (discovery); the radial-velocity teams; Sahlmann et al.
2026 and the Gaia Collaboration / DPAC.
