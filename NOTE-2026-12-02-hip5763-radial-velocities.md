# NOTE 2026-12-02: HIP 5763's published radial velocities follow Gaia DR4's eccentric orbit

Status: **not pre-registered** (post-hoc check, written 2 December 2026, ~19:30 UTC). It does not change any frozen grade.
The H2 grade for HIP 5763 (CONSISTENT, `GRADING-2026-12-02-by-hand.md`) stands as graded.
Carried out by AI agents working in MV2's name; no human expert has checked it yet.

## Why

The release-day grading pointed out a tension: Gaia DR4's orbit for HIP 5763 (gaiadr4.nss_multiple_orbits,
OrbitalAlternativeAcceleration: P = 968.9 +- 7.0 d, e = 0.767 +- 0.063, i = 35.8 +- 9.0 deg, a0 = 0.546 mas,
parallax 31.10 mas) implies a radial-velocity semi-amplitude of about 180 m/s for a dark companion, with periastron
in mid-2018. The 30-day planet HIP 5763 b was found in 19 CHIRON velocities from 2017-11 to 2019-12 with 16.2 m/s
residuals (Paredes et al. 2021, AJ 162, 176, arXiv:2111.15028). Do Ó et al. (2026, arXiv:2609.37160) used the same 19
velocities and found no trend.

## What we did

1. Copied the 19 velocities from Paredes et al. 2021, Table A2 (`results/hip5763-rv-2026-12-02/paredes2021_chiron_rv.csv`),
   read twice from the ar5iv HTML; both reads agree.
2. Held the DR4 period, eccentricity, argument of periastron and periastron time fixed (t_periastron is relative to the DR4
   reference epoch J2017.5 = JD 2457936.875, so periastron is BJD 2458304.49 = 5 July 2018) and fitted only a constant and a
   signed amplitude, equal weights: v = gamma + A [cos(nu + omega) + e cos omega].
3. Computed by hand; `rvcheck.py` and `test_rvcheck.py` re-derive every number in `results/hip5763-rv-2026-12-02/rv_fit.json`.

## What we found

| Model | fitted numbers | rms (m/s) |
|---|---|---|
| constant | 1 | 33.0 |
| Paredes et al. 30-day planet (published) | about 6 | 16.2 |
| DR4 orbit, fixed shape, amplitude fixed at the astrometric 179 m/s, catalogue omega | 1 | 84.6 |
| DR4 orbit, fixed shape, amplitude fixed at 179 m/s, omega + 180 deg | 1 | 26.7 |
| **DR4 orbit, fixed shape, amplitude free** | **2** | **13.4** |

- The DR4 periastron (5 July 2018) falls in a 373-day gap with no CHIRON visit (2017-11-23 to 2018-12-01). The "missing
  180 m/s swing" was simply not observed.
- The velocities choose the branch omega = 293.3 deg (catalogue 113.3 + 180). Astrometry alone cannot tell these apart.
- The fitted amplitude is 101.5 m/s, 0.57 times the 179 m/s the DR4 photocentre orbit gives. Read together, they put the
  inclination near 19 deg (DR4: 35.8 +- 9.0, so a 1.9-sigma difference) and m sin i near 2.6 Jupiter masses. The true
  mass from a0 alone stays about 8 Jupiter masses.
- With two fitted numbers, the DR4 orbit leaves smaller residuals than the published six-parameter 30-day orbit
  (BIC 104.4 vs about 123.5 estimated from the published rms). The three seasonal clumps (-54 m/s in Nov 2017, +38 in
  Dec 2018, about -10 in late 2019), which a 30-day sinusoid had to absorb, follow the eccentric orbit.

## What it means, and what it does not

The 30-day planet b is not needed to explain these 19 velocities once the DR4 companion is included. That is not proof
that b is absent: the residuals still show month-scale structure in 2019 (+20 m/s in August, -20 in October, +19 in
November-December), and 19 points cannot settle a 41 m/s signal on their own. The open test, queued as compute job
`hip5763-rv-v1`, fits the DR4 orbit with its period, eccentricity and periastron free within their DR4 ranges, with and
without a 30-day sinusoid, and scans the residuals for any period from 2 to 200 days. New velocities would decide it.

Limits: equal weights (the published errors are photon-only and the paper says they may underestimate the total);
the DR4 periastron-time uncertainty is not in our row and is not propagated; the DR4 solution is of the
OrbitalAlternative family, which ESA describes as mainly for low signal-to-noise systems.

## Credit

Paredes, Henry, Quinn, Gies, Hinojosa-Goñi, James, Jao & White 2021 (the velocities and planet b); Do Ó et al. 2026
(the Hipparcos-Gaia prediction of an outer giant); Wallace, Casey, Brown & Castro-Ginard 2024 (RUWE limit);
Gaia Collaboration DR4 (the orbit).
