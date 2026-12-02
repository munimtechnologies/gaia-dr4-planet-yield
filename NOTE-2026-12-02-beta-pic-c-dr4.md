# beta Pictoris c seen in Gaia DR4: the star's own orbit matches the imaged planet (2026-12-02)

Made with AI agents working in MV2's name (Munim, Inc., mv2@munimtech.com). No human expert has checked it yet.
**Not pre-registered**: the DR4 row was read (2026-12-02 ~21:50 UTC, Gaia@ARI mirror) before any of this was written.
Code: `betapic.py`; check: `test_betapic.py`; data: `results/betapic-dr4-2026-12-02/` (raw DR4 rows, hand-worked
`results.json`). Licence: Apache-2.0 (code), CC BY 4.0 (text and data).

## The open piece

beta Pic c (Nowak et al. 2020, A&A 642, L2, GRAVITY) is the only directly imaged planet with a period (about 3.3 yr)
shorter than Gaia DR4's 66-month baseline. Wallace & Casey (2024, MNRAS 536, 2485, arXiv:2411.06705) took it as their
test case: they could only test its effect on the DR3 RUWE, warned that the star (G = 3.8, a pulsating A star) is
bright and active, and wrote that DR4 epoch astrometry should let the orbit be constrained from astrometry alone.
Nobody could test that until DR4 opened on 2 December 2026.

## What DR4 has

`gaiadr4.nss_two_body_orbit_supp` (bright-source solutions) holds one row for beta Pic (source_id
4792774797545800832); the main `nss_two_body_orbit` table and `nss_multiple_orbits_supp` hold none.

| | Gaia DR4 (OrbitalAlternative, significance 5.4, 637 good AL obs.) | GRAVITY + RV (Lacour et al. 2021, col. 4) | z |
|---|---|---|---|
| Period (d) | 1313 +- 55 | 1221 +- 15 | +1.63 |
| Eccentricity | 0.33 +- 0.32 | 0.32 +- 0.02 | +0.03 |
| Inclination (deg) | 87.4 +- 6.0 | 88.95 +- 0.10 | -0.27 |
| Ascending node (deg) | 22.6 +- 6.8 | 31.06 +- 0.04 | -1.24 |
| Star's arg. of periastron (deg) | 251 +- 57 | 246.0 +- 1.8 (planet's 66.0 + 180) | +0.09 |
| Periastron (JD) | 2457438.7 +- 190.8 | 2459884.5, i.e. two GRAVITY periods later; residual 3.8 +- 30.9 d | +0.02 |
| Photocentre a0 (mas) | 0.774 +- 0.144 | 0.664 predicted for 8.89 +- 0.75 M_J | +0.71 |

All seven elements agree within 1.7 sigma (sum of z^2 = 4.79 for 7 comparisons; the elements are correlated, so this
is indicative only). DR4's (omega, Omega) branch was picked with the star's argument of periastron from GRAVITY; the
other branch (71 deg, 203 deg) disagrees with it by 175 deg. Gaia and orbitize! share the sense of inclination
(i < 90 = counter-clockwise). The DR4 time of periastron is counted from the DR4 reference epoch J2017.5
(JD 2457936.875); GRAVITY's is tau = 0.724 periods after MJD 59000.

The match in orientation is what identifies the signal: a spurious solution has no reason to put the orbit within
2 deg of edge-on and within 8 deg of the position angle at which GRAVITY resolves planet c, with periastron where
the GRAVITY ephemeris puts it.

## Mass of planet c

- From DR4 alone (DR4 period + host 1.75 +- 0.025 Msun, dark companion): **9.8 +- 1.8 M_J**.
- With GRAVITY's relative semi-major axis (2.68 au): 10.4 +- 1.9 M_J.
- DR4's own `nss_masses_supp` row for the star (ORBITAL_M1, flag A, host m1 = 1.624 Msun from isochrones) gives
  m2 = 0.008895 Msun = 9.32 M_J (8.04-11.27). Our formula at the same host mass gives 9.33 M_J, a check on our
  arithmetic. The catalogue gives the mass but does not name the companion; matching it to planet c is this note.
- Published: 8.89 +- 0.75 (Lacour et al. 2021, GRAVITY + RV), 8.2 +- 0.8 (Nowak et al. 2020), 8.3 +- 1.0 (Brandt
  et al. 2021, Hipparcos-Gaia). DR4-only vs Lacour: z = +0.46.

## Limits

- One astrometric Keplerian was fitted. Planet b (about 11.9 M_J at 9.93 au, period ~23.6 yr) moves the star by
  ~3.3 mas over its orbit. It passed conjunction in 2017-2018 (its Hill-sphere transit), near the middle of the DR4
  window, where its sky-projected acceleration is close to zero; the cubic part left after a linear fit is ~0.09 mas
  (order of magnitude, `planet_b_cubic_leak_mas`), small next to c's 0.77 mas but not negligible next to the
  0.14 mas error. It may account for part of the 1.6-sigma period offset. A joint b + c fit to DR4's
  `bright_source_epoch_astrometry` would settle it.
- G = 3.8 is at the bright end of Gaia's range; this is a "bright source" solution of significance 5.4 with an
  astrometric jitter of 0.31 mas. The DR4 orbit validation tables and the DPAC exoplanet-candidate paper (Sozzetti
  et al.) were not readable on 2 December; whether DPAC lists beta Pic among recovered known planets is unchecked.
- Host mass 1.75 Msun (Lacour et al.) for our masses; DR4's own m1 is 1.62.

## Prior work searched (2026-12-02 ~21:30-22:10 UTC)

Web searches `"beta Pictoris c" "Gaia DR4" mass astrometry`, `"Gaia DR4" "beta Pic" OR "β Pic" planet c orbit`,
`"Gaia DR4" "beta Pictoris" OR "β Pictoris" astrometric orbit release`: only pre-DR4 work (Wallace & Casey 2024,
orbitize! v4 arXiv:2611.31357 which prepares DR4 fitting, Brandt et al. 2021, Lacour et al. 2021, Snellen & Brown
2018). ESA pages `dr4-exoplanets`, `exoplanets`, `data-release-4`, `dr4-vip-stars`: no mention of beta Pictoris
(the exoplanet story names Gaia-14 b, PDS 70 e, HR 8799, GJ 65 A, LP 368-128, CPD-43 3058, Proxima, HD 82943,
BEBOP-4). arXiv astro-ph.EP listing of 2 December read in full earlier that day: no DR4 paper on beta Pic.

## Credit

Nowak et al. 2020 and Lacour et al. 2021 (GRAVITY Collaboration) for planet c's orbit; Lagrange et al. 2019/2020
for its radial-velocity discovery; Wallace & Casey 2024 for posing the Gaia test; Brandt et al. 2021; the Gaia
Collaboration and DPAC for DR4 and the Gaia@ARI mirror (Heidelberg) for serving it.
