# Note, 2026-12-02: Gaia DR4 settles the direction of 14 Her b's orbit, and the b-c mutual inclination mode

Not pre-registered. The DR4 row was read (Gaia@ARI mirror, ~21:05 UTC on release day; the ESA archive answered
HTTP 429) before any of this was written. Every number below is re-derived from the raw row by `mutinc.py` and
checked by `test_mutinc.py`; inputs and results are in `results/14her-dr4-2026-12-02/`. Made with AI agents working
in MV2's name; no human expert has checked it yet.

## The open question

14 Her has two eccentric super-Jupiters: b (4.8 yr, the radial-velocity planet) and c (imaged by JWST in 2025). Whether
their orbits are nearly aligned or strongly tilted has flipped between papers:

| Source | i_b (deg) | b-c mutual inclination (deg) |
|---|---|---|
| Bardalez Gagliuffi et al. 2021 (orvara, Hipparcos-Gaia + RV) | 32.7 +5.3/-3.2 | 96.3 +29.1/-36.8 |
| Benedict et al. 2023 (HST FGS + Hipparcos + Gaia) | 36 +- 3 | 62 +- 12 |
| Bardalez Gagliuffi et al. 2025 (JWST imaging of c; orbitize!) | 146.7 +4.6/-9.7 **or** 32.66 +7.4/-4.0 | 32.09 +13.8/-14.9 **or** 145.0 +16.0/-10.9 (3:1) |
| Xiao & Feng 2025 (RNAAS; adds Gaia DR2 epochs) | 147.3 +2.2/-2.7 | 35.3 +6.8/-7.3 |
| Lu et al. 2026 (arXiv:2605.30177, accepted ApJ) | keeps both modes | "Upcoming data from Gaia DR4 will be decisive in resolving this degeneracy" |

JWST's two modes are the two senses of motion of planet b on the sky: i_b above 90 deg gives about 32 deg, below 90
deg about 145 deg ("for i_b greater than or less than 90 deg, respectively", their Table 1).

## What Gaia DR4 says

DR4 (`gaiadr4.nss_two_body_orbit`, source_id 1385293808145621504) has two astrometric solutions for 14 Her, both at
planet b's period. The OrbitalAlternative row (significance 38.7, 457 good transits, Thiele-Innes elements given):
P = 1731.0 +- 33.0 d, e = 0.351 +- 0.022, a0 = 1.0954 +- 0.0283 mas, **i = 137.74 +- 1.73 deg**,
Omega = 27.66 +- 2.19 deg (or +180), omega = 194.90 +- 5.75 deg (or +180); the Orbital row agrees (i 137.61 +- 2.05).

Checks that the orbit is planet b:
- The Thiele-Innes elements give back a0, i and omega +- Omega (test).
- Period and eccentricity match the radial velocities (Rosenthal et al. 2021: 1766.41 d, e 0.3674): z = -1.07, -0.73.
- The photocentre orbit alone predicts a stellar velocity semi-amplitude of **88.57 m/s**; the radial velocities
  measure 89.49 +- 0.65 (ratio 0.990).
- The branch with omega = 14.90 deg (Omega = 207.66 deg) matches the radial-velocity argument of periastron of the
  star, 23.2 +- 0.56 deg (8.3 deg off, 1.4 sigma); the other branch is 172 deg off.

## Results

1. **The degeneracy is resolved.** i_b = 137.74 +- 1.73 deg is above 90 deg by 27.7 sigma. Gaia and orbitize! use the
   same sense (i < 90 deg is counter-clockwise on the sky), so JWST's mode 2 (i_b = 32.66 deg, mutual inclination
   ~145 deg) is excluded and mode 1 (i_b ~147 deg) is the right family. DR4's line of nodes (27.66 or 207.66 deg)
   also sits nearer mode 1's (197.8) than mode 2's (44.69).
2. **Mutual inclination with JWST's orbit of c.** Our formula on JWST's own table gives 30.85 deg (mode 1) and
   145.98 deg (mode 2), next to their posterior medians 32.09 and 145.0. Replacing their planet b by DR4's
   (i = 137.74, Omega = 207.66 on the radial-velocity branch) and keeping their c (i = 116.3, Omega = 205.1) gives
   **Theta = 21.54 deg**. Over c's 68% ranges it is 3.61-30.68 deg (i_c) and 21.78-23.71 deg (Omega_c); the worst
   corner is 32.38 deg. All are below the 39.2-140.7 deg window Lu et al. quote for strong von Zeipel-Lidov-Kozai
   cycles. The other DR4 branch would give 105.92 deg, but the radial velocities rule it out.
3. **Tilt and mass of b.** DR4's i_b is 42.3 deg from face-on, 9.6 deg (3.0 sigma) more edge-on than Xiao & Feng's
   147.3 +2.2/-2.7. For a dark companion and a 0.98 +- 0.04 solar-mass star, the DR4 orbit gives
   **7.22 +- 0.29 Jupiter masses**; the radial-velocity minimum mass over DR4's sin i gives 7.21. Published true masses
   were 8.9 +1.3/-1.7 (JWST 2025; Feng et al. 2024), 9.1 (2021) and 8.05 (Feng et al. 2022).

## Limits

- Planet c's orbit is JWST's, fitted with the older picture of b. Because the Hipparcos-Gaia accelerations mix b and c,
  a joint refit of c with DR4's b fixed (and DR4 epoch astrometry) is the proper next step; the numbers here are a
  substitution, not a posterior. Planet c's inclination dominates the remaining spread.
- DR4's Orbital model has no acceleration term; c (P ~ 50-150 yr) adds a slow curve over the 5.5-year baseline that
  could bias b's elements a little. Both DR4 rows agree, and P, e, K and omega match the radial velocities.
- The (omega, Omega) branch is chosen with the radial-velocity omega of the star, under Gaia's convention that the
  catalogued omega is the photocentre's. The same branch is the one nearest JWST's mode 1, so the two checks agree.
- The DPAC papers that might discuss 14 Her (Gaia Collaboration, Ségransan et al. 2026; Sozzetti et al. 2026;
  Kervella et al. 2026) had no public text we could read on 2 December 2026. Our searches found no DR4 result for
  14 Her (web search; arXiv astro-ph.EP listing of 2 December; the 14 Her Wikipedia page, last edited 10 November).

## Credit

Bardalez Gagliuffi et al. 2021 (ApJL 922, L43) and 2025 (ApJL 988, L18; arXiv:2506.09201); Benedict et al. 2023
(arXiv:2305.11753); Xiao & Feng 2025 (RNAAS 9, 187; arXiv:2506.13580); Lu et al. 2026 (arXiv:2605.30177);
Rosenthal et al. 2021 (California Legacy Survey); Feng et al. 2022 and 2024; the Gaia Collaboration and DPAC for DR4;
the Gaia@ARI mirror team in Heidelberg.
