# Pre-registration: the masses of beta Pictoris b and c from Gaia DR4 epoch astrometry

gaia-dr4-planet-yield v0.15.0, frozen 2026-12-02 (~23:30 UTC), before any fit to the data below.
Licence: Apache-2.0 (code), CC BY 4.0 (text). Made with AI agents working in MV2's name (MV2, Munim, Inc.,
mv2@munimtech.com); no human expert has checked it yet.

## Why

Gaia DR4 (2 December 2026) lists one astrometric orbit for beta Pictoris (Gaia DR4 4792774797545800832) in
`gaiadr4.nss_two_body_orbit_supp`. Our v0.14.0 note (NOTE-2026-12-02-beta-pic-c-dr4.md) showed that it is the
imaged planet c (all seven elements within 1.7 sigma of GRAVITY's orbit) and gives c 9.8 +- 1.8 Jupiter masses.
That solution fitted a single Keplerian with its period, eccentricity and periastron free, and ignored planet b,
whose 23.5-year orbit also moves the star. Wallace & Casey (2024, MNRAS 536, 2485) named beta Pic c as the test case
for Gaia and expected DR4 epoch astrometry to constrain it; Lacour et al. (2021, A&A 654, L2) noted that the mass
of b cannot be pinned down from relative astrometry alone and needed radial velocities (11.90 +2.93 -3.04 M_J).

DR4 also publishes each transit's along-scan position (`epoch_astrometry`, through the ESA DataLink service). With
the orbital shapes and orientations of b and c fixed to GRAVITY's, the star's reflex is linear in two numbers, one
per planet, so DR4's own transits can weigh both planets at once. As far as our searches on 2 December 2026 show
(web, arXiv astro-ph.EP listing of 2 December, ESA's DR4 exoplanet and papers pages), nobody has published this.

## What we looked at before freezing

To learn the data format we fetched the DataLink CSV for the star once (ESA data server,
RETRIEVAL_TYPE=EPOCH_ASTROMETRY, DATA_STRUCTURE=DATAMODEL_GAIA, FORMAT=csv) and read its 37 column names and the
first transit's values (obs_time_tcb in nanoseconds since J2010.0, scan_pos_angle in degrees, per-CCD arrays of
centroid_pos_al, centroid_pos_error_al and used_by_agis_al). We did not fit or plot anything. We already know DR4's
own orbit for c (above), so the c result is partly anticipated; the b result is not.

## Data and model (betapic_ea.py)

- Download: ESA DataLink as above (falls back to other DataLink structures, then the Gaia@ARI and ESA TAP tables).
  The raw file is saved with the results.
- Keep CCD observations with used_by_agis_al true, finite values and error < 1000 mas. Average per field-of-view
  transit (inverse-variance; sigma = 1/sqrt(sum of weights)).
- Model, per transit: 5 astrometric parameters (offsets, parallax, proper motion; epoch J2017.5) plus
  -k_b * (b's offset along scan) - k_c * (c's offset along scan), with each planet's offset from GRAVITY's orbit
  (Lacour et al. 2021 Table 2, column "RV + b and c astrometry": a_b 9.93 au, e_b 0.103, i_b 89.00, omega_b 199.3,
  Omega_b 31.79, tau_b 0.719; a_c 2.68 au, e_c 0.32, i_c 88.95, omega_c 66.0, Omega_c 31.06, tau_c 0.724; tau in
  periods after MJD 59000; periods from Kepler's law with M* = 1.75 M_sun, Jacobi masses: P_c = 1208.4 d,
  P_b = 8591 d), scaled by the DR4 parallax 51.3286 mas. Weighted least squares; an extra jitter in quadrature makes
  the reduced chi^2 equal 1 when it exceeds 1.
- Masses: m_c = k_c M*/(1 - k_c); m_b = k_b (M* + m_c)/(1 - k_b), M* = 1.75 +- 0.03 M_sun (error added in quadrature).

## Frozen rules (model J only)

- UNGRADABLE if fewer than 50 transits, or the fitted parallax is neither within 2 mas of 51.33 (absolute
  abscissae) nor within 2 mas of 0 (residual abscissae).
- CONVENTION_FLAG (no grade) if k_c is negative at more than 3 sigma: that would mean a sign error in our orbit
  convention, which we would fix in a dated amendment before grading.
- A planet is DETECTED if k / sigma_k >= 5. Detected planets are graded against GRAVITY + RV (c: 8.89 +- 0.75 M_J;
  b: 11.90 +- 2.99 M_J): CONSISTENT if |z| <= 2, TENSION if 2 < |z| <= 3, INCONSISTENT if |z| > 3,
  z = (m - m_ref) / sqrt(sigma^2 + sigma_ref^2). Otherwise NOT_DETECTED.
- If the abscissae turn out to be residuals rather than absolute positions, the status is PROVISIONAL_RESIDUALS
  until we have read the DR4 documentation on what they are residuals of.
- The headline "Gaia DR4 weighs beta Pic b" requires b DETECTED with sigma(m_b) <= 1.5 M_J (twice as precise as
  GRAVITY + RV).

Reported, never graded: J with acceleration terms (J_acc), J with P_c = 1221 d (J_P1221), c alone with
accelerations (C_acc), c's orbit fitted freely with b fixed in shape (F_c_b: a0, inclination, node of c from DR4
epochs), and J on single-CCD observations (J_per_ccd). Brandt et al. 2021 (b 9.3 +2.6 -2.5, c 8.3 +- 1.0) is quoted
for comparison only.

## What we expect (written before the fit)

c: detected, near 9 M_J, CONSISTENT. b: our best guess is detected with sigma(m_b) between 1 and 3 M_J; we put
about 40 percent on meeting the 1.5 M_J headline bar. Known risks: beta Pic (G = 3.8) is at Gaia's bright limit
(gated CCDs, excess noise 0.48 mas), and any acceleration not from b would bias m_b in model J (J_acc shows how much).
The one known source is planet d (Sutlieff et al. 2026, ApJL 1006, L10: 2.4 +- 0.6 M_J hot-start, a = 26 au,
coplanar). Worked by hand: its reflex is about 1.7 mas over a ~100-year orbit, so its curvature across Gaia's
5.5 years is about 0.03 mas, against about 0.9 mas from b; the bias on m_b is therefore at most about 3 percent
(~0.4 M_J), with a sign set by d's unknown orbital phase. We do not model d.

## Credit

Lacour, S., Wang, J. J., et al. 2021, A&A 654, L2 (GRAVITY orbits and masses); Nowak, M., et al. 2020, A&A 642, L2
(first direct detection of c); Lagrange, A.-M., et al. 2019, Nature Astronomy 3, 1135 (discovery of c);
Wallace, A. L., Casey, A. R., et al. 2024, MNRAS 536, 2485 (the Gaia test of beta Pic c);
Brandt, G. M., et al. 2021, AJ 161, 179 (Hipparcos-Gaia masses); Sutlieff, B. J., et al. 2026, ApJL 1006, L10
(planet d); Gaia Collaboration 2026 (Gaia DR4).
