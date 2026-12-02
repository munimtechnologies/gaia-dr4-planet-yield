# Amendment (v0.9.0): upsilon Andromedae c and d from Gaia DR4 epoch astrometry and radial velocities

Frozen 2026-12-01/02 (written from about 23:45 UTC on 1 December), before any Gaia DR4 table or epoch data is public
(the archive opens 2026-12-02 11:00 UTC), by AI agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com).
Code Apache-2.0, text CC BY 4.0. Fitter and grader: `eafit.py`; release-day job: `job_ea.py`; tests:
`test_eafit.py`, `test_job_ea.py`. No earlier rule in this repository changes.

## Why a second test of the same claim

The v0.8.0 test (`AMENDMENT-2026-12-01-hst-fgs-masses.md`) grades the Hubble FGS solution of McArthur et al. 2010
(ApJ 715, 1203) against an astrometric orbit that DPAC fits and publishes. Upsilon Andromedae is very bright
(G = 3.97), its DR3 solution had RUWE 7.25, and it has at least three planets, so DPAC may publish no orbit for it,
or a two-body orbit that mixes c and d. Gaia DR4 also publishes, for every source, the along-scan position of
every transit (epoch astrometry). With the planets' periods, eccentricities and times of periastron fixed by
three decades of radial velocities, the photocentre motion is linear in four Thiele-Innes constants per planet,
so the epoch data can measure the orbits of c and d directly, including their tilt to each other. This is the
first measured mutual inclination of two exoplanet orbits (29.917 +- 1 deg in McArthur et al.), and as far as our
searches show it has never been re-measured with an independent instrument.

## Frozen model and data handling (`eafit.py`)

* **Data.** DR4 epoch astrometry of the DR4 counterpart of DR3 348020482735930112 (nearest neighbour in
  `dr3_neighbourhood`, v0.6.0 rule). Per-CCD rows with `used_by_agis_al` false are dropped (if that drops every
  row, all rows are used and this is reported); the remaining CCD rows of each transit are combined by inverse
  variance (abscissa, time, scan angle, parallax factor). Column names, units (JD, MJD or days since J2010.0;
  radians or degrees) and file formats (CSV, ECSV, VOTable, zip, gzip) are recognised automatically and reported.
* **Model.** One along-scan abscissa per transit:
  w = (da + mu_a t + g_a t^2/2) sin psi + (dd + mu_d t + g_d t^2/2) cos psi + plx Pi
      + sum over c, d of (B X + G Y) sin psi + (A X + F Y) cos psi,
  t in years from J2017.5, X = cos E - e, Y = sqrt(1 - e^2) sin E. The acceleration terms absorb the long-period
  candidate planet e and the stellar companion upsilon And B. Planet b (0.002 mas) is ignored.
* **Ephemeris (primary).** c: P = 241.201 d, e = 0.274 (Harada et al. 2025); d: P = 1281.40 d, e = 0.3139
  (Harada et al. 2025); times of periastron 2449922.532 (c) and 2450059.382 (d) from McArthur et al. 2010 (NASA
  Exoplanet Archive `ps` table, read 2026-12-01). Check before freezing: with P_c = 241.201 d, McArthur's and
  Wright et al. 2009's periastron times of c agree to 1.4 d over 18 cycles. **Sensitivity (reported only):**
  McArthur et al.'s own P and e.
* **Fit.** Weighted least squares; if the reduced chi^2 exceeds 1, a jitter is added in quadrature until it is 1.
  Uncertainties from 4,000 draws (seed 20261202) of the Thiele-Innes constants from the fitted covariance.
* **Gates (else UNGRADABLE).** At least 20 transits. The fitted parallax must be within 3 mas of the DR3 value
  74.19 mas (absolute abscissae) or within 3 mas of zero (abscissae given as residuals of a 5-parameter solution;
  the orbit constants are then unchanged by construction).

## Frozen grades

Per planet, with R = a0 / a0_FGS, where a0_FGS is the photocentre semi-major axis predicted by the FGS true mass
(1.39 mas for d, 0.62 mas for c; an edge-on orbit with the radial-velocity minimum mass gives R = 0.42 for d and
0.14 for c), and detection = delta chi^2 >= 30 when the planet's four constants are added (about 5 sigma for 4
degrees of freedom):

* **FGS_REFUTED** if R(97.5th percentile) < 0.60, or the orbit is detected and R(2.5th percentile) > 1.67.
* **FGS_SUPPORTED** if the orbit is detected and 0.70 <= R(median) <= 1.43.
* **INCONCLUSIVE** otherwise.

Headline as v0.8.0 (FGS_SUPPORTED or FGS_REFUTED if both planets agree, MIXED if they disagree, INCONCLUSIVE
otherwise). **Mutual inclination** (only if both orbits are detected): astrometry fixes each node only modulo 180
deg, so the two allowed values are computed for every draw and sorted into a lower and an upper branch; their
medians are graded with the v0.8.0 rule: one within 10 deg of 29.917 MUTUAL_CONSISTENT, both more than 20 deg away
MUTUAL_INCONSISTENT, else MUTUAL_INCONCLUSIVE. Reported, never graded: the fitted inclinations, nodes, arguments of
periastron (to compare with the radial-velocity ones), true masses, star parameters, jitter, every download
attempt, and the same fit with McArthur et al.'s ephemeris.

## What the tests check

`test_eafit.py` simulates per-CCD epoch astrometry (150 transits, 0.03 mas per transit) with the FGS geometry and
recovers R = 1, both orbits and the 29.2 deg branch (FGS_SUPPORTED, MUTUAL_CONSISTENT); forced misses: edge-on
orbits with the minimum masses (both FGS_REFUTED, MUTUAL_INCONSISTENT), no planet signal (FGS_REFUTED by upper
limit, mutual UNGRADED), a wrong parallax and too few transits (UNGRADABLE); extra noise is absorbed by the jitter;
time, angle, file-format and flag handling. `test_job_ea.py` runs the job end to end on a fake TAP service and a
fake DataLink zip, with no network.

## What we had seen before freezing

No Gaia DR4 data of any kind. The DR4 epoch-astrometry layout (per-CCD rows with along-scan centroid, its error,
scan angle, along-scan parallax factor and `used_by_agis_al`) is taken from the DR4 prerelease descriptions in
arXiv:2611.41873 and arXiv:2611.06915; the exact column names were not public, hence the automatic recognition.

## Limits

Gaia's calibration of stars as bright as G = 4 is less complete than for fainter stars; the jitter term and the
parallax gate are the guard against that, and a failed gate is reported as UNGRADABLE, not as a result. The
radial-velocity ephemeris is fixed, not fitted; its timing uncertainty (about 1 d for c and 5 d for d at the DR4
epoch) is small next to the periods. Host mass 1.31 M_sun as McArthur et al. The companions are treated as dark.
Made with AI agents; no human expert has checked it.

## Credit

McArthur, Benedict, Martioli, Barnes, Korzennik, Nelan & Butler 2010 (ApJ 715, 1203); Harada et al. 2025, Wright
et al. 2009 and the radial-velocity surveys of upsilon Andromedae; Barnes et al. 2011 (arXiv:1011.2216); Deitrick
et al. 2015 (arXiv:1411.1059); the DR4 epoch-astrometry descriptions of arXiv:2611.41873 and arXiv:2611.06915;
the NASA Exoplanet Archive; the Gaia Collaboration and DPAC.
