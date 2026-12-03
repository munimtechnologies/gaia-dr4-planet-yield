# Amendment 2026-12-03: the upsilon Andromedae epoch-astrometry fit, re-filed on Gaia DR4's DataLink service

gaia-dr4-planet-yield v0.16.0, written 2026-12-02 ~23:50 UTC to 2026-12-03 ~00:30 UTC, before any fit to the data.
Licence: Apache-2.0 (code), CC BY 4.0 (text). Made with AI agents working in MV2's name (MV2, Munim, Inc.,
mv2@munimtech.com); no human expert has checked it yet.

## What this is

AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md (v0.9.0) froze, the day before Gaia DR4 opened, a test of the
Hubble FGS orbits of upsilon Andromedae c and d (McArthur et al. 2010, ApJ 715, 1203) against Gaia DR4's own
per-transit positions. Its job (`job_ea.py`, `eafit.py`) never ran: it waited in our compute queue through release
day, and its download path, the ESA archive's TAP service, has answered "too many requests" to us since 11:55 UTC on
2 December. On 2 December we learned that ESA's DataLink service does serve each star's DR4 epoch astrometry as a
CSV, and we wrote and tested a standard-library fitter for it on beta Pictoris (`betapic_ea.py`, v0.15.0).

`upsand_ea.py` is that fitter pointed at upsilon Andromedae, carrying out the v0.9.0 rules. **Every grading rule of
v0.9.0 is unchanged.** This file lists what is replaced, what is new, and what we have seen of the data.

## Unchanged (v0.9.0, frozen 2026-12-01)

- Ephemeris fixed from radial velocities: c P = 241.201 d, e = 0.274; d P = 1281.40 d, e = 0.3139 (Harada et al.
  2025 via the NASA Exoplanet Archive); times of periastron 2449922.532 (c) and 2450059.382 (d) (McArthur et al.).
- Per-CCD rows not used by AGIS are dropped (unless that removes everything); the rest are combined per field-of-view
  transit by inverse variance. Model per transit: position, proper motion, acceleration, parallax (epoch J2017.5)
  plus four free Thiele-Innes constants for each of c and d. Weighted least squares; jitter added in quadrature until
  the reduced chi^2 is 1; uncertainties from 4,000 draws (seed 20261202) of the Thiele-Innes constants.
- Gates: at least 20 transits; fitted parallax within 3 mas of 74.19 mas (absolute abscissae) or of 0 (residuals),
  else UNGRADABLE. Residual abscissae give PROVISIONAL_RESIDUALS.
- Detection: delta chi^2 >= 30 when the planet's four constants are added.
- R = a0 / a0_FGS per planet. FGS_REFUTED if R(97.5th percentile) < 0.60, or detected and R(2.5th) > 1.67;
  FGS_SUPPORTED if detected and 0.70 <= R(median) <= 1.43; INCONCLUSIVE otherwise. Headline: FGS_SUPPORTED or
  FGS_REFUTED if both planets agree, MIXED if they disagree, INCONCLUSIVE otherwise.
- Mutual inclination only if both orbits are detected; both node branches computed for every draw and sorted into a
  lower and an upper branch; a branch median within 10 deg of 29.917 deg is MUTUAL_CONSISTENT, both more than 20 deg
  away MUTUAL_INCONSISTENT, else MUTUAL_INCONCLUSIVE.
- Host mass 1.31 M_sun; companions dark.

## Replaced or made precise (none changes a grade)

1. **Download.** ESA DataLink first (`RETRIEVAL_TYPE=EPOCH_ASTROMETRY`, `DATA_STRUCTURE=DATAMODEL_GAIA`, CSV, for
   source 348020482735930112), then the other DataLink structures, then the Gaia@ARI and ESA TAP epoch tables.
2. **Fitter.** `eafit.py` is replaced by the `betapic_ea.py` machinery (same linear model, verified on 2 December by
   hand-checked tests: Kepler at periastron and half period, Thiele-Innes hand cases, Campbell round trips, exact
   recovery of a synthetic signal). `upsand_ea.py` is self-contained.
3. **a0_FGS** is computed from Kepler's law with the frozen periods, the FGS masses (13.98 and 10.25 M_J), the host
   mass and the DR4 parallax 74.2501 mas: 0.6235 mas (c) and 1.3944 mas (d). v0.9.0 quoted 0.62 and 1.39 (DR3
   parallax). The change is 0.3 percent, far inside every threshold. Edge-on minimum-mass orbits give R = 0.142 (c)
   and 0.4237 (d), as v0.9.0 said (0.14, 0.42).
4. **Headline reading.** "Disagree" means one planet FGS_SUPPORTED and the other FGS_REFUTED (MIXED). One graded
   and one INCONCLUSIVE is INCONCLUSIVE. We state this now because the likely outcome (below) makes it matter.
5. **Sensitivity ephemeris.** v0.9.0 re-ran the fit with McArthur et al.'s own P and e, reported only. We use instead
   the archive's current default solution, Curiel et al. 2011 (c P = 241.258 d, e = 0.2596, T = 2450157.78;
   d P = 1276.46 d, e = 0.2987, T = 2451347.48), read 2 December. Also reported only: the fit without acceleration
   terms, d alone, and the fit on single-CCD observations. Checked by hand: the Curiel periastron times agree with the
   frozen ones to 0.025 (c) and 0.005 (d) of a period, so the two ephemerides predict the same phases over 2014-2020.

## What we know and have seen before this fit

- **Planet d is partly anticipated.** On 2 December (v0.11.0) we read DR4's own two-body solution for the star in
  `gaiadr4.nss_two_body_orbit_supp`: P = 1247 +- 87 d, a0 = 0.533 +- 0.066 mas, i = 100.4 +- 7.9 deg, and graded it
  FGS_REFUTED (R = 0.38) under the v0.8.0 catalogue rule. The epoch fit is an independent re-measurement with the
  period and eccentricity fixed and planet c modelled at the same time; we expect it to agree. **Planet c is the open
  test**: no DR4 orbit table has an entry at its 241-day period, and the FGS orbit (0.62 mas) is seven times larger
  than the edge-on minimum-mass orbit (0.09 mas), so the epoch data should separate them.
- **Of the epoch data itself** we fetched the DataLink CSV once through a web reader on 2 December ~23:45 UTC and
  saw: the same 37 columns as beta Pictoris; 69 transit rows; g_mag 3.966, agis_source_excess_noise 0.317 mas;
  10 transits with no CCD used by AGIS (astrometric arrays NaN) and the rest with 7-9 of 9 or 10 CCDs used; the first
  row's obs_time_tcb (1.6228e17 ns since J2010 = JD 2457075.8), scan angle (-77.40 deg), parallax factor (0.6028),
  first centroid (-163.36 mas, an unused CCD with the 2.06e8 sentinel error). We did not read any used centroid value
  and fitted nothing. About 59 usable transits with 15 parameters is comfortably above the 20-transit gate.

## What we expect (written before the fit)

d: FGS_REFUTED (about 85 percent), with a0 near 0.5 mas and an inclination near edge-on, as the catalogue orbit says;
the acceleration terms could widen its errors because 1281 days is 64 percent of the DR4 span. c: FGS_REFUTED about
65 percent (a tight orbit well below 0.62 mas, detected or not), INCONCLUSIVE about 30 percent (bright-star noise
at the 0.1-0.2 mas level per transit leaves R's upper bound above 0.60), FGS_SUPPORTED about 5 percent. So the most
likely headline is FGS_REFUTED (both) or INCONCLUSIVE (c inconclusive). The mutual inclination will most likely be
MUTUAL_UNGRADED (c not detected at delta chi^2 >= 30) or carry two branches; if c is detected near its minimum mass
the result would be the first measured mutual inclination of these two planets from a single instrument.

## Credit

McArthur, B. E., Benedict, G. F., Barnes, R., et al. 2010, ApJ 715, 1203 (the FGS orbits under test); Harada, C. K.,
et al. 2025 and Curiel, S., et al. 2011, A&A 525, A78 (radial-velocity ephemerides); Deitrick, R., et al. 2015, ApJ
798, 46; Barnes, R., et al. 2011; Wright, J. T., et al. 2009; the NASA Exoplanet Archive; Gaia Collaboration / DPAC
(Gaia DR4, the DataLink service and the `nss_two_body_orbit_supp` table).
