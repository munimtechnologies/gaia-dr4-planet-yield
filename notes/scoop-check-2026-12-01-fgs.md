# Scoop check, 2026-12-01 (before freezing v0.8.0)

Question: has anyone tested the HST/FGS face-on solution of upsilon Andromedae c and d (McArthur et al. 2010,
ApJ 715, 1203: i_c 7.868 deg, i_d 23.758 deg, 13.98 and 10.25 M_J, mutual inclination 29.917 deg) with Gaia or
Hipparcos-Gaia astrometry, or pre-registered a Gaia DR4 test of it?

Searches (all 2026-12-01, about 19:40-20:40 UTC):
* arXiv API `all:"upsilon Andromedae"`, newest first: 47 results; the newest 15 read (to arXiv:2610.23850, Hasler
  et al. 2026). None measures c or d with Gaia or Hipparcos-Gaia. Closest: Deitrick et al. 2015 (arXiv:1411.1059;
  uses the FGS solution, stability of b), Gardner et al. 2025 (arXiv:2510.16105; CHARA non-detection of b),
  Piskorz et al. 2017 (arXiv:1707.01534; b's mass from Keck spectroscopy).
* arXiv API `ti:"Andromedae" AND au:McArthur`: arXiv:1411.1059 and arXiv:1011.2216 (Barnes et al. 2011); both
  take the FGS solution as given.
* Web: "upsilon Andromedae c d true mass Hipparcos Gaia proper motion anomaly McArthur inclination test"; "ups
  And Gaia Hipparcos astrometry true mass planet d inclination 2023-2026 HGCA". Only the FGS paper, its dynamical
  follow-ups, Mazeh et al. 1999 (Hipparcos, d ~10 M_J), encyclopaedia pages. No Gaia or HGCA test found.
* NASA Exoplanet Archive `ps` table for ups And (22 rows): only McArthur et al. 2010 gives true masses for c and d;
  Rosenthal et al. 2021, Harada et al. 2025, Curiel et al. 2011 and others give minimum masses only.
* `feng22_sample.csv` of this repository (Feng et al. 2022, 44 companions) does not include ups And.

HD 202206: already tested. "Dynamical analysis of the 5:1 mean-motion resonance of the HD 202206 system"
(arXiv:2607.04396; A&A, July 2026) used Gaia DR3 and Hipparcos and found inclinations <= 15 deg strongly
disfavoured (about 51 deg). It is included only as a check of the method; no new claim is made for it.

Risk: DPAC's DR4 exoplanet validation papers may compare DR4 orbits with HST/FGS results. Re-check arXiv
(`all:"upsilon Andromedae"`, `all:"Fine Guidance Sensor" AND all:Gaia`) and DPAC's DR4 papers before any article.
