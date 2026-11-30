# Prior-work check, 2026-11-30 (about 10:00 UTC): has anyone tested Feng et al. 2022 masses against Gaia orbits?

Searches:

1. Web: `Feng 2022 "167 substellar companions" masses Gaia DR4 test inconsistent refuted`. Found individual
   disputes only: HD 28185 revisited (arXiv:2410.14218; Feng masses 4.6 to 24 sigma from other analyses, two
   claimed brown dwarfs already resolved as M dwarfs), arXiv:2303.12409 (HD 217786 b, HD 136118 b masses lower in
   Feng), arXiv:2409.16993 (HD 136118 b), and an RV follow-up of Gaia DR3 astrometric candidates
   (arXiv:2609.08590, not about Feng). No catalogue-wide test and nothing about DR4.
2. Web: `Hipparcos-Gaia astrometric acceleration companion masses compared with Gaia DR3 orbital solutions
   validation Feng 2022`. Closest: An, Brandt, Brandt & Venner 2025 (ApJS; arXiv:2508.08374), "Orbits and Masses for
   156 Companions ... and a Validation of Gaia Non-single-star Solutions": they check DR3 acceleration terms
   against their own fits (median offset 1.85 sigma). The three systems with full DR3 orbits are long-period and
   all three DR3 solutions are spurious. They do not test Feng's catalogue.
3. arXiv API: `abs:"Feng et al. 2022" OR (abs:Hipparcos AND abs:Gaia AND abs:DR4 AND abs:masses)`, newest 10 (to
   2611.31419, 2026-11-23). Pre-DR4 forecasts and joint RV-astrometry fits (e.g. 2610.02783 HD 65216 DR4 prospects;
   2609.37160 outer giants for DR4 follow-up). None pre-registers or performs a DR4 check of published masses.
4. Gaia DR3 by hand (Gaia@AIP TAP): of the 44 hosts with 1000-2200 d Feng companions, 4 have DR3 orbits
   (HD 81040, HD 111232, HD 162049, HD 175167), all OrbitalTargetedSearch[Validated], periods 713-899 d, 15-40% short
   of Feng's. So DR3 cannot test these masses; DR4 is the first chance.

Conclusion: no published or pre-registered test of Feng et al. 2022 masses against Gaia DR4 orbits was found.
Re-check right before publishing any result (arXiv au:Feng_F newest, DR4 DPAC exoplanet papers, which may compare
with literature masses; cite them and add only what they lack).
