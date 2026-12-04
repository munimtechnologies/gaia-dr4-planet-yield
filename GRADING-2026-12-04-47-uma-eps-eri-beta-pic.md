# Grading, 4 December 2026: 47 UMa b, epsilon Eridani b and beta Pictoris b/c from Gaia DR4 epoch astrometry

MV2, Munim, Inc. (mv2@munimtech.com). CC BY 4.0. Graded by AI agents working in MV2's name; not checked by a human
expert. Hand checks: `test_grading_2026_12_04.py`.

## Provenance

The three pre-registered jobs ran on MV2's Inspiron machine on 4 December 2026 (02:05-02:13 UTC), from a fresh clone
of this repository at commit 88b829a (3 Dec 22:33:53 UTC, release v0.19.0). That commit is the one that made the
47 UMa pre-registration public. Each job ran its own unit tests and then its public code, unchanged:

| Job | Code, rules | Data read | Results |
|---|---|---|---|
| 47 UMa b | `umab_ea.py` v0.19.0, PREREG-2026-12-03-47-uma-b-epoch-mass.md | 4 Dec 02:08 UTC | `results/umab-ea-2026-12-04/` |
| eps Eri b | `epseri_ea.py` v0.18.0, PREREG-2026-12-03-eps-eri-b-epoch-mass.md | 4 Dec 02:05 UTC | `results/epseri-ea-2026-12-04/` |
| beta Pic b, c | `betapic_ea.py` v0.15.0, PREREG-2026-12-02-beta-pic-epoch-masses.md | 4 Dec | `results/betapic-ea-2026-12-04/` |

Each test suite ends by printing a JSON line from its own synthetic fixture. Those lines, not the real runs, are why
`*_tests.txt` disagrees with the `.log` files; the real results are the logs and the JSON files.

## 47 UMa b: MEASURED, 2.36 +- 0.30 M_J at i = 66 +- 8 deg (independent check; DPAC's catalogue has it first)

ESA DataLink gave 87 rows, 637 CCD observations kept (233 not used by AGIS), and 72 transits. Gates passed: fitted
parallax 72.011 mas. The four constants lower chi^2 by **68.8** (line: 30). a0 = 0.332 mas (16-84%: 0.289-0.373),
folded inclination **65.9 +- 8.3 deg**, mass **2.36 +- 0.30 M_J** (95%: 1.78-2.96). The RV check is CONSISTENT
(m sin i from DR4 2.15 +- 0.31 against 2.438 +- 0.085, z = -0.89), and the nature is PLANET. The Zucker & Mazeh
(2001) limit holds, and the result is 2.8 deg from Han et al.'s 63.1 deg. Reported-only variants agree:
acceleration 2.13 M_J (delta chi^2 56), the Gregory & Fischer ephemeris 2.33 (68.7), single-CCD points 2.41 (81.0).
Planet c's period alone is not detected (22.1).

**Credit, plainly.** DPAC published an orbit for this star before we froze our test, and we had not looked. The DR4
bright-star supplementary table `gaiadr4.nss_two_body_orbit_supp` has two solutions for source 777254360337133312
(read through the ESA archive on 4 December). The `Orbital` one has P = 1164 +- 65 d, a0 = 0.318 +- 0.044 mas,
i = 64.9 +- 8.9 deg and Omega = 111.4 +- 9.3 deg. `gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0` lists
m2_dark = 2.26 (strict sample, not gold), and `gaiadr4.gaia_exoplanet_candidates` lists the star as Gaia-ASOI-07505.
So the first Gaia orbit and mass of 47 UMa b are DPAC's, from 2 December. Our PREREG said "No ... supplementary-table
row ... for 47 UMa has been seen"; that was true, but we should have looked, and the pre-registration's "first true
mass" framing is withdrawn. What this run adds: a fit frozen in public, with the RV period fixed instead of free, that
agrees with DPAC's orbit (a0 z = +0.24, inclination z = +0.08, node 116.8 against 111.4 deg). It is a second, nearly
independent path to the same answer. CLS-Gaia II (Handley et al. 2026, arXiv:2612.06266) dropped HD 95128 because of
poor astrometric fit quality in their joint fit; we see no such problem (jitter 0.117 mas against a median error of
0.111 mas). No article: restating a catalogue row with an independent check does not meet the site's "first" rule.

## eps Eri b: REFUTED under the frozen rule, but not robust (DPAC first: Kervella et al. 2026)

67 transits. delta chi^2 = 210.6, a0 = 1.76 +- 0.12 mas, folded inclination 63 +- 12 deg, mass **1.39 +- 0.10 M_J**.
The frozen rule compares this with Llop-Sayson et al. (2026): 0.913 +- 0.044 M_J, z = +4.4, INCONSISTENT, headline
REFUTED. Against Thompson et al. (2025) it is TENSION (z = +2.8); against Benedict et al. (2006) the mass is consistent
and the inclination in tension.

We do not stand behind that headline, for two reasons. (1) The reported-only fit with acceleration terms **does not
detect the planet** (delta chi^2 9.0, mass 1.53 M_J). The 7.3-year orbit is longer than DR4's 5-year baseline, so
the orbit trades off against proper motion and acceleration, and our 0.10 M_J error is far too optimistic for that
reason. (2) Gaia Collaboration, Kervella et al. (2026, arXiv:2612.03619, Sect. 5.3) fitted the same star with the
period free and the parallax fixed: a0 = 1.66 +- 0.34 mas, P = 2820 +- 380 d, i = 46 +- 6 deg, M2 = 1.20 +- 0.27 M_J.
They found Llop-Sayson's mass only 1 sigma lower. Our mass agrees with theirs (z = +0.65), and our inclination is
1.3 sigma steeper. The first DR4 mass of eps Eri b is DPAC's (noted 3 December). Our result is a second fit that
agrees with Kervella's mass and is less conservative about the error. It does not refute Llop-Sayson et al.

## beta Pic: c CONSISTENT with GRAVITY + RV; b NOT_DETECTED (headline bar not met)

76 transits (gate 50), parallax 51.328 mas, jitter 0.34 mas. Planet c: k/sigma = 6.26 (line 5), **9.0 +- 1.5 M_J**,
z = +0.07 against GRAVITY + RV (8.89 +- 0.75): CONSISTENT. Planet b: k/sigma = 1.18, NOT_DETECTED, so "Gaia DR4 weighs
beta Pic b" is not claimed. Over 66 months b's 23.5-year orbit is nearly a straight line, as our pre-registration
warned. DPAC showed c's DR4 orbit first (Sahlmann et al. 2026, arXiv:2612.02820; credited 3 December). Our c mass is
an independent epoch-astrometry value with GRAVITY's geometry fixed.

## What this changes

All three engines reproduce DPAC or Kervella values on real DR4 data where those exist (47 UMa b a0 to 0.24 sigma,
eps Eri b mass to 0.65 sigma, beta Pic c mass agrees with GRAVITY). That is the validation the next step needs:
PREREG-2026-12-04-rv-planet-true-masses.md applies the same fixed-ephemeris fit to every known RV giant large enough
for Gaia. Its headline counts only planets with no DPAC orbit at all, and its own controls (DPAC agreement, null
periods) must pass first.

## Related independent work posted 3 December (arXiv listing of 4 December)

Lammers, Espinoza-Retamal & Winn (arXiv:2612.06296) fit DR4 epoch astrometry with published RVs for 34 giant-planet
pairs. For upsilon Andromedae they find i_c = 92 (+24/-29) and i_d = 102 (+7/-8) deg and state that Gaia conflicts
with the HST mutual inclination of McArthur et al. at more than 5 sigma. That is the same conclusion as our
pre-registered grade, which was public in release v0.17.0 at 05:36 UTC on 3 December, about 13 hours before their
submission (18:57 UTC). Theirs is the peer-facing paper; we credit it as independent confirmation.
