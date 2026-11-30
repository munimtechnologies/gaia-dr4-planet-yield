# Amendment v0.4.0: does Gaia DR4 confirm the 29 outer giant-planet candidates of Do Ó et al. 2026?

Frozen 2026-11-30 (about 15:00 UTC), before any Gaia DR4 table is public (release 2026-12-02, 11:00 UTC), by AI
agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.
This amendment adds a fourth test. The planet (v0.1.0), brown-dwarf (v0.2.0) and Feng-mass (v0.3.0) rules are
unchanged.

## Question

Do Ó, Thompson, Blakely, Sanghi, Xuan, Mawet and colleagues ("Astrometric Evidence for Outer Giant Planets in
Known Exoplanet Systems", arXiv:2609.37160, 29 September 2026) fitted Hipparcos, Gaia DR2 and Gaia DR3 astrometry
jointly (the G23H catalogue) for 170 known exoplanet hosts. They kept 29 systems where an additional companion of
0.3-13 M_J is favoured (P(companion) > 0.75) and every known planet lies outside the candidate's 95% posterior
region. They call these "high priority targets for ... joint orbit analysis with Gaia DR4". Several are among
the Sun's nearest neighbours: GJ 887 (3.3 pc), Kapteyn's Star (3.9 pc), GJ 674, GJ 682, HD 20794 (82 Eri, 6.0 pc)
and GJ 514. Eight have radial-velocity trends in the literature.

We checked by hand on 2026-11-30 (Gaia@AIP, `gaiadr3.gaia_source`): **none of the 29 has a Gaia DR3
non-single-star solution** (`non_single_star = 0` for all 29). The evidence so far comes from comparing
proper motions across 25 years of missions. Gaia DR4 brings 66 months of Gaia epoch astrometry, independent of
Hipparcos. **We ask: does DR4, on its own data, flag these stars as accelerating or orbiting much more often
than matched stars that DR3 also left as single, and does it resolve the sharpest candidate, HIP 5763?**

If DR4 confirms most of them, that is the first independent Gaia confirmation of a set of hidden outer giants,
some of them around the Sun's nearest neighbours. If DR4 flags no more of them than matched stars, the
Hipparcos-Gaia method is producing false candidates at this signal level, and that matters for every target
list built the same way.

## Sample (frozen)

`doo26_candidates.csv`: all 29 rows of Do Ó et al. 2026 Table 1. The posterior medians and 16-84% intervals of
mass and semi-major axis and the G23H host masses were read twice, independently, from the arXiv HTML (v1), and
the two reads agree on every value. Gaia DR3 source_id, G, parallax and RUWE come from
`gaiadr3.hipparcos2_best_neighbour` joined to `gaiadr3.gaia_source` (28 stars). HD 20794 (HIP 15510) is missing
from the best-neighbour table, so we used a cone search (0.05 deg, G < 6). It returns one source,
4847957293278177024, with G = 4.06 and parallax 165.52 mas (6.04 pc, as in the paper). Every parallax matches the
distance the paper gives where one is quoted. `rv_trend = 1` marks the paper's eight systems with reported
RV trends.

The paper's abstract says every candidate has a median semi-major axis above 8.4 au, but Table 1 has smaller
medians (HIP 5763 at 2.5 au, GJ 674 at 3.3 au, HD 177565 at 4.1 au and others). We use Table 1 as printed.

## Matching (frozen)

DR3 source_id -> DR4 source through any DR4 table with a `dr3_source_id` column (the DR3 id itself is also
tried). Every DR4 row for the source in the acceleration table(s) (`nss_acceleration_astro` or whatever DR4
names its acceleration solutions, including `_supp` tables) and in `nss_two_body_orbit` (and its `_supp` and
any multiple-orbit table) is read.

## H1: confirmation rate against a matched base rate (primary)

* **Flag (frozen rule, `doograde.is_flagged`):** a star is flagged if DR4 gives it any acceleration solution
  (solution type containing "acceleration"), or any astrometric orbit (type containing "orbital" or
  "astrospectro"). An orbit whose period is within 10% of a known planet's period (NASA Exoplanet Archive,
  read at grading time) counts as that planet and is excluded.
* **Control (frozen):** every DR4 source whose DR3 counterpart is in `gaiadr3.hipparcos2_best_neighbour`, with
  DR3 parallax > 10 mas, 4.0 <= DR3 G <= 11.5 and DR3 `non_single_star = 0` (the same pre-selection as the
  candidates: nearby Hipparcos stars that DR3 left as single). The 29 candidates are removed. Base rate r = flagged
  share by the same rule. The control is deliberately conservative: it includes ordinary stellar binaries.
* **Test:** k flagged among the n candidates found in DR4; one-sided binomial p = P(X >= k | n, r).
* **Grades:** n < 20 or control < 1,000 stars: UNGRADABLE. p < 0.01 and k >= 15: **DR4_CONFIRMS_MOST**;
  p < 0.01: **DR4_SUPPORTS_CANDIDATES**; p < 0.05: **DR4_WEAK_SUPPORT**; else **DR4_DOES_NOT_SUPPORT**.
* A flag shows that DR4 sees the star accelerating or orbiting. It does not by itself show that the companion
  is a planet, and the write-up will say so.

## H2: HIP 5763, the sharpest candidate

Table 1: M = 7.0 (+1.6/-1.3) M_J, a = 2.5 (+3.2/-0.7) au, host 0.75 M_sun (G23H; the text says 0.72, reported as
a sensitivity). At the medians, the period is about 1,660 d, inside DR4's baseline, and the photocentre orbit is
0.69 mas, far above Gaia's noise for a G = 9.4 star. DR3's RUWE is already 1.83 with no DR3 solution.
* If DR4 gives an astrometric orbit with P >= 200 d (the known planet b has P = 30.0 d), the one closest to
  1,660 d is used. The mass comes from the Thiele-Innes elements, DR4 parallax and period, and the 0.75 M_sun host,
  computed exactly as in the v0.3.0 Feng test (dark companion). sigma_ln = posterior half-width (1.45/7.0)
  combined in quadrature with the DR4 errors, floored at 0.10.
* |ln(m2/7.0)| <= 2 sigma: **CONSISTENT**; <= 3 sigma: **TENSION**; else **INCONSISTENT**. Reported: the DR4
  period, inclination and relative semi-major axis, and whether it lies inside the 68% interval 1.8-5.7 au.
* No such orbit but an acceleration solution: **ACCELERATION_ONLY**. Neither: **NOT_FLAGGED**.

## H3: does strength track the prediction?

For each candidate, the acceleration scale its posterior medians imply is g = G m / a^2, converted to angle with
the DR3 parallax: g = 4 pi^2 (m / M_sun) parallax / (a / au)^2 mas/yr^2 (for example about 0.13 for HD 20794,
0.30 for GJ 674, 0.020 for GJ 887 and 0.015 for Kapteyn's Star). Mann-Whitney U of g, flagged against unflagged,
with a one-sided permutation p (20,000 shuffles, seed 20261130). If either group has fewer than 3 stars:
NOT_TESTABLE. p < 0.05: **STRENGTH_TRACKS**, else **STRENGTH_DOES_NOT_TRACK**.

Reported, not graded: each candidate's DR4 RUWE, its acceleration values next to g, and the flag rate among the
eight systems with RV trends against the other 21.

## Controls

* `test_doograde.py`: hand-computed acceleration, period and orbit-size values; a synthetic HIP 5763 orbit
  recovered at 7.0 M_J; forced misses for H1, H2 and H3; the inner-planet exclusion; the frozen sample.
* DR3 check before freezing: no candidate has a DR3 NSS solution, so any DR4 flag is new.
* If the DR4 tables are named or shaped differently from DR3's, the same rule is applied to the equivalent
  tables and the mapping is written down before any count is read.
* Release-day procedure, by hand if the compute queue is still stuck: one `IN (...)` query of the 29 DR3 ids
  through the DR4 neighbourhood table into the acceleration and orbit tables, then two `COUNT(*)` queries for the
  control (all, flagged), labelled "by hand, same frozen rule".

## Our own expectation (for the record, not graded)

DR4_SUPPORTS_CANDIDATES with k around 8-12 (many candidates at 15-20 au give accelerations near DR4's limit),
H2 CONSISTENT, H3 STRENGTH_TRACKS.

## Credit

The candidates are the work of C. R. Do Ó, W. Thompson, D. Blakely, A. Sanghi, J. W. Xuan, D. Mawet and colleagues
(arXiv:2609.37160), built on the G23H joint Hipparcos-Gaia catalogue. HIP 5763 b was found by Paredes et al. 2021
(CHIRON). The RUWE excess of HIP 5763 was noted in arXiv:2411.06705. Gaia DR3 and DR4 are the work of ESA's
Gaia mission and DPAC.
