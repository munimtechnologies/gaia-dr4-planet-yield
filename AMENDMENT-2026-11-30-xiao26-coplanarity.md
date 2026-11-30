# Amendment v0.5.0: do Gaia DR4 orbits confirm how tilted outer giants are in transiting systems (Xiao et al. 2026)?

Frozen 2026-11-30 (about 20:00 UTC), before any Gaia DR4 table is public (release 2026-12-02, 11:00 UTC), by AI
agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.
This amendment adds a fifth test. The planet (v0.1.0), brown-dwarf (v0.2.0), Feng-mass (v0.3.0) and outer-giant
(v0.4.0) rules are unchanged.

## Question

Are planetary systems flat? Xiao, Teng, Huang, Feng, Lai, Dai and Liu ("Transiting Planetary Systems with Distant
Giant Companions Remain Moderately Coplanar", arXiv:2609.01377, accepted to ApJL) combined radial velocities with
the Hipparcos-Gaia proper-motion difference for 19 systems that have a transiting inner planet and an outer giant.
Table 4 gives each outer giant's orbital inclination I and the minimum mutual inclination dI = |90 deg - I| (the
transiting planet is taken as edge-on). Their population fit is a Rayleigh distribution of dI with scale
**sigma = 15.8 (+2.8/-2.6) deg**, strongly preferred over isotropic orbits (delta ln Z = 5.45). They write that
Gaia DR4 astrometry "will enable more robust population-level studies"; they do not predict DR4 results.

We checked by hand on 2026-11-30 (Gaia@AIP, `gaiadr3.gaia_source`): **none of the 19 hosts has a Gaia DR3
non-single-star solution** (`non_single_star = 0` for all 19). DR4 brings 66 months of Gaia epoch astrometry,
long enough to fit full orbits for the ten giants with periods under about 2,200 days. **We ask: where DR4 fits an
astrometric orbit to the outer giant, does its inclination agree with Xiao et al.'s, and do DR4's own inclinations
favour flat systems over random ones?**

If they agree, the RV + Hipparcos-Gaia method that most published mutual inclinations rest on passes its first
direct test, and DR4 alone starts to show that planetary systems with cold giants are flat. If they disagree, the
published 3D architectures of these systems, and the coplanarity result built on them, need revisiting.

## Sample (frozen)

`xiao26_sample.csv`: the 19 planetary outer companions of Table 4 (the three stellar companions 55 Cnc B,
Kepler-407 B and WASP-8 B are excluded, as in the paper). Period, mass, semi-major axis, I and dI with their
upper and lower errors were read twice, independently, from the arXiv HTML (v1); the two reads agree on every
value. Gaia DR3 source_id comes from the NASA Exoplanet Archive (`pscomppars.gaia_dr3_id`), confirmed against
`gaiadr3.gaia_source` (G magnitude and parallax match the archive for all 19). Every row satisfies dI = |90 - I|.
Table 4 and Appendix F differ on two error bars (pi Men dI +2.8/-3.2 in Table 4 vs +7.4/-6.3 in the appendix;
HD 73344 lower error 18 vs 13); we use Table 4 as printed and report pi Men with the appendix errors as a
sensitivity.

## Matching (frozen)

DR3 source_id -> DR4 source through any DR4 table with a `dr3_source_id` column (the DR3 id itself is also
tried). All DR4 astrometric orbits for the source (`nss_two_body_orbit` and any `_supp` or multiple-orbit table;
type containing "orbital" or "astrospectro") are read; the one whose period is closest to Xiao's is used, and it
is the outer giant only if |P_DR4 - P_Xiao| <= max(0.25 P_Xiao, 3 sigma_P_DR4). Otherwise the system is
OTHER_PERIOD (reported, not graded); no astrometric orbit is NO_ORBIT.

## H1: per-system inclination (primary)

* Inclination from the DR4 Thiele-Innes elements (A, B, F, G), as in the v0.3.0 Feng test; dI_DR4 = |90 - I_DR4|.
  dI does not depend on whether a catalogue counts I or 180 - I, so a sign-convention difference between DR4 and
  the paper cannot change a grade.
* sigma(dI_DR4): half-width of the 16-84% interval of dI from 4,000 independent Gaussian draws of A, B, F, G with
  their DR4 errors (seed 20261130; correlations ignored), floored at 1 deg; 10 deg if DR4 gives no errors.
* z = (dI_DR4 - dI_Xiao) / sqrt(s_X^2 + sigma(dI_DR4)^2), with s_X Xiao's upper error if dI_DR4 is larger, lower
  error otherwise. **|z| <= 2 CONSISTENT, <= 3 TENSION, else INCONSISTENT.**

## H2: does the set hold?

k = number of graded systems with |z| > 2, against 4.55% expected if the posteriors are right. One-sided binomial
p: **p < 0.01 XIAO_INCLINATIONS_FAIL; p < 0.05 XIAO_INCLINATIONS_STRAINED; else XIAO_INCLINATIONS_HOLD.** Fewer
than 3 graded systems: TOO_FEW_TO_GRADE.

## H3: flat or random, from DR4 alone

Bayes factor of the DR4 dI values (each smeared by its sigma) under Rayleigh(15.8 deg) against isotropic orbits
(dI density cos dI). **ln B >= ln 10: COPLANAR_FAVOURED; ln B <= -ln 10: ISOTROPIC_FAVOURED; else
INCONCLUSIVE.** At least 3 graded systems. Isotropic orbits are themselves mostly near edge-on (dI below 30 deg
half the time), so a handful of systems can only decide this if they are strongly tilted or very flat.

## H4: true masses (secondary)

Companion mass from the DR4 photocentre orbit, DR4 parallax and period, and the host mass implied by Xiao's own
a and P (a^3/P^2 - m), as in v0.3.0; dark companion. ln(m_DR4/m_Xiao) over sqrt(s_X^2 + s_DR4^2), floored at
0.10; same 2 / 3 sigma grades, counted.

## What DR4 can see (computed before the release, for the record)

Photocentre semi-major axis a0 at Xiao's medians (dark companion) and period:

| Companion | P (d) | a0 (mas) | G | Orbit expected in DR4? |
|---|---|---|---|---|
| HD 39091 b (pi Men) | 2,089 | 1.86 | 5.5 | yes |
| HD 50554 b | 1,223 | 0.33 | 6.7 | yes |
| WASP-81 c | 1,297 | 0.36 | 12.3 | likely |
| TOI-969 c | 804 | 0.25 | 11.3 | likely |
| HD 219134 h | 2,212 | 0.23 | 5.2 | possible (period at the baseline) |
| TOI-2537 c | 1,886 | 0.16 | 12.7 | possible |
| Kepler-407 c | 2,097 | 0.13 | 12.5 | possible |
| TOI-1736 c | 570 | 0.12 | 8.8 | possible |
| Kepler-94 c | 816 | 0.10 | 12.8 | marginal |
| TOI-2295 c | 966 | 0.08 | 9.5 | marginal |

The other nine (P 2,862-9,608 d) are longer than the DR4 baseline; any orbit DR4 gives them is graded by the same
rule if the period matches.

## Controls

* `test_xiaograde.py`: Thiele-Innes round trips at four inclinations (including retrograde and near face-on); a
  synthetic pi Men orbit at Xiao's I recovered as CONSISTENT with 11.39 M_J; the same at 180 - I (convention
  check); forced misses (edge-on pi Men -> INCONSISTENT; 4x orbit -> mass INCONSISTENT; five 5-sigma misses ->
  FAIL; four strongly tilted systems -> ISOTROPIC_FAVOURED); period matching; both density functions integrate
  to 1; the frozen sample.
* DR3 check before freezing: no host has a DR3 NSS solution, so every DR4 orbit is new.
* If DR4 tables are named or shaped differently, the same rule is applied to the equivalent tables and the
  mapping is written down before any orbit is read.
* By hand on release day if the compute queue is stuck: one `IN (...)` query of the 19 DR3 ids through the DR4
  neighbourhood table into the orbit table(s); grading by the frozen functions, labelled "by hand, same frozen
  rule" if no shell is available.

## Our own expectation (for the record, not graded)

DR4 orbits for 4-7 of the 19. H1 CONSISTENT for most; H2 XIAO_INCLINATIONS_HOLD; H3 INCONCLUSIVE (too few systems,
and pi Men's 33 deg is about equally likely under both models); H4 CONSISTENT for most.

## Overlap and independence

The Hipparcos-Gaia difference uses Gaia DR3 proper motions, which come from part of the same Gaia data DR4 fits.
DR4's orbit uses the epoch astrometry and no radial velocities, so it is an independent measurement of I, not a
fully independent dataset. Some of the companions may also be in the Feng et al. 2022 sample graded in v0.3.0
(Fabo Feng is a co-author of both papers); both grades are reported, and neither changes the other's rules.

## Credit

The inclinations and the coplanarity result are the work of G.-Y. Xiao, H.-Y. Teng, X. Huang, F. Feng, D. Lai,
F. Dai and Y.-J. Liu (arXiv:2609.01377). Espinoza-Retamal, Zhu and Petrovich (AJ 2023, arXiv:2309.08665) showed
how Gaia astrometry could tell dynamically cold from hot systems of this kind. Gaia DR3 and DR4 are the work of
ESA's Gaia mission and DPAC; host data from the NASA Exoplanet Archive.
