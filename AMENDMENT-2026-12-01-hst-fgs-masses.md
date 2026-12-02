# Amendment (v0.8.0): do Hubble's face-on planet orbits survive Gaia DR4?

Frozen 2026-12-01 (about 21:00 UTC), before any Gaia DR4 table is public (the archive opens 2026-12-02 11:00 UTC),
by AI agents working in the name of MV2, Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text CC BY 4.0.
Grader: `fgsgrade.py`; release-day job: `job_fgs.py`; targets: `fgs_targets.csv`; tests: `test_fgsgrade.py`,
`test_job_fgs.py`. No earlier rule in this repository changes.

Filing log (dated, nothing in the rules changed): the first commit attempt (2026-12-01 19:46 UTC) was stopped by our
own publish step because the test run did not have the helper modules `job_fgs.py` imports (`dr4tables.py`,
`job_hg.py` and theirs). It was re-filed on 2026-12-01 at about 23:50 UTC, still before Gaia DR4, in two commits:
the rules, grader, targets and grader tests first (v0.8.0), then the release-day job and its end-to-end test
(v0.8.1). The text and numbers below are the ones written at 21:00 UTC.

## Question

In 2010 McArthur and colleagues combined Hubble Space Telescope Fine Guidance Sensor (HST/FGS) astrometry with
radial velocities for upsilon Andromedae (ApJ 715, 1203). They reported that planets c and d orbit nearly face-on
(i_c = 7.868 +- 1.003 deg, i_d = 23.758 +- 1.316 deg), so their true masses are 13.98 and 10.25 Jupiter masses,
about 7 and 2.4 times their minimum masses, and that the two orbits are tilted 29.917 +- 1 deg to each other: the
first measured mutual inclination of two exoplanet orbits. That result has been used ever since (Barnes et al.
2011, arXiv:1011.2216; Deitrick et al. 2015, arXiv:1411.1059, who found only 10 of 1,000 configurations stable
for 100 Myr). As far as our searches show (`notes/scoop-check-2026-12-01-fgs.md`), no Gaia or Hipparcos-Gaia
analysis has tested it.

If McArthur et al. are right, Gaia's photocentre orbit of upsilon And is about 1.39 mas for d (P = 1,281.5 d) and
0.62 mas for c (P = 240.9 d), large for Gaia. If the orbits are far from face-on, the photocentre orbits shrink
towards the edge-on minimum that the radial velocities allow, 0.59 and 0.088 mas. Gaia DR4 (66 months, about
2,000 days) covers 1.6 periods of d and 8 of c. We ask:

1. **Size test (primary), per companion:** R = a0(DR4) / a0(FGS), where a0(FGS) is the photocentre semi-major axis
   the FGS true mass predicts at the DR4 parallax for a dark companion around the FGS host mass:
   0.70 <= R <= 1.43 FGS_SUPPORTED; R < 0.60 or R > 1.67 FGS_REFUTED; else INCONCLUSIVE.
2. **Mutual inclination (c and d):** if DR4 gives astrometric orbits for both, the two mutual inclinations allowed by
   the 180-degree node ambiguity of astrometry: one within 10 deg of 29.917 MUTUAL_CONSISTENT; both more than 20 deg
   away MUTUAL_INCONSISTENT; else MUTUAL_INCONCLUSIVE. (The mutual inclination does not depend on the sign
   conventions of the two instruments; the test checks this.)
3. **Per system headline:** FGS_SUPPORTED or FGS_REFUTED if every graded companion agrees; MIXED if they disagree;
   INCONCLUSIVE otherwise; NO_DR4_ORBIT if none is graded.

Also graded under the same rules, with lower stakes:
* **HD 202206 B and c** (Benedict & Harrison 2017, AJ 153, 258; arXiv:1705.00659): FGS gave i_B = 10.9 deg and a
  0.089 M_sun star for B, 17.9 M_J for c, mutual inclination 6 +- 2 deg. A 2026 paper (arXiv:2607.04396, A&A) has
  already shown with Gaia DR3 and Hipparcos constraints that inclinations <= 15 deg are strongly disfavoured
  (about 51 deg; 21.6 and 3.1 M_J). This is a check of the method on a case we expect to come out FGS_REFUTED,
  not a new claim.
* **HD 128311 c** (McArthur et al. 2014, i = 55.95 +- 14.55 deg, 3.789 M_J): low leverage, because an edge-on orbit
  gives R = 0.82, inside the supported band. Reported for completeness.

Reported, never graded: the DR4 inclination folded to 0-90 deg next to the FGS value, the true mass implied by the
DR4 orbit, every DR4 orbit and acceleration row of the three stars, and DPAC's own exoplanet tables for them.

## Matching and tables

The DR3 source of each host (`fgs_targets.csv`) maps to its nearest DR4 neighbour in `dr3_neighbourhood`
(v0.6.0 rule). Every orbit table is read: `nss_two_body_orbit`, `nss_multiple_orbits` and their `_supp` tables;
multiple-orbit rows are split into orbits (`dr4tables.components`; ESA's draft data model puts the second orbit in
columns with suffix 2). Column names go through the v0.7.0 adapter (`solution_type` -> `nss_solution_type`). A
companion is matched to the astrometric orbit (solution type containing "orbital" or "astrospectro") whose period
is closest to its own, if within max(20%, 3 sigma). Each orbit's own parallax is used, the DR3 parallax only if
it is missing. If no astrometric orbit matches, the companion is NO_ORBIT or OTHER_PERIOD and is not graded:
upsilon And has G = 3.97 and Gaia's processing of very bright stars is less complete, so a missing orbit is not
evidence either way. In that case we report the DR4 acceleration rows and say plainly that DR4 did not settle it.

## What we had seen before freezing

Gaia DR3 (read 2026-12-01 at Gaia@AIP, not graded): upsilon And (DR3 348020482735930112) has a 6-parameter
solution, RUWE 7.25, astrometric excess noise 1.21 mas (significance 2,365), 12 visibility periods,
non_single_star 0; DR3 published no orbit or acceleration for it. Such numbers are common for stars this bright,
so DR3 does not decide the question. HD 202206 (DR3 6832155218215202944): RUWE 1.03, excess noise 0.14 mas,
non_single_star 0. Nothing from DR4 has been seen; it is not public.

## Our expectation (for the record, not part of the grade)

Uncertain. We lean towards FGS_REFUTED for upsilon And d (about 55%), because the only other FGS face-on solution
of this kind that has been re-tested with Gaia, HD 202206, did not survive; but a 1.4 mas orbit is exactly what
Gaia would see, and Deitrick et al. found stable configurations near the FGS solution.

## Limits

The FGS host masses are used as published (1.31, 1.07/1.16, 0.828 M_sun); a 10% host-mass error moves R by about
7%, well inside the bands. The companions are treated as dark, which holds for planets and for an M6 dwarf next to
a G8 star. Gaia DR4 also publishes epoch astrometry for every source; a direct joint fit of the epochs and the
radial velocities would be stronger than this test and is not part of it. Made with AI agents; no human expert
has checked it.

## Credit

McArthur, Benedict, Martioli, Barnes, Korzennik, Nelan & Butler 2010 (ApJ 715, 1203); Barnes et al. 2011
(arXiv:1011.2216); Deitrick et al. 2015 (arXiv:1411.1059); Benedict & Harrison 2017 (arXiv:1705.00659); McArthur
et al. 2014; the HD 202206 study arXiv:2607.04396; the NASA Exoplanet Archive; the Gaia Collaboration and DPAC.
