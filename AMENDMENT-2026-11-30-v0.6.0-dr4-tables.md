# Amendment v0.6.0: read every Gaia DR4 orbit table, and run the three Hipparcos-Gaia tests as one job

Frozen 2026-11-30, written between about 23:20 and 24:00 UTC, before any Gaia DR4 table is public (the ESA archive
reopens with DR4 on 2026-12-02 at 11:00 UTC). By AI agents working in the name of MV2, Munim, Inc.
(mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.

**No grading rule changes.** The planet (v0.1.0) and brown-dwarf (v0.2.0) rules are untouched. For the Feng
masses (v0.3.0), the Do Ó outer giants (v0.4.0) and the Xiao inclinations (v0.5.0), every threshold, estimator,
sample and grade stays as frozen. This amendment changes only **which DR4 rows are read and how they are
matched**. It is written before any DR4 data exist, so it cannot be tuned to the outcome.

## Why

ESA's DR4 content page (https://www.cosmos.esa.int/web/gaia/dr4, last updated 14 September 2026, read on
2026-11-30) lists the archive tables. Besides `nss_two_body_orbit` (5,901,111 rows) and `nss_acceleration_astro`
(3,365,947), DR4 has:

* `nss_multiple_orbits` (16,681 rows): "solutions having more than two bodies". Delisle (arXiv:2611.22454)
  says it also holds two-body orbits with extra acceleration and jerk terms.
* Supplementary tables `nss_two_body_orbit_supp`, `nss_multiple_orbits_supp`, `nss_acceleration_astro_supp` and
  `nss_masses_supp`. These hold the bright-source solutions of the astrometric NSS pipelines, in the same data model
  as the main tables.
* `dr3_neighbourhood` (2,448,832,159 rows; columns `source_id`, `dr3_source_id`, `angular_distance`,
  `proper_motion_propagation`), with ESA's warning not to assume that a DR4 source with the same identifier is the
  same star. A DR3 source can have zero, one or several DR4 neighbours.
* DPAC's own exoplanet tables (performance-verification set): `gaia_exoplanet_candidates`,
  `rv_combined_orbital_solutions`, `rv_constrained_single_systems`, `rv_constrained_multiple_systems`.

The hosts in our three tests are bright nearby stars (G = 4 to 13), and many have several planets. Their DR4
orbits can therefore sit in a `_supp` table or in `nss_multiple_orbits`. The v0.3.0 job read
`nss_two_body_orbit` only. A companion whose orbit DR4 published in another table would then have been graded
NO_ORBIT, a false "DR4 did not see it". The v0.4.0 and v0.5.0 rules already said "any table" in words, but our
release-day queries listed only the two-body tables.

## What changes (frozen)

1. **Tables read.** Orbits: every table among `nss_two_body_orbit`, `nss_two_body_orbit_supp`,
   `nss_multiple_orbits`, `nss_multiple_orbits_supp` that exists in the release schema. Accelerations:
   `nss_acceleration_astro` and `nss_acceleration_astro_supp`. Masses (reported, as before): `nss_masses` and
   `nss_masses_supp`. A table that does not exist is skipped. A table whose query fails on both archives is listed
   with the grade.
2. **Multiple-orbit rows.** The DR4 data model has not been readable to us, so the column layout is unknown. Each
   row is split into orbits by `dr4tables.components`: plain column names (one orbit), a numeric suffix
   (`period_1`, `period1`, ...), or a numeric prefix (`orbit_1_period`, ...), up to six orbits. Error columns may
   be `<name>_error_<k>` or `<name>_<k>_error`. Parallax and solution type are shared by all orbits of a row. A
   component of a multiple-orbit table with all four Thiele-Innes elements is astrometric even if its solution-type
   string lacks "orbital". From there each component is graded exactly like a two-body orbit. The existing rules
   choose among several orbits: Feng and Xiao take the period closest to the published one, and Do Ó's H2 takes the
   closest P >= 200 d. The split actually found (`component_layout`) is written to the results. If DR4 uses a
   layout these patterns miss, we will say so, add the pattern, and label the re-run as such.
3. **DR3 -> DR4 matching.** Through `dr3_neighbourhood` only: for each DR3 source, the DR4 neighbour with the
   smallest `angular_distance` (all on an exact tie, all if the column is missing). The DR3 identifier itself is
   used only when no neighbourhood table exists (DR3 dry run). This replaces "the DR3 id itself is also kept"
   (v0.3.0), following ESA's warning. Stars with more than one nearest neighbour are listed.
4. **Do Ó known planets.** The v0.4.0 rule says that an orbit within 10% of a known planet's period is that planet.
   The known periods are now frozen from the NASA Exoplanet Archive (`pscomppars`, read 2026-11-30): 46 planets
   of the 29 hosts, in `known_planets_doo26.csv`. The longest is HD 20794 f at 647.6 d. We read them now, before
   DR4, instead of on the day. Control stars get no known-planet exclusion, which can only raise the base rate,
   so it works against the candidates.
5. **One job.** `job_hg.py` runs all three tests: Feng, Do Ó H1 to H3 with the frozen matched control computed in
   full, and Xiao H1 to H4. It uses the same archives and fallbacks as the other release-day jobs. The v0.3.0 job
   `job_feng.py` still runs unchanged, and both Feng results will be published side by side. **The v0.6.0
   result is the primary Feng grade**, because it reads a superset of the rows under the same rule.
6. **DPAC's exoplanet tables** are read for the same stars and reported row by row next to our grades. They are
   never graded and never replace a DR4 orbit. Where DPAC has already combined radial velocities with Gaia
   astrometry for one of these companions, the write-up will cite it.

## Controls

* `test_dr4tables.py`: a real Gaia DR3 two-body row (HD 81040) passes through unchanged. Suffix and prefix layouts
  split correctly, with both error spellings. A spectroscopic-only component stays non-astrometric. The
  nearest-neighbour rule, table discovery, batching and a failing table are all tested. **Forced contrast:**
  HD 50554 b (Xiao) placed as the second orbit of a multiple-orbit row is graded CONSISTENT (dI = 21.0 deg) through
  the new reader, and NO_ORBIT through the old two-body-only reading.
* `test_job_hg.py`: an end-to-end run against a fake DR4 service. Six Feng orbits give HOLD. The Do Ó run has 15
  accelerations plus HIP 5763's orbit taken from a multiple-orbit row, against a 120-of-1,200 control, and gives
  DR4_CONFIRMS_MOST. In it, the HD 20794 orbit at the known planet f's period is excluded, and an accelerating
  farther neighbour of GJ 887 is ignored. The forced miss (no candidate accelerations) gives
  DR4_DOES_NOT_SUPPORT. Without the control the grade is UNGRADABLE, with the counts still reported. The other
  cases are TOO_EARLY and a DR3 dry run with no wait and no neighbourhood query.
* `python job_hg.py --release gaiadr3 --no-control --out-dir out` repeats the pipeline on DR3 at any time.

## Release day

File `dr4day/job.template.json` (it now also runs `job_hg.py`) after 03:30 UTC on 2026-12-02. If the shared
compute queue is still stalled, the same steps can be done by hand from `dr4day/BY-HAND-QUERIES.md` (updated to
these tables), labelled "by hand, same frozen rules".

## Credit

The tests grade work by F. Feng and colleagues (ApJS 262, 21, 2022), C. R. Do Ó, W. Thompson, D. Blakely,
A. Sanghi, J. W. Xuan, D. Mawet and colleagues (arXiv:2609.37160), and Xiao, Teng, Huang, Feng, Lai, Dai and Liu
(arXiv:2609.01377). The multiple-orbit catalogue and the mutual-inclination degeneracy
it brings are described by J.-B. Delisle (arXiv:2611.22454). Gaia DR3 and DR4 are the work of ESA's Gaia mission
and DPAC. Known planets: NASA Exoplanet Archive.
