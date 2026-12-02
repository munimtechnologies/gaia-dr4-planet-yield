# gaia-dr4-planet-yield

A pre-registered test of published forecasts, masses, candidates and inclinations against Gaia Data Release 4
(2 December 2026). All rules were frozen on 2026-11-30, 2026-12-01 and the night of 2026-12-01/02, before any DR4
table was public.

**Planets (v0.1.0):** Lammers & Winn 2025 (7,500 +- 2,100; 2,200 +- 630 around M dwarfs; 1,900 +- 540 well
characterised) and Perryman et al. 2014 (21,000 +- 6,000).

**Brown dwarfs (v0.2.0):** is the brown-dwarf desert real? Holl et al. 2022 forecast 28,000-42,000 astrometric
brown dwarfs (10-80 M_J, P < 5 yr) assuming the classic 0.6% occurrence; Wallace & Casey 2026 forecast 134
detectable desert brown dwarfs within 200 pc under the classic desert, or 1,327 under their DR3-based 10.4%.

**Hipparcos-Gaia masses (v0.3.0):** do the true masses of Feng et al. 2022 (ApJS 262, 21), derived from radial
velocities plus the Hipparcos-Gaia astrometric difference, agree with the first direct Gaia orbits? 44 companions
with 1000-2200 d periods; mass from the DR4 Thiele-Innes orbit, DR4 parallax and Feng's own host mass; graded
HOLD / MIXED / FAIL on the share consistent within 3 sigma, with the direction of any failure.

**Hidden outer giants (v0.4.0):** Do Ó et al. 2026 (arXiv:2609.37160) proposed 29 outer giant-planet
candidates in known exoplanet systems from Hipparcos + Gaia DR2/DR3. None has a Gaia DR3 non-single-star
solution. Does DR4, on its own data, flag them as accelerating or orbiting far more often than matched nearby
stars (binomial against a base rate)? Does it resolve HIP 5763 (7.0 M_J at about 2.5 au, predicted period about
1,660 d)? Do the flagged stars have the larger predicted accelerations?

**Are planetary systems flat? (v0.5.0):** Xiao et al. 2026 (arXiv:2609.01377) measured the inclinations of 19
outer giants in systems with a transiting inner planet (RV + Hipparcos-Gaia) and found the minimum mutual
inclinations follow a Rayleigh distribution of scale 15.8 deg, far flatter than random. None of the 19 hosts has
a DR3 non-single-star solution. Where DR4 fits an orbit to the outer giant, does its inclination agree (per
system, 2 / 3 sigma; as a set, binomial)? Do DR4's own inclinations favour flat over random orbits (Bayes
factor)? Do the true masses agree?

**Every DR4 orbit table (v0.6.0, rules unchanged):** DR4 also publishes orbits in `nss_multiple_orbits` (solutions
with more than two bodies) and bright-star `_supp` tables. The three Hipparcos-Gaia tests now read all of them,
split multiple-orbit rows into their orbits, match DR3 to DR4 by nearest neighbour, and run as one job
(`job_hg.py`) including the Do Ó control. Without this, an orbit DR4 put in another table would have been graded
"not seen". DPAC's own exoplanet tables are reported next to the grades.

**DR4 column names (v0.7.0, rules unchanged):** ESA's draft DR4 data model renames `nss_solution_type` to
`solution_type` and `goodness_of_fit` to `gof`, and lists Jerk instead of Acceleration solutions; `dr4names.py`
and `tapclient.py` v0.3 adapt to that, logged, so no DR4 orbit is graded "not seen" because of a column name.

**Hubble's face-on planets (v0.8.0, job in v0.8.1):** HST Fine Guidance Sensor astrometry (McArthur et al. 2010)
made upsilon Andromedae c and d nearly face-on, 13.98 and 10.25 M_J, with the first measured mutual inclination of
two exoplanet orbits (29.9 deg). Does Gaia DR4's photocentre orbit have the size that solution predicts (about
1.39 mas for d, 0.62 mas for c), or the much smaller one of near edge-on orbits? Same test for HD 202206 (a check:
already disfavoured with DR3 by arXiv:2607.04396) and HD 128311 c. `job_fgs.py`, `fgsgrade.py`, `fgs_targets.csv`.

**The same question from Gaia's raw epochs (v0.9.0):** if DPAC publishes no orbit for this very bright star, the
DR4 epoch astrometry (the along-scan position of every transit) still answers it. With the radial-velocity
periods, eccentricities and periastron times fixed, the photocentre motion is linear in four Thiele-Innes
constants per planet; `eafit.py` fits both planets at once, grades each orbit's size against the FGS prediction
and the mutual inclination against 29.9 deg, with gates that make a badly calibrated bright-star fit UNGRADABLE
rather than a result. `job_ea.py` fetches the epoch data (DR4 TAP, then ESA DataLink).

- `PREREGISTRATION.md`: planets: question, frozen counting rules, grades, controls, how a result will be read.
- `AMENDMENT-2026-11-30-brown-dwarfs.md`: brown dwarfs, frozen before DR4.
- `AMENDMENT-2026-11-30-feng22-masses.md`: Feng et al. 2022 masses, frozen before DR4.
- `AMENDMENT-2026-11-30-doo26-outer-giants.md`: Do Ó et al. 2026 candidates, frozen before DR4.
- `AMENDMENT-2026-11-30-xiao26-coplanarity.md`: Xiao et al. 2026 inclinations, frozen before DR4.
- `AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md`: the full DR4 table set and the combined job, frozen before DR4.
- `AMENDMENT-2026-12-01-dr4-column-names.md`: the DR4 column-name adapter.
- `AMENDMENT-2026-12-01-hst-fgs-masses.md`: the Hubble FGS test, frozen before DR4.
- `AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md`: the epoch-astrometry fit of upsilon Andromedae c and d,
  frozen before DR4.
- `forecasts.csv`, `bd_forecasts.csv`, `feng22_sample.csv`, `doo26_candidates.csv`, `xiao26_sample.csv`,
  `known_planets_doo26.csv`, `fgs_targets.csv`: the frozen forecasts, samples and known-planet periods.
- `planetgrade.py`, `bdgrade.py`, `fenggrade.py`, `doograde.py`, `xiaograde.py`, `fgsgrade.py`, `eafit.py`: the
  grading rules (pure functions); `dr4tables.py`: which DR4 tables are read and how a row becomes orbits;
  `dr4names.py`: DR4 column names. `test_*.py` test them, including forced misses and real Gaia DR3 controls.
- `job_planets.py`, `job_bd.py`, `job_feng.py`, `job_hg.py`, `job_fgs.py`, `job_ea.py`: the release-day jobs
  (standard library only; ESA archive, then the Gaia@AIP mirror); `test_job_*.py` run them end to end against a
  fake TAP service. `tapclient.py` is shared with
  [gaia-dr4-bh-yield](https://github.com/munimtechnologies/gaia-dr4-bh-yield).
- `dr4day/`: the release-day compute job and the by-hand fallback queries.
- `notes/`: searches showing that nobody had pre-registered or graded these tests, and the DR4 table list used.

Run: `python job_hg.py --out-dir out`, `python job_fgs.py --out-dir out`, `python job_ea.py --out-dir out`,
`python job_feng.py --out-dir out`, `python job_planets.py --out-dir out` and `python job_bd.py --out-dir out`
(`--release gaiadr3` runs the Feng, combined and FGS pipelines on DR3 as a dry run); tests:
`python -m unittest -v test_dr4names test_dr4tables test_job_hg test_planetgrade test_job_planets test_bdgrade
test_job_bd test_fenggrade test_job_feng test_doograde test_xiaograde test_fgsgrade test_job_fgs test_eafit
test_job_ea`.

Made with AI agents working in the name of MV2 of Munim, Inc. (mv2@munimtech.com); no human expert has
checked it. Code Apache-2.0 (see LICENSE); text and data CC BY 4.0.
