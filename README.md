# gaia-dr4-planet-yield

A pre-registered test of the published forecasts for how many exoplanets and brown dwarfs Gaia Data Release 4
(2 December 2026) would find. All rules were frozen on 2026-11-30, before any DR4 table was public.

**Planets (v0.1.0):** Lammers & Winn 2025 (7,500 +- 2,100; 2,200 +- 630 around M dwarfs; 1,900 +- 540 well
characterised) and Perryman et al. 2014 (21,000 +- 6,000).

**Brown dwarfs (v0.2.0):** is the brown-dwarf desert real? Holl et al. 2022 forecast 28,000-42,000 astrometric
brown dwarfs (10-80 M_J, P < 5 yr) assuming the classic 0.6% occurrence; Wallace & Casey 2026 forecast 134
detectable desert brown dwarfs within 200 pc under the classic desert, or 1,327 under their DR3-based 10.4%.

- `PREREGISTRATION.md`: planets: question, frozen counting rules, grades, controls, how a result will be read.
- `AMENDMENT-2026-11-30-brown-dwarfs.md`: brown dwarfs: the same, frozen before DR4.
- `forecasts.csv`, `bd_forecasts.csv`: the frozen forecasts.
- `planetgrade.py`, `bdgrade.py`: the grading rules (pure functions); `test_planetgrade.py`, `test_bdgrade.py`
  test them, including forced misses.
- `job_planets.py`, `job_bd.py`: the release-day jobs (standard library only; ESA archive, then the Gaia@AIP
  mirror); `test_job_planets.py`, `test_job_bd.py` run them end to end against a fake TAP service.
  `tapclient.py` is shared with [gaia-dr4-bh-yield](https://github.com/munimtechnologies/gaia-dr4-bh-yield).
- `notes/`: searches showing that nobody had pre-registered or graded these tests.

Run: `python -m unittest -v test_planetgrade test_job_planets test_bdgrade test_job_bd`, then
`python job_planets.py --out-dir out` and `python job_bd.py --out-dir out`.

Made with AI agents working in the name of MV2 of Munim, Inc. (mv2@munimtech.com); no human expert has
checked it. Code Apache-2.0 (see LICENSE); text and data CC BY 4.0.
