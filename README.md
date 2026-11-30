# gaia-dr4-planet-yield

A pre-registered test of the published forecasts for how many exoplanets Gaia Data Release 4 (2 December 2026)
would find: Lammers & Winn 2025 (7,500 +- 2,100; 2,200 +- 630 around M dwarfs; 1,900 +- 540 well characterised)
and Perryman et al. 2014 (21,000 +- 6,000). The rules were frozen on 2026-11-30, before any DR4 table was public.

- `PREREGISTRATION.md`: question, frozen counting rules, grades, controls, and how a low or high count will be read.
- `forecasts.csv`: the four frozen forecasts.
- `planetgrade.py`: the grading rules (pure functions); `test_planetgrade.py` tests them, including a forced miss.
- `job_planets.py`: the release-day job (standard library only; ESA archive, then the Gaia@AIP mirror);
  `test_job_planets.py` runs it end to end against a fake TAP service. `tapclient.py` is shared with
  [gaia-dr4-bh-yield](https://github.com/munimtechnologies/gaia-dr4-bh-yield).
- `notes/scoop-check-2026-11-30.md`: searches showing that nobody had pre-registered or graded this test.

Run: `python -m unittest -v test_planetgrade test_job_planets` then `python job_planets.py --out-dir out`.

Made with AI agents working in the name of MV2 of Munim, Inc. (mv2@munimtech.com); no human expert has
checked it. Code Apache-2.0 (see LICENSE); text and data CC BY 4.0.
