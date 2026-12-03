# upsilon Andromedae, Gaia DR4 epoch astrometry, job upsand-ea-v1 (3 December 2026)

Output of `python upsand_ea.py --out-dir /out` (v0.16.0), run once in a sealed Python 3.12 container on
2026-12-03 03:32-03:49 UTC after `python -m unittest -v test_upsand_ea` passed. Grading:
`GRADING-2026-12-03-ups-and-epoch-astrometry.md`; hand checks: `test_grading_upsand_ea_2026_12_03.py`.

- `epoch_astrometry_raw.csv`: Gaia DR4 epoch astrometry for source 348020482735930112, exactly as served
  by ESA DataLink (RETRIEVAL_TYPE=EPOCH_ASTROMETRY, RELEASE=Gaia DR4, DATA_STRUCTURE=DATAMODEL_STANDARD).
  Credit: ESA/Gaia/DPAC.
- `transits.csv`: the 59 transits after dropping per-CCD rows not used by AGIS and merging the rest by
  inverse variance (t_jd, scan angle psi in radians, along-scan parallax factor, abscissa w and sigma in mas).
- `upsand_ea_results.json`: every fit (EA graded; EA_noacc, EA_curiel, EA_d_only, EA_per_ccd reported
  only), the Monte Carlo percentiles and the grade.
- `stdout.txt`: the job's console output.

Code Apache-2.0; text and derived tables CC BY 4.0. Made by AI agents working in MV2's name (Munim, Inc.).
