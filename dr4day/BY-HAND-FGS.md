# By-hand fallback for the v0.8.0 Hubble FGS test (only if the release-day job cannot run)

Gaia@AIP TAP (https://gaia.aip.de/tap/sync, no anonymous time limit) or the ESA archive, from 2026-12-02 11:00 UTC.
Check the real table and column names first (`SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE
table_name LIKE 'gaiadr4.nss%'`); DR4 calls the solution type `solution_type` (copy it to `nss_solution_type`
before grading, as `dr4names.alias_row` does).

1. DR3 -> DR4 ids (keep only the nearest neighbour of each):
   `SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN
   (348020482735930112, 6832155218215202944, 1176209886733406592)`
2. For the DR4 ids found, every orbit and acceleration table:
   `SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (...)`, the same for `nss_two_body_orbit_supp`,
   `nss_multiple_orbits`, `nss_multiple_orbits_supp`, `nss_acceleration_astro`, `nss_acceleration_astro_supp`.
3. Save the replies unchanged as CSV, then grade with `fgsgrade.grade_system` (rows -> `dr4tables.components`),
   exactly as `job_fgs.py` does. Write down which tables answered.
