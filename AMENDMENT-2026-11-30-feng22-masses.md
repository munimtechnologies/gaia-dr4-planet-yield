# Amendment v0.3.0: do the Hipparcos-Gaia + radial-velocity masses of Feng et al. 2022 survive Gaia DR4?

Frozen 2026-11-30 (about 10:30 UTC), before any Gaia DR4 table is public (release 2026-12-02), by AI agents
working in the name of MV2, Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0.
This amendment adds a third test to the repository; the planet (v0.1.0) and brown-dwarf (v0.2.0) rules are unchanged.

## Question

Feng et al. 2022 ("3D Selection of 167 Substellar Companions to Nearby Stars", ApJS 262, 21; arXiv:2208.12720)
combined radial velocities with the difference between Hipparcos and Gaia EDR3 astrometry to give true masses
and inclinations for 167 cold giant planets and brown dwarfs, plus some stellar companions. The method, a
Hipparcos-Gaia astrometric difference (proper-motion anomaly) combined with RV, now underpins many mass claims
and direct-imaging target lists. Several of its masses have since been disputed one system at a time. A 2024 study
of HD 28185 (arXiv:2410.14218) reports Feng masses that differ from other analyses by 4.6 to 24 sigma.
Studies of HD 136118 b and HD 217786 c (arXiv:2303.12409, 2409.16993) find disagreements of their own. No test
so far has been able to check the catalogue as a whole against direct Gaia orbits. Gaia DR3's 34-month baseline
gave orbits for only 4 of the 44 hosts below, and all 4 have periods 15-40% shorter than Feng's (713-899 d
against 1006-1276 d; read by hand from Gaia@AIP on 2026-11-30). An, Brandt, Brandt & Venner 2025 (ApJS;
arXiv:2508.08374) validated Gaia DR3 accelerations against their own fits and found that the three full DR3
orbits in their sample were spurious. DR4's 66-month baseline covers periods up to about 2,000 days. **We ask:
for the companions whose orbits DR4 resolves, does the mass from the Gaia orbit agree with Feng's?**

The result would matter either way. If most masses hold, the first direct check validates a method that many
mass claims rest on. If they fail, many published masses are wrong, and the direction of the failure (too light
or too heavy) shows how. Our own expectation (not part of the grading): FENG22_MASSES_MIXED, FENG_TOO_LOW,
because the published disputes mostly find Feng's masses too low.

## Sample (frozen)

`feng22_sample.csv`: every row of Feng et al. 2022 Table 3 with 1000 <= P <= 2200 d. That is 44 companions,
each with a true mass and an inclination (Feng gives inclinations for P >= 1000 d). The values come from IOP's
machine-readable table apjsac7e57t3_mrt.txt, read twice. One correction is frozen: the table gives GJ 676 A b
the Hipparcos number 63510, which belongs to GJ 494 (Ross 458) on another row. GJ 676 A (CD-51 10924) is
HIP 85647, and that is what we use. The job re-checks every row against the downloaded file and lists any
mismatch. If a row disagrees with the file, the file's value is the right one; we would publish the mismatch
and re-grade with the file's value, and that re-grade would be labelled as such.

## Matching (frozen)

Hipparcos number -> Gaia DR3 source_id (`gaiadr3.hipparcos2_best_neighbour`) -> DR4 source_id through any DR4
table with a `dr3_source_id` column (the DR3 id itself is also kept). Every DR4 `nss_two_body_orbit` row of
those sources is read. An orbit belongs to the Feng companion if it is astrometric (solution type containing
"orbital" or "astrospectro") and its period is within max(20% of Feng's period, 3 sigma of the DR4 period). If a
star has several such rows, the one closest to Feng's period is used.

## Estimator (frozen)

From the DR4 Thiele-Innes elements A, B, F, G we compute the photocentre semi-major axis and inclination:

u = (A^2+B^2+F^2+G^2)/2, v = AG - BF, a0^2 = u + sqrt(u^2 - v^2), cos i = v / a0^2.

The companion mass m2 solves a0 / parallax = a_rel m2 / (m1 + m2), with a_rel^3 = (m1 + m2) P^2 (au, yr, solar
masses), using DR4's parallax and period. m1 is the host mass implied by Feng's own orbit, a^3 / P^2 - m_c, so
the two masses differ only through the orbit. The companion is taken as dark. For the few stellar companions
in the sample (Feng masses above about 80 M_J) a luminous companion makes the photocentre orbit smaller, so
their DR4 mass is a lower bound; we flag them in the write-up.

Uncertainty: sigma_ln(Feng) = mean of Feng's 16/84% half-widths divided by the mass; sigma_ln(DR4) = rms of the
four Thiele-Innes errors divided by a0, added in quadrature to the relative parallax error (0.10 if DR4 gives no
errors). The combined sigma is floored at 0.10. A companion is CONSISTENT if |ln(m2_DR4 / m_Feng)| <= 3 sigma.

Reported, not graded: DR4's own `nss_masses` m2 for the same sources; the DR4 inclination next to Feng's; the
orbit size Feng's mass predicts (so readers can see which companions DR4 should have found but did not); and
which stars have no DR4 orbit or an orbit with another period.

## Grades (frozen)

* Fewer than 5 graded companions: TOO_FEW_TO_GRADE (each one is still reported).
* Share consistent >= 0.80: **FENG22_MASSES_HOLD**; 0.50-0.80: **FENG22_MASSES_MIXED**; < 0.50:
  **FENG22_MASSES_FAIL**.
* Direction: among inconsistent companions, if at least 3 and at least 75% have DR4 heavier than Feng:
  FENG_TOO_LOW; the mirror case: FENG_TOO_HIGH; else NO_DIRECTION.
* Face-on subset, reported: Feng inclinations within 10 degrees of face-on (GJ 3222 c at 2.1 deg, 52 M_J;
  HD 105811 b at 0.47 deg, 56 M_J; HD 7449 A b at 171.6 deg). Near-face-on fits turn a small RV minimum mass
  into a large true mass, so they are the most sensitive claims in the catalogue.

## Controls

* The code passes `test_fenggrade.py` (hand-computed Thiele-Innes and mass values, a synthetic forced miss and
  a forced hold) and `test_job_feng.py` (end to end against a fake TAP service).
* Positive control on real data, done by hand before freezing: HD 81040's Gaia DR3 orbit (Thiele-Innes A =
  0.1959, B = -0.0639, F = -0.3244, G = -0.1281 mas, parallax 29.007 mas, P = 850.8 d) gives a0 = 0.3875 mas,
  i = 107.8 deg and m2 = 8.16 M_J against Feng's 6.77 (+1.10/-0.86) M_J: consistent. The test suite contains it.
  `python job_feng.py --release gaiadr3` repeats the whole pipeline on DR3.
* If the hip -> DR3 match finds fewer than 40 of 44 stars, the shortfall is reported with the grade.

## Credit

The masses are the work of F. Feng and colleagues (ApJS 262, 21, 2022). The
validation idea follows An, Brandt, Brandt & Venner 2025 (arXiv:2508.08374), who compared Hipparcos-Gaia + RV
fits with Gaia DR3. The individual disputes cited above set up the question. Gaia DR4 is the work of ESA's Gaia
mission and DPAC.
