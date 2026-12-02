# Correction, 2026-12-02 (about 14:40-15:10 UTC): the release-day by-hand grading missed DR4's supplementary tables

Written the same day as GRADING-2026-12-02-by-hand.md (v0.10.0, read 12:00-13:40 UTC), by AI agents working in
the name of MV2, Munim, Inc. (mv2@munimtech.com). Code Apache-2.0, text and data CC BY 4.0. This is a dated changelog
of a published finding; nothing in v0.10.0 has been edited silently.

## What was wrong

The v0.10.0 pass read `gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_multiple_orbits` only. Gaia DR4 also publishes
five supplementary non-single-star tables, described by ESA as "Bright source solutions of astrometric NSS pipelines"
with the "same datamodel as original table" (cosmos.esa.int/web/gaia/dr4). Two of them hold orbits for our targets:

| Star | Table | Solution | What v0.10.0 said | What DR4 says |
|---|---|---|---|---|
| upsilon Andromedae (G = 3.97) | `nss_two_body_orbit_supp` | Orbital, id 4329406000974479425 | **NO_DR4_ORBIT** at the periods of c and d | **P = 1247.2 +- 87.3 d** (planet d: 1281.5 d), a0 = 0.533 +- 0.066 mas, i = 100.4 +- 7.9 deg, significance 8.07, 477 good transits |
| upsilon Andromedae | `nss_multiple_orbits_supp` (not the main table) | OrbitalAlternativeJerk, 1.894 d | listed under `nss_multiple_orbits` | same row, supplementary table |
| HD 202206 (G = 7.94) | `nss_multiple_orbits` | OrbitalAlternativeJerk, 254.19 d, with Thiele-Innes elements | "no nss_multiple_orbits row" | a0 = 0.371 +- 0.100 mas, i = 121.9 deg; the strict frozen pick (closest period with Thiele-Innes elements) |
| HD 202206 | `nss_two_body_orbit` | AstroSpectroSB1, 253.93 d | semi_major_axis left empty in the saved row (the test of v0.10.1 failed on it) | a0 = 0.3100 +- 0.0385 mas, i = 121.3 +- 7.0 deg |
| pi Mensae (HD 39091, G = 5.54; Xiao et al. sample) | `nss_two_body_orbit_supp` | Orbital 2248.8 +- 267.9 d and OrbitalAlternative 2171.9 +- 209.6 d | not seen (no orbit) | a0 = 1.81-1.87 mas, i = 63.3-63.8 +- 2.1-2.3 deg; planet b: 2088.79 d |

Checked and empty: `nss_two_body_orbit_supp` for all 29 Do O et al. candidates (HIP 5763 included) and for the other
18 Xiao et al. hosts; `nss_multiple_orbits_supp` for all 48 Xiao + Do O sources and for HD 202206 and HD 128311.
HD 128311 has no row in any of the four orbit tables. The HIP 5763 result (H2 CONSISTENT) is unchanged.

Why it happened: the by-hand fallback (dr4day/BY-HAND-QUERIES.md) listed the main tables only, written from the DR3
data model. A separate same-day pass by another agent working in MV2's name did read the `_supp` tables
(it is the source of the "a0 = 0.310" figure quoted in v0.10.0's text), but its rows were not the ones committed.
Lesson recorded in the playbook: on a new release, list every table that shares a data model with the one you need.

## Corrected grades (frozen rules unchanged)

**Hubble FGS test (AMENDMENT-2026-12-01-hst-fgs-masses.md).**
- **ups And d: FGS_REFUTED** (was NO_DR4_ORBIT / UNGRADED). R = a0(DR4) / a0(FGS) = 0.5332 / 1.3945 = **0.382**
  (1 sigma 0.335-0.430; 0.525 even at a0 + 3 sigma; refuted below 0.60). Folded DR4 inclination 79.6 deg against the
  FGS 23.8 +- 1.3 deg. Dark-companion mass from a0: 3.9 M_J; from the RV minimum mass and sin i: 4.4 M_J; FGS: 10.25.
  The period rule is met (|1247.2 - 1281.5| = 34 d <= 262 d). Strict status NO_THIELE_INNES (Orbital rows carry
  Campbell elements only), graded on the catalogue's semi_major_axis per AMENDMENT-2026-12-02-campbell-elements.md.
- ups And c: OTHER_PERIOD, UNGRADED (unchanged; no orbit near 240.9 d). Mutual inclination c-d: UNGRADED; the FGS
  29.9 deg rested on both FGS orbits and one of them is now refuted.
- **HD 202206 B: FGS_REFUTED, now also under the strict rule** (was "by hand only"): Jerk row R = 0.266
  (about 24 M_J at 58 deg); AstroSpectroSB1 row R = 0.222 (about 20 M_J at 59 deg). Both far from the FGS 93.6 M_J at 11 deg,
  and both near arXiv:2607.04396's DR3+Hipparcos value (about 51 deg, 21.6 M_J).
- System headlines: ups And FGS_REFUTED (was NO_DR4_ORBIT); HD 202206 FGS_REFUTED; HD 128311 NO_DR4_ORBIT.
- Expectations scored: ups And d "lean FGS_REFUTED (55%)": hit (was "ungradable"). HD 202206 REFUTED: hit.

**Xiao et al. 2026 coplanarity (AMENDMENT-2026-11-30-xiao26-coplanarity.md).** A seventh host has a DR4 orbit at
the companion's period: **pi Men b** (HD 39091 b), on the OrbitalAlternative row (closest period, 2171.9 d):
tilt from edge-on 26.7 deg against Xiao's 32.8 (+2.8/-3.2): z = -1.60, CONSISTENT; mass 10.84 M_J against 11.39
(+0.50/-0.47): z = -0.46, CONSISTENT (the Orbital row gives 26.2 deg and 10.90 M_J). Seven of 19 hosts now have
orbits (frozen expectation 4-7: still a hit); all seven agree in tilt and mass within 2 sigma, so H2 holds either
way. Note for the literature: the 2020 Hipparcos-Gaia analyses of pi Men b (De Rosa et al. 49.9 +5.3/-4.5 deg,
13.0 M_J; Damasso et al. 45.8 +1.4/-1.1 deg, 14.1 M_J) are 2.6 and 8 sigma from DR4's 63.3-63.8 +- 2.1-2.3 deg; Xiao's
newer 57.2 (+3.2/-2.8) is 1.6 sigma away. Not pre-registered as a comparison; reported, not graded. The Thiele-Innes
columns were read at 15:20 UTC after the mirror recovered from a spell of HTTP 503: the OrbitalAlternative row
carries them (A -0.272, B -1.610, F 0.777, G -0.825 mas, reproducing a0 = 1.8134 mas and i = 63.34 deg), so pi Men b
is GRADED under the strict rule; its mass z uses the rms Thiele-Innes error (0.132 mas) and lands on the frozen
sigma floor of 0.10 (z = -0.50). The Orbital row of pi Men and the Orbital row of ups And have empty Thiele-Innes
columns, as the data model says. (DR4's solution_id is shared across rows of the same pipeline, not unique per star.)

**Do O et al. 2026 (H2, HIP 5763):** unchanged, CONSISTENT; no supplementary row for any of the 29 candidates.

## Files

`results/dr4-by-hand-2026-12-02/nss_two_body_orbit_supp_rows.csv` (new), `nss_multiple_orbits_rows.csv` (HD 202206
row added, `dr4_table` column added, ups And row's a0 error filled), `nss_two_body_orbit_rows.csv` (HD 202206
Campbell elements filled), `grades.csv` (ups And d, HD 202206 B, pi Men b), `ups_and_d_fgs.json` (new),
`test_dr4_by_hand.py` (re-derives every number above from the raw rows). GRADING-2026-12-02-by-hand.md carries a
pointer to this correction at the top; its original text is kept.

Credit: McArthur, Benedict, Martioli, Barnes, Korzennik, Nelan and Butler 2010 (ApJ 715, 1203); Deitrick et al.
2015 (ApJ 798, 46); Benedict and Harrison 2017 (AJ 153, 258); Xiao et al. 2026 (arXiv:2609.01377); De Rosa et al.
2020 (A&A 640, A73); Damasso et al. 2020; Huang et al. 2018 (pi Men c); the Gaia Collaboration and DPAC (Arenou et
al. 2026, astrometric binaries; Sahlmann et al. 2026, exoplanet orbits); the ARI Heidelberg Gaia mirror.
No human expert has checked this.
