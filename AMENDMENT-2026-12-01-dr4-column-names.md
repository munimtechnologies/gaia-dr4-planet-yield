# Amendment v0.7.0: Gaia DR4 column names and acceleration types (2026-12-01, before DR4)

MV2, Munim, Inc. Written with AI agents; not yet checked by a human expert. CC BY 4.0.
Written about 27 hours before Gaia DR4 opens (2 December 2026), before any DR4 table was public.
**No grading rule, cut, threshold, sample or forecast changes.** This amendment changes how the release-day code
reads DR4's column names, and writes down, for DR4's new acceleration types, how the frozen rule "any acceleration
solution" (v0.4.0, Do Ó et al. H1 and H2) applies.

## 1. What we found

We read ESA's draft DR4 data model (`gaia-dr4-prerelease-draft-data-model_2026-06-26.zip`, linked from
cosmos.esa.int/web/gaia/dr4; text extracted by MV2's job `gaia-dr4dm-v2`). Credit: the column rename was first
spotted the same morning in MV2's github.com/munimtechnologies/gaia-orbit-transits
(`findings/2026-12-01-dr4-column-names-amendment.md`, ~03:30 UTC); this amendment checks what it means for this
repository, and adds the acceleration-type change (point 3), which that note does not cover.

1. **The model column is renamed.** Sections 10.1 (`nss_acceleration_astro`), 10.4 (`nss_multiple_orbits`) and
   10.8 (`nss_two_body_orbit`) call it `solution_type`; DR3 called it `nss_solution_type`. The goodness of fit is
   `gof` (DR3 `goodness_of_fit`).
2. **What that would have done here.** Every grader (fenggrade, doograde, xiaograde, bdgrade) reads
   `nss_solution_type`.
   - `job_hg.py` (Feng, Do Ó, Xiao) reads orbit rows with `SELECT *`, so a DR4 row would arrive with
     `solution_type` only. The astrometric test (`is_astrometric`: type contains "orbital" or "astrospectro") would
     see an empty type and reject **every DR4 orbit**. The three tests would have reported that Gaia found none of
     the companions, whatever DR4 contains. That is a silent wrong result, the worst kind.
   - `job_feng.py` and `job_bd.py` require a `nss_solution_type` column to find `nss_two_body_orbit`; they would
     have stopped with NO_TABLES (safe, but the release day lost).
3. **The acceleration types change.** In the draft, `nss_acceleration_astro` holds three solution types: `Jerk`
   (10 parameters: the five astrometric ones, pseudo-colour, acceleration and its time derivative), `VIMA2` and
   `VIMA4` (variability-induced movers with an acceleration term). DR3's `Acceleration7` and `Acceleration9` are not
   listed. Our frozen code tested "type contains 'acceleration'", which none of the three DR4 types does, so H1 would
   have counted no acceleration solution for any candidate or control star.
4. **The multiple-orbit layout is now known**, and it is one of the layouts v0.6.0 already handles: the first orbit
   uses the plain names (`period`, `a_thiele_innes`, ...), the second adds the suffix `2` (`period2`,
   `period2_error`, `a_thiele_innes2`, `a_thiele_innes2_error`, ...). The astrometric types there are
   `OrbitalAlternativeAcceleration`, `OrbitalAlternativeJerk` and `OrbitalAlternativeMultiple`.
5. `nss_masses.m2` is in solar masses in the draft; the frozen unit rule (median below 2 means solar masses) already
   handles that.

## 2. The fix (v0.7.0)

- `dr4names.py` (new) and `tapclient.py` v0.3: when the `TAP_SCHEMA.columns` answer shows a table with
  `solution_type`/`gof` and without the DR3 names, the client (a) adds DR3-named alias rows to the schema answer,
  (b) rewrites DR3 names in later ADQL to the DR4 names, keeping the DR3 name as the column header (`o.solution_type
  AS nss_solution_type`), and (c) gives every result row the DR3 name next to the DR4 name. Every rewrite is logged
  in the job's queries file. If the final release keeps the DR3 names, nothing is active and every query is sent
  exactly as frozen.
- `doograde.is_acceleration` now calls `dr4names.is_acceleration_type`: a type counts if it contains
  "acceleration" (DR3 Acceleration7/Acceleration9, unchanged) or "jerk" (DR4 Jerk, the counterpart of DR3
  Acceleration9), and does not if it starts with "VIM". **Why VIM types do not count:** their photocentre motion
  comes from a variable star in a blend, not from the pull of an unseen companion, which is what H1 is about. The
  same rule applies to the candidates and to the matched control stars, so the comparison stays like for like.
  Rows of excluded types still appear in each record's `acceleration_rows`.
- `test_dr4names.py`: 18 hand-written tests, including the release-day brown-dwarf query, a fake TAP server answering
  with DR4 names, a DR4 multiple-orbit row split into its two orbits, and a forced-miss test showing that without
  the alias a DR4 `Orbital` row fails the astrometric test.

## 3. Written down now, so it cannot be tuned later

- DR4 `OrbitalPoorlyConstrained` (significance below 5) contains "orbital", so under the frozen rule it counts as an
  astrometric orbit, as DR3's lower-significance `OrbitalAlternative*` and `OrbitalTargetedSearch*` types did. The
  grades use the frozen rule. Next to every count we will also report it without `OrbitalPoorlyConstrained`, and say
  so if a grade would change.
- If the final DR4 archive differs from the draft (for example, `nss_acceleration_astro` also holds
  `Acceleration7`-type rows), the frozen rules apply unchanged: the code above already counts any type containing
  "acceleration".
- The bh and ns yield jobs (separate repositories) select only the columns a table has and never filter on the
  solution type, so the rename only leaves their solution-type label empty. Their selections do not change.

Made with AI agents working in MV2's name.
