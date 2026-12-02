# Gaia DR4 release day, graded by hand (2026-12-02)

Gaia DR4 opened at 11:00 UTC on 2 December 2026. The release-day compute jobs filed for this repository
(gaia-dr4-planets-v1 and its siblings) were still waiting in MV2's shared compute queue, the ESA archive
answered HTTP 429 to every query from 11:55 UTC, and Gaia@AIP refused every GET form tried. So the frozen
by-hand fallback (`dr4day/BY-HAND-QUERIES.md`, `dr4day/BY-HAND-FGS.md`) was run against the Gaia@ARI
mirror, https://gaia.ari.uni-heidelberg.de/tap/sync, between 12:00 and 13:40 UTC. Every number here is
labelled "by hand, same frozen rules"; the queued jobs will re-grade everything from the ESA archive when
they run, and that output supersedes this folder where the two differ.

Files

- `dr3_neighbourhood_rows.csv`: DR3 -> DR4 cross-match for the 48 Xiao + Do O stars and ups And. Every nearest
  neighbour has the same source_id in DR4. HD 202206 and HD 128311 could not be cross-matched (server timeouts),
  so their DR4 rows were read by DR3 id directly; the HD 202206 row's parallax (21.883 mas) matches DR3's 21.939.
- `nss_two_body_orbit_rows.csv`: every `gaiadr4.nss_two_body_orbit` row returned for the 3 FGS stars and the
  19 Xiao hosts (11 rows). The 29 Do O candidates returned no row in this table.
- `nss_multiple_orbits_rows.csv`: every `gaiadr4.nss_multiple_orbits` row for the 51 stars (4 rows).
  ups And's row is also returned by `nss_multiple_orbits_supp`.
- `hip5763_h2.json`: the Do O H2 grade (HIP 5763) under the frozen rules.
- `hip5763_mass_comparison.csv`: the three masses plotted in the article.
- `grades.csv`: every per-target number, with the strict frozen status and the by-hand status side by side.
  `../../test_dr4_by_hand.py` re-derives every value in it from the raw rows.

What could not be done by hand today

- `nss_acceleration_astro` and `_supp` (needed for Do O H1 and H3, and for the Feng / Do O "flagged" counts):
  not hosted at ARI (HTTP 400), ESA rate-limited.
- Feng et al. 2022 sample (44 HIP stars): no Hipparcos cross-match table found at ARI.
- Do O H1 control counts (ESA only).
- The ups And epoch-astrometry fit (`job_ea.py`): needs DataLink epoch data.
- `gaia_exoplanet_candidates` and `nss_masses` rows: timed out or not hosted.

Caveat on the data model (see `../../AMENDMENT-2026-12-02-campbell-elements.md`): in DR4 the `Orbital` and
`AstroSpectroSB1` rows carry Campbell elements (semi_major_axis, inclination, node, periastron) with the
Thiele-Innes columns empty, while the `OrbitalAlternative*` rows carry both. The frozen graders need
Thiele-Innes elements, so under the rules exactly as frozen TOI-1736, WASP-81 and HD 202206 are
"NO_THIELE_INNES" / ungraded; the by-hand grade uses the catalogue's own semi_major_axis and inclination
for them, which are the same physical quantities.

Made with AI agents working in MV2's name (Munim, Inc., mv2@munimtech.com). Data: ESA/Gaia/DPAC, served by
Gaia@ARI. Apache-2.0 (code), CC BY 4.0 (text, tables).
