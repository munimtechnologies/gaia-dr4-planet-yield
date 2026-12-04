# Pre-registration, 4 December 2026: true masses of known radial-velocity planets from Gaia DR4 epoch astrometry, with the RV orbit timing fixed

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0 (`rvscreen_ea.py`, `test_rvscreen_ea.py`;
engine `epseri_ea.py` v0.18.0, unchanged). Written by AI agents working in MV2's name; not checked by a human expert.
Frozen on 4 December 2026 (~14:30 UTC), before any Gaia DR4 epoch data are read for this screen. No earlier rule
in this repository changes.

## Why

Radial velocities (RV) give only m sin i for about a thousand giant planets. Gaia DR4 (2 December 2026) published
every star's per-transit positions over 66 months, which can fix the inclination and so the true mass. DPAC's
pipeline (Sahlmann et al. 2026, arXiv:2612.02820; Gaia Collaboration, Segransan et al. 2026, arXiv:2612.06171)
searched for orbits **with the period free** and kept only significant, validated solutions. Its candidate list
(`gaiadr4.gaia_exoplanet_candidates`) includes about 100 known systems. Two papers posted on 3 December fit DR4 epoch
astrometry jointly with RVs, but only for multi-giant systems: 14 systems in CLS-Gaia II (Handley et al.,
arXiv:2612.06266) and 34 planet pairs in Lammers, Espinoza-Retamal & Winn (arXiv:2612.06296).

For a planet whose period P, eccentricity e and periastron time T_p are already known from RV, the astrometric orbit
has only four free Thiele-Innes constants and the model is linear. So orbits smaller than DPAC's detection limit can
be seen. Our three earlier pre-registered fits show the engine works on real DR4 data. For 47 UMa b
(GRADING-2026-12-04-47-uma-eps-eri-beta-pic.md) we got a0 = 0.332 mas, i = 66 deg, where DPAC's own supplementary
orbit gives 0.318 +- 0.044 mas, i = 64.9 +- 8.9 deg.

**Question:** which known RV planets show their orbits in DR4 epoch astrometry when the RV timing is fixed? What are
their true masses, and how many have no DPAC orbit at all?

## Targets (rules applied by the job to the archive snapshot it saves)

- Source: NASA Exoplanet Archive `pscomppars` (one row per planet), downloaded by the job at run time and saved as
  `archive_pscomppars.csv`. Rows need a Gaia DR3 id (DR3 id = DR4 id), parallax `sy_plx`, host mass `st_mass` and
  period. m sin i is `pl_msinij`, or `pl_bmassj` when `pl_bmassprov` is "Msini". Errors are the mean of the two
  quoted errors, or 10% if none are given.
- **Graded planets:** discovered by radial velocity, 100 <= P <= 3000 d, and predicted edge-on photocentre orbit
  a0_min = a0(m sin i) >= 0.10 mas. For a dark companion, a0 / plx = a_rel m / (M + m), with a_rel^3 = (M + m) P^2.
- **Fitted with them:** every other known planet of the same star with 50 <= P <= 3000 d and a0_min >= 0.03 mas gets its
  own four constants. If any known planet of the star has P > 3000 d, two acceleration terms are added.
- Ephemeris: eccentric with the archive's e and T_p when 0 < e < 0.95 and T_p is valid (JD, MJD, or JD - 2450000);
  otherwise circular with only P fixed (the constants absorb the phase).

## DPAC coverage (checked by the job before any epoch data)

The job queries `gaiadr4.nss_two_body_orbit`, `gaiadr4.nss_two_body_orbit_supp`, `gaiadr4.nss_multiple_orbits` and
`gaiadr4.gaia_exoplanet_candidates` for every target star. A star is **covered** if any of the four tables has a row
for it, **not covered** if all four answered with none, and **unknown** otherwise. Only planets of not-covered stars
can count as new.

## Model and fit (per star)

One along-scan abscissa per transit (DR4 rows with `used_by_agis_al` false or error sentinels dropped; CCDs merged per
transit by inverse variance, as in the frozen engine). Parameters: position offsets, parallax, proper motion,
acceleration if required, and four Thiele-Innes constants per fitted planet. Weighted least squares, with a jitter
added in quadrature until reduced chi^2 = 1 when it exceeds 1. For each planet, 2,000 draws (seed 20261204 + index)
of its four constants from the fitted covariance give a0, folded inclination and mass (host mass `st_mass`, archive
parallax).

## Gates per star (any failure: that star's planets are UNGRADABLE)

At least 20 transits; at least 5 more transits than parameters; fitted parallax within max(3 mas, 10%) of `sy_plx`.

## Grades per planet

- **Detection:** delta chi^2 >= 30 when that planet's four constants are removed (same weights, other planets kept).
- If detected: mass and folded inclination are the medians of the draws, with half the 16-84 range as the error.
  - **RV check:** m sin i from DR4 = m50 sin(i50), with errors propagated; z against the archive m sin i.
    CONSISTENT if |z| <= 2, TENSION if |z| <= 3, otherwise INCONSISTENT. INCONSISTENT gives the headline
    MEASURED_BUT_RV_INCONSISTENT, and that mass is not claimed.
  - **Nature:** PLANET if the 97.5th percentile of the mass is < 13 M_J; BROWN_DWARF if the 2.5th percentile is >= 13
    and the 97.5th is < 80; STELLAR if the 2.5th percentile is >= 80; otherwise AMBIGUOUS.
- If not detected: UPPER_LIMIT, the 97.5th percentile of the mass, and the minimum folded inclination
  asin(m sin i / limit).
- **New:** a MEASURED planet of a not-covered star.

## Controls (decided before the data; both must pass or no mass is claimed)

1. **Validation against DPAC.** For every fitted planet whose star has a DPAC two-body orbit (main or supp table) with a
   period within 15% of the RV period, z = (a0_ours - a0_DPAC) / sqrt(sigma_ours^2 + sigma_DPAC^2). PASS needs at
   least 5 pairs, a median |z| <= 1.0 and at least 75% of pairs with |z| <= 2. Both fits use the same Gaia data, so
   this tests our pipeline (timing, signs, units, merging), not independent physics. Fewer than 5 pairs means
   INSUFFICIENT, and nothing is claimed.
2. **Null test.** Every star is fitted again with one extra circular orbit at a period where no planet is known:
   1.618, 0.618, 1.272, 0.786, 2.058 or 0.486 times its shortest graded period, the first that lies in 50-3000 d, is
   more than 10% from every known period and more than 5% from 365.25, 182.6 and 121.75 d. PASS if at most 2% of
   stars give delta chi^2 >= 30 at the null period.

**Headline:** VALIDATED (both controls PASS) with the list of new true masses, or UNVALIDATED.

## Reported only, never graded

Covered planets' masses (independent checks of DPAC orbits), upper limits, nodes, jitters, the full download log, the
DPAC rows, and the per-star null delta chi^2.

## What we expect (written before any epoch data of this screen were seen)

About 150-350 graded planets on 120-300 stars, about a third to a half of the stars covered by DPAC. Validation PASS
about 70%, since the engine matched DPAC on 47 UMa b and on beta Pic c (graded 2 December). Null test PASS about 70%:
very bright stars (G < 6) carry calibration noise that the jitter only partly absorbs. If both pass: 10-60 new true
masses, mostly PLANET and close to m sin i, maybe 1-5 BROWN_DWARF or STELLAR companions hiding as RV "planets", and
5-15% of detections RV-INCONSISTENT. Non-detections give upper limits well below 13 M_J for most of the rest.

## Seen before freezing

Gaia DR4 epoch astrometry of upsilon Andromedae, 47 UMa, epsilon Eridani and beta Pictoris (earlier pre-registered
tests in this repository). DPAC rows for 47 UMa (supp: Orbital and OrbitalAlternative, P about 1165 d, a0 0.318 mas)
and upsilon Andromedae (supp: P 1247 d, a0 0.533 mas). One `gaia_exoplanet_candidates` row: 47 UMa is
Gaia-ASOI-07505. The DR4 orbit catalogue rows graded on 2 December (HIP 5763, 14 Her, Xiao et al. hosts). No other
epoch data and no target list from the archive query have been seen. Those stars stay in the screen if they qualify,
and their grades will be marked as seen before.

## Limits

RV elements are fixed at the archive's composite values; wrong T_p or e can shrink or bias an orbit. The planets are
treated as dark, with the host mass and archive parallax fixed. Unmodelled long-period companions are only partly
absorbed by the acceleration terms. DR4 spans about 66 months, so orbits longer than the baseline (P up to 3000 d) are
partly degenerate with proper motion and acceleration. The validation uses the same Gaia data as DPAC. The archive
changes over time; the job saves the snapshot it used.

## Credit

Gaia Collaboration and DPAC (Sahlmann et al. 2026; Segransan et al. 2026; Gaia Collaboration, Sozzetti et al. 2026,
catalogue); Handley et al. 2026 (CLS-Gaia I, arXiv:2611.40217, and II); Lammers, Espinoza-Retamal & Winn 2026;
Lammers & Winn (DR4 yield forecast); the NASA Exoplanet Archive; the RV surveys behind every planet in it.
