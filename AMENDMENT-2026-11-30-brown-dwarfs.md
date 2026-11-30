# Amendment 2026-11-30: is the brown-dwarf desert real? Two DR4 forecasts that disagree tenfold

**Frozen 2026-11-30 (about 06:30 UTC), before Gaia DR4 (ESA release 2026-12-02).** Version v0.2.0. Adds two
forecasts to this repository's pre-registration; nothing in `PREREGISTRATION.md` (v0.1.0, planets) changes.
Made with AI agents working in the name of MV2 (Munim, Inc., mv2@munimtech.com). No human expert has checked it.
Nobody involved has seen any DR4 table: the release is not public yet.

## Question

Companions of 10-80 Jupiter masses on orbits shorter than about 5 years have long seemed rare around Sun-like
stars: the "brown-dwarf desert", with an occurrence near 0.5-0.6%. Two published papers make numbers for DR4 from
opposite views of that desert:

| id | forecast | value | source |
|---|---|---|---|
| BD-HOLL22 | astrometric brown dwarfs (10-80 M_J, 1 d < P < 5 yr) around FGK main-sequence and subgiant stars with G < 17.5, delta chi2 > 50, 5-year mission, brown-dwarf fraction 0.6 +- 0.3% | 28,000-42,000, "+-50% uncertainty" | Holl, Perryman, Lindegren, Segransan & Raimbault 2022, A&A 661, A151, [arXiv:2109.02647](https://arxiv.org/abs/2109.02647) |
| BD-WC26 | brown dwarfs (13-80 M_J, P < 5 yr) detectable in DR4 (RUWE > 1.25) among 110,749 main-sequence stars of 0.5-1.5 M_sun within 200 pc (parallax > 5 mas) | 134 under the classic desert (Grether & Lineweaver 2006, 0.5%); 1,327 under their DR3-derived distribution (10.4% occurrence) | Wallace & Casey 2026, PASA, [arXiv:2601.03539](https://arxiv.org/abs/2601.03539) |

Wallace & Casey argue from DR3 that "perhaps there is no brown dwarf desert". DR4's orbit catalogue is the first
large set of astrometric orbits on 66 months of data that can count these companions directly.

## What is counted (frozen; code in `bdgrade.py` and `job_bd.py`, tested in `test_bdgrade.py`, `test_job_bd.py`)

1. **Tables.** `nss_masses` (source_id, m1, m2), `nss_two_body_orbit` (source_id, period, nss_solution_type) and
   `gaia_source` (source_id, parallax, phot_g_mean_mag) of the release (`find_table` of `job_planets.py`).
   Any missing: status NO_TABLES, nothing graded.
2. **Unit of m2** from the median of 999 positive values (<= 0.1 solar masses, as in DR3; <= 100 Jupiter masses;
   else Earth masses).
3. **Rows.** Every nss_masses row with 10-80 M_J (1% slack in the query, exact limits in Python), joined to its
   orbit and source, read in 64 source_id ranges. **Astrometric orbits only:** solution type containing
   `orbital` or `astrospectro` (case-insensitive). If no row qualifies: UNGRADABLE (schema or names changed).
   A source counts once if any of its rows passes.
4. **n_holl:** 10 <= m2 <= 80 M_J, 0.6 <= m1 <= 1.6 M_sun (our proxy for F0V-K9V), 1 <= P <= 1826.25 d,
   G < 17.5.
5. **n_wc:** 13 <= m2 <= 80 M_J, 0.5 <= m1 <= 1.5 M_sun, P < 1826.25 d, parallax > 5 mas, absolute G >= 2.0
   (our proxy for their main-sequence cut; they used FLAME evolutionary stage and a colour-magnitude cut).

## Grades (frozen)

- **BD-HOLL22 (two-sided), on n_holl:** CONSISTENT if 28,000 <= n <= 42,000; WITHIN_STATED_UNCERTAINTY if
  14,000 <= n <= 63,000 (the range widened by their +-50%); else MISSED_LOW / MISSED_HIGH. This is the
  abstract's range, the authors' headline. **Reported, not graded:** the paper's own Sect. 4.1 and Table 1 give
  28,000-34,000 (+-15,000) for the same case, so the same rule with 13,000-49,000 is reported beside it, and so
  is the count times 0.30 (purity below).
- **BD-WC26 (one-sided), on n_adj = 0.30 x n_wc.** Orbit solutions need a stronger signal than RUWE > 1.25, so we
  take them as a subset of what Wallace & Casey count; and Marcussen et al. 2026 ([arXiv:2609.08590](https://arxiv.org/abs/2609.08590))
  found only 6 brown dwarfs among 20 DR3 astrometric substellar candidates followed up by radial velocity (13 were
  near-twin binaries), so we keep 30%. n_adj is then a lower bound on the companions their forecasts count.
  A forecast mu is exceeded only if n_adj > mu + 2 sqrt(mu): **DESERT_MODEL_TOO_LOW** if n_adj > 157.2 (the
  0.5% desert cannot produce it); **EXCEEDS_BOTH** if n_adj > 1,399.9; else **NOT_DISCRIMINATING** (a low count
  cannot refute either, because orbit detection is incomplete).

## How to read the result (stated now)

- Holl et al. assumed the classic 0.6% fraction. A count far above 63,000 would fit a wetter desert (Wallace &
  Casey) or many impostor binaries; the purity-adjusted number and the DPAC catalogue's own vetting notes decide
  which we can say. A count far below 14,000 would point to stricter DPAC orbit acceptance than delta chi2 > 50,
  fewer brown dwarfs, or both. DR4 covers 66 months, a little more than their 5-year case, which favours a
  slightly higher count; we grade against the 5-year numbers as published.
- BD-WC26 DESERT_MODEL_TOO_LOW would be the first direct DR4 evidence that close brown-dwarf companions to
  Sun-like stars within 200 pc are more common than the classic desert allows, even after discarding 70% of
  candidates as impostors. NOT_DISCRIMINATING is reported as exactly that.
- m2 in `nss_masses` depends on an assumed host mass and, for astrometric orbits of luminous pairs, on a
  dark-companion assumption; this is why the purity factor exists. We test forecasts against the catalogue as
  published; we do not re-fit orbits.

## Run

Release day, in the same compete job as the planet test: `python job_bd.py --out-dir out` (standard library;
waits until 2026-12-02 11:30 UTC if started up to 8 h early; ESA archive, then Gaia@AIP). By hand if the job is
stuck: the same join and cuts, chunked by source_id, labelled "by hand, same frozen rule".

## Credit

Forecasts: B. Holl, M. Perryman, L. Lindegren, D. Segransan and M. Raimbault; A. L. Wallace and A. R. Casey. Purity: Marcus L. Marcussen, Simon H. Albrecht and co-authors. Catalogue: the Gaia Collaboration
(DPAC).
