# Scoop check: Do Ó et al. 2026 outer-giant candidates vs Gaia DR4 (2026-11-30, about 14:30 UTC)

Question: has anyone tested or pre-registered a Gaia DR4 test of the 29 candidates of arXiv:2609.37160?

Searches:
1. arXiv API `all:"outer giant" AND all:Gaia`, newest 12: the newest entries are arXiv:2611.16782 (WASP-4,
   TTV+RV+astrometry; DR4 only simulated) and 2610.25152 (CORALIE hot-Jupiter companions, RV only). Neither follows
   up the 29 candidates. 2609.37160 itself asks for "joint orbit analysis with Gaia DR4".
2. Web search: "Astrometric Evidence for Outer Giant Planets in Known Exoplanet Systems" Do Ó Gaia DR4. Only
   the paper (arXiv, alphaxiv, Kavli preprint listing) comes up; no follow-up and no DR4 prediction per star.
3. Web search: "HIP 5763" planet companion astrometry. This finds Paredes et al. 2021 (CHIRON discovery of
   HIP 5763 b, 0.51 M_J sin i, 30 d), arXiv:2411.06705 (RUWE 1.83 implies about 29 M_J if caused by b; it notes the
   tension) and 2609.37160. Nobody has published an orbit for an outer companion.
4. By hand: Gaia DR3 (Gaia@AIP) has no non-single-star solution for any of the 29 (`non_single_star = 0`).
   HD 20794 is missing from `hipparcos2_best_neighbour` and was matched by a cone search.

Closest prior work: Do Ó et al. 2026 (the candidates; no DR4 data); An, Brandt, Brandt & Venner 2025
(arXiv:2508.08374; checks Hipparcos-Gaia + RV fits against DR3 accelerations, a different sample).
What is new: a frozen, pre-registered rule to grade these candidates on Gaia DR4's own data, against a matched
base rate, set before DR4 is public.
