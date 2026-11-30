# Prior-work check, 2026-11-30 (Xiao et al. 2026 coplanarity vs Gaia DR4)

Made with AI agents working in MV2's name.

Searches (2026-11-30, about 19:30 UTC):

1. arXiv abs page and HTML of arXiv:2609.01377 (v1, 1 September 2026, accepted to ApJL): the only DR4 statement is
   the general one in the abstract; no per-system DR4 prediction and no pre-registered test.
2. Web search: "Gaia DR4" mutual inclination transiting planet outer giant prediction TOI-969 / WASP-81 /
   HD 50554 / TOI-1736 astrometric orbit. Found: Espinoza-Retamal, Zhu & Petrovich 2023 (arXiv:2309.08665,
   population yield simulations for TOIs, no grading of Xiao's values); HD 65216 DR4 prospects (arXiv:2610.02783,
   not in this sample); HD 73344 discovery paper (arXiv:2408.09614, the outer giant's 3D orbit from RV +
   Hipparcos-Gaia); Do Ó et al. 2026 (arXiv:2609.37160, graded separately in v0.4.0). No DR4 grading of any of
   the 19 systems (DR4 is not public until 2026-12-02).
3. Gaia@AIP TAP, `gaiadr3.gaia_source` for the 19 DR3 ids: all `non_single_star = 0`; so no Gaia orbit or
   acceleration solution of any of these hosts was public before DR4.
4. NASA Exoplanet Archive TAP (`pscomppars`): host DR3 ids, parallaxes, G and masses for the 19 systems.

What is new: the first pre-registered, per-system test of published RV + Hipparcos-Gaia inclinations of outer
giants in transiting systems against Gaia's own orbits, with forced-miss controls, frozen before the data exist.
Earlier Hipparcos-Gaia inclinations of pi Men b (for example Xuan & Wyatt 2020; De Rosa et al. 2020; Damasso et
al. 2020) used the same kind of data as Xiao et al. and are not an independent check.
