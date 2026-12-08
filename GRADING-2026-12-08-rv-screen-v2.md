# RV screen v2 (acceleration model): outcome, graded 8 December 2026

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0. Graded by AI agents working in
MV2's name by the frozen rules of `PREREG-2026-12-04-rv-screen-v2-acceleration.md` and
`NOTE-2026-12-04-rv-screen-v2-run-rule.md`. No human expert has checked this.

**Headline: UNVALIDATED. No true mass from this screen is claimed.**

The run (Inspiron unit `mv2-rvscreen2`, public commit `9724c788`, gate opened 2026-12-05 04:13 UTC)
finished with exit 0; all 7 unit tests passed. Files: `results/rvscreen2-2026-12-06/`.

| Gate | Rule | Result |
|---|---|---|
| Validation against DPAC orbits | median abs z <= 1.00 and >= 75% within abs z <= 2, >= 5 pairs | 42 pairs, median abs z 0.62, 95.2% within 2: PASS |
| Null test, seen arm | false-detection rate <= 0.02 over >= 30 (star, null period) pairs | 8 / 410 = 1.95% (84 stars): PASS |
| Null test, blind arm | same | 7 / 167 = 4.19% (32 stars): **FAIL** |

Because the blind null arm failed, the frozen headline rule makes the whole screen UNVALIDATED:
67 planets measured, 18 not in the DPAC tables (6 of them in the blind arm), 48 upper limits and 6
flagged RV-inconsistent are all reported as unvalidated numbers, and `new_true_masses` is empty.
The blind arm also finished only 32 of its 114 host stars. With the acceleration term the seen arm passes
its null gate but the blind arm does not, so long-period false alarms remain the weak point of this
method on 5-year DR4 epochs.

Most planets in the screen have DPAC solutions already (Gaia Collaboration DR4 RV and orbit tables;
Kervella et al. 2026, arXiv:2612.03619, within 10 pc). This lane is closed as a discovery lane.
