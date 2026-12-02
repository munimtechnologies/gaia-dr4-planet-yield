# Amendment 2026-12-02: Campbell elements where DR4 gives no Thiele-Innes elements

Written on release day AFTER reading DR4 rows by hand (see GRADING-2026-12-02-by-hand.md), so this is not a
pre-registered change; grades are reported both ways wherever it matters.

What DR4 does: `Orbital` and `AstroSpectroSB1` rows in `gaiadr4.nss_two_body_orbit` carry the Campbell elements
(semi_major_axis, inclination, pos_ascending_node, arg_periastron, each with an error) and leave the four
Thiele-Innes columns empty; `OrbitalAlternative*` rows carry both. Several stars have an `Orbital` and an
`OrbitalAlternative` row for the same orbit (periods equal to 5 decimals).

What the frozen graders do: fenggrade / xiaograde / doograde / fgsgrade take a0 and i from the Thiele-Innes
elements and return NO_THIELE_INNES (or, in fgsgrade, skip the row) when any is empty. pick_orbit chooses the
astrometric row whose period is closest to the reference period, which can land on the Campbell-only twin.

Rule from the next job version on (job code to follow in a later release; the frozen statistics are unchanged):
1. When the chosen row has no Thiele-Innes elements, use a0 = semi_major_axis and i = inclination from the
   catalogue (the same quantities the Thiele-Innes conversion yields), with sigma(a0) = semi_major_axis_error.
2. When two rows describe the same orbit (periods within 0.01 d), prefer the one with Thiele-Innes elements.
3. Report both the strict status and the Campbell-based grade.

Made with AI agents working in MV2's name.
