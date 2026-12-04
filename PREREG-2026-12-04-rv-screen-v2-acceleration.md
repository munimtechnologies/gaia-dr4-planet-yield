# Pre-registration, 4 December 2026 (v2): Gaia DR4 true masses of known RV planets, acceleration always fitted, with a blind arm

MV2, Munim, Inc. (mv2@munimtech.com). Text CC BY 4.0, code Apache-2.0 (`rvscreen2_ea.py`, `test_rvscreen2_ea.py`;
reuses `rvscreen_ea.py` v0.21.0 and `epseri_ea.py` v0.18.0 unchanged). Written by AI agents working in MV2's name; not
checked by a human expert. Frozen on 4 December 2026 (v2, ~21:00 UTC), after grading v1 and before any epoch data of
the blind arm are read. No earlier rule in this repository changes, and the v1 grade (UNVALIDATED) stands.

## Why a v2

The v1 screen (`PREREG-2026-12-04-rv-planet-true-masses.md`, graded in `GRADING-2026-12-04-rv-screen-v1.md`) passed
its validation against DPAC orbits (37 pairs, median abs(z) 0.48). It failed its null test: 6 of 84 stars (7.1%) gave
delta chi^2 >= 30 at a period where no planet is known. All six null periods were long (1313-2661 d). None of the six
stars had acceleration terms, and two of them have known M-dwarf companions within 1 arcsec (HD 196885 A, HD 8673).
v1 added acceleration only when a known planet has P > 3000 d.

**This design was chosen after seeing the v1 results.** The 84 stars whose epoch data v1 read cannot test it fairly.
So v2 grades its null test separately on stars nobody has looked at (the blind arm), and the blind arm must pass.

## What changes (and nothing else)

1. **Acceleration always.** Every star is fitted with two acceleration terms (seven astrometric parameters plus four
   Thiele-Innes constants per fitted planet).
2. **Lower target threshold.** Graded planets need a0_min = a0(m sin i) >= 0.05 mas (v1: 0.10). The other target rules
   are unchanged: discovered by RV, 100 <= P <= 3000 d. Companions with 50 <= P <= 3000 d and a0_min >= 0.03 mas
   are still fitted alongside.
3. **All null periods.** Each star is fitted once per eligible null period: v1's factors 1.618, 0.618, 1.272, 0.786,
   2.058 and 0.486 times its shortest graded period, each kept if it lies in 50-3000 d, is more than 10% from every
   known period and more than 5% from 365.25, 182.6 and 121.75 d (up to six per star, v1 used only the first). The
   null test counts **(star, null period) pairs**.
4. **Two arms.**
   - **SEEN:** the 84 stars whose DR4 epoch files v1 saved (`results/rvscreen-2026-12-04/epoch/`). The files are
     reused byte for byte.
   - **BLIND:** every other selected star, downloaded by this job from ESA DataLink. This includes the 35 v1 stars
     whose download failed, plus the new stars with 0.05 <= a0_min < 0.10 mas. Their epoch data have not been read
     by anyone working on this project.
5. **Downloads:** four tries per star (waits 60, 120, 180 s), 3 s between stars.

Unchanged and reused from v1: the archive snapshot v1 saved on 4 December (`archive_pscomppars.csv`, 5,956 rows), the
DPAC rows v1 saved for its 119 stars (new stars are looked up in the same four tables), the transit merging, the
jitter rule, the gates per star, the detection threshold (delta chi^2 >= 30 with the planet's four constants
removed), the RV check, the planet/brown-dwarf/stellar verdict, the definition of "new" (no row in any of the four
DPAC tables), and the validation rule.

## Controls: all three must pass, or no mass is claimed

1. **Validation against DPAC** (both arms pooled): at least 5 planets whose star has a DPAC two-body orbit within 15%
   of the RV period; median abs(z) <= 1.0 and at least 75% with abs(z) <= 2.
2. **Null test, BLIND arm:** at least 30 (star, null period) pairs, and at most 2% with delta chi^2 >= 30.
3. **Null test, SEEN arm:** the same rule. It is not a blind test, but a pipeline that still fails on the stars that
   motivated it should not be trusted.

**Headline:** VALIDATED with the list of new true masses (each marked seen or blind), or UNVALIDATED. If too few
blind stars download (fewer than 30 pairs), the blind null test is INSUFFICIENT and the headline is UNVALIDATED.

## Reported only, never graded

The null rate with only v1's first null period per star (per arm); null rates split by the archive's number of stars
in the system (`sy_snum` > 1 or not, fetched at run time); per planet, the largest null delta chi^2 of its star and
whether its own delta chi^2 beats all of them; validation by arm; upper limits; jitters; all download logs.

## What we expect (written before the blind data are read)

The blind arm has roughly 60-200 stars, of which perhaps 70-90% download. Seen-arm null test PASS: about 65%. Blind-arm
null test PASS: about 50%. Acceleration should remove most long-period false detections caused by companions, but
not those from wrong RV periods (HD 175167: DPAC 1272 d vs archive 1175 d) or from the extra scatter seen in v1
(15 of 84 stars at null delta chi^2 >= 10, against 3.4 expected). Validation PASS: about 85%. If everything passes:
15-40 new true masses, mostly planets within 2 sigma of m sin i, a few brown dwarfs, and fewer detections of long-period
(P > 1500 d) planets than v1, because acceleration absorbs part of their signal.

## Seen before freezing

Everything in v1's output: all fits, grades and null results of the 84 seen stars, including the 19 unclaimed
candidates listed in the v1 grading. Nothing of the blind arm: no epoch data, no target list at the 0.05 mas
threshold.

## Limits

The seen arm is not blind. Acceleration costs sensitivity for orbits as long as the ~66-month baseline. Close stellar
companions (< 1 arcsec) can shift Gaia's photocentre in ways a quadratic does not capture. RV periods, eccentricities
and periastron times are fixed at the archive's values, and a wrong one leaves real signal in the residuals. Both the
validation and the fits use the same Gaia data as DPAC.

## Credit

As in v1: Gaia Collaboration and DPAC (Sahlmann et al. 2026; Segransan et al. 2026); Handley et al. 2026 (CLS-Gaia I
and II); Lammers, Espinoza-Retamal & Winn 2026; the NASA Exoplanet Archive and the RV surveys behind it. Stellar
companions: Chauvin et al. 2011 (HD 196885 B), Roberts et al. 2015 (HD 8673 B).
