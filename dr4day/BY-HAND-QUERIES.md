# DR4 day by-hand queries (v0.6.0, written 2026-11-30 ~23:50 UTC, before DR4)

Use only if the compute queue cannot run `job_hg.py`. Label every by-hand number "by hand, same frozen rules".

Endpoint: https://gaia.aip.de/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=<URL-encoded ADQL>
(ESA: https://gea.esac.esa.int/tap-server/tap/sync, same parameters; an anonymous sync query over ~30 s returns at most
2,000 rows). Expected schema `gaiadr4` (ESA's draft example query); partner archives may differ.

## Step 0: confirm the tables before reading any row

SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'

Write down which of these exist: nss_two_body_orbit, nss_two_body_orbit_supp, nss_multiple_orbits,
nss_multiple_orbits_supp, nss_acceleration_astro, nss_acceleration_astro_supp, nss_masses, nss_masses_supp,
dr3_neighbourhood, gaia_exoplanet_candidates, rv_combined_orbital_solutions, rv_constrained_single_systems,
rv_constrained_multiple_systems. Then read the columns of nss_multiple_orbits:

SELECT column_name FROM tap_schema.columns WHERE table_name = 'gaiadr4.nss_multiple_orbits'

and note how orbits are laid out (suffix _1/_2, prefix orbit_1_, or one row per orbit).

## Step 1: DR3 -> DR4 (nearest neighbour only)

SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN (<ids>)

Keep, for each DR3 id, the row with the smallest angular_distance (all on an exact tie).

## Step 2: every orbit and acceleration row

For EACH existing table T among the four orbit tables and the two acceleration tables:
SELECT * FROM gaiadr4.T WHERE source_id IN (<DR4 ids>)
Split multiple-orbit rows into orbits as in dr4tables.components. A component with all four Thiele-Innes elements is
astrometric.

## Samples (DR3 ids)

Xiao 19 (v0.5.0): 2086512227851023872,1380825667768742144,1560420854826284928,2248126315275354496,2009481748875806976,
4623036865373793408,666427539629086976,704967037090946688,2132086400701217792,2119602202081351168,
541725187117160960,2144184945615891712,5136559128264765184,4244243354278985472,12320268307415552,
3087206553745290624,2312679845530628096,3380479015342121600,5452634262730082176

Do Ó 29 (v0.4.0): 412783469966211456,3327980255695313792,5209903017765189760,5902750168276592256,5955305209191546112,
2159653734187847168,1759623813132980864,1779772947826839808,2783854903410922496,353030751066772480,
354077348697687424,5062172841616745856,4847957293278177024,4675222436007028608,4810594479418041856,
978086481343568128,875071278432954240,5270480576538756352,5461620846141553024,761300339243646848,
3738099879558957952,4432401099808805888,5951824121022278144,6718894388002453120,4261265619668314624,
2230429435107258752,6610107504955838336,6553614253923452800,2340155679036275200
Known-planet periods for the 10% exclusion: known_planets_doo26.csv.

Feng 44 (v0.3.0): HIP numbers in feng22_sample.csv -> gaiadr3.hipparcos2_best_neighbour -> Step 1.

## Grading by hand

Xiao: u=(A2+B2+F2+G2)/2, v=AG-BF, a0^2=u+sqrt(u^2-v^2), cos i=v/a0^2, dI=|90-i|; sigma(dI) approx (rms TI error /
a0) rad in degrees, floored at 1 deg, labelled "approximate sigma". Feng and Do Ó H2: masses as in fenggrade.m2_from_a0.
Do Ó H1 control (by hand): two COUNT queries over gaiadr3.hipparcos2_best_neighbour JOIN gaiadr3.gaia_source
(parallax > 10, 4.0 <= G <= 11.5, non_single_star = 0) JOIN gaiadr4.dr3_neighbourhood, all and flagged (any row in an
acceleration table, or an astrometric orbit), on ESA where both schemas live.
