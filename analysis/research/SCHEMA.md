# Star research brief (shared by all research agents)

Context: a static website ("Farthest Stars") labels objects in two real photographs of the zenith sky
(Cassiopeia / Andromeda / Perseus / Cepheus) taken from near Reykjavík, Iceland at about 21:30 UTC on
8 December 2026. Every star you receive has ALREADY been verified to be in the photographs by
astrometry (the catalogue position lands on a real star of the right brightness and colour). Your job
is the facts on its information card. ACCURACY IS THE ONLY THING THAT MATTERS: a missing value is fine,
a wrong value is not.

## Sources, in order of preference
1. SIMBAD (https://simbad.cds.unistra.fr/simbad/sim-id?Ident=HD+12345) — Gaia DR3 / Hipparcos parallax, spectral type, V, v sin i measurements table.
2. Primary literature (ADS / arXiv / journal pages) for radius, mass, Teff, luminosity, rotation period, age, companions.
3. NASA Exoplanet Archive for planets.
4. Wikipedia ONLY as a pointer to the primary reference it cites; when you use a Wikipedia number, name the paper it cites and check it if you can.
Every numeric value needs at least one source URL; give two independent sources when you can, and mark `"confirmed_by": 2` when two independent sources agree within their errors.

## Distance rules
- Prefer Gaia DR3 parallax if its relative error is < 10 % and the star is fainter than V≈3 (Gaia saturates on very bright stars); otherwise Hipparcos 2007 (van Leeuwen) parallax.
- For supergiants/hypergiants with poor parallaxes, use the best literature distance (e.g. OB-association or cluster membership, Gaia DR3 cluster distances, spectroscopic distance) and say which method; give the range.
- Report the parallax (mas) and its error, so distance = 1000/parallax pc can be recomputed (1 pc = 3.26156 ly).

## Rotation rules
- Report v sin i (km/s) with source. Report a rotation PERIOD only if it is actually measured (photometric/spectropolarimetric/starspot/interferometric) or published; give method and source. Never invent a period from v sin i yourself; if only v sin i is known, say so (`rotation_period_days: null`).

## Output
Write a JSON array to the output path you are given. One object per star, keys:
```
{
 "hip": 746, "designation": "β Cas", "proper": "Caph",
 "identity_check": "SIMBAD main id + HD/HIP cross-ids you confirmed match",
 "spectral_type": "F2 III", "v_mag": 2.27,
 "parallax_mas": 59.58, "parallax_err_mas": 0.09, "parallax_source": "Hipparcos 2007",
 "distance_ly": 54.7, "distance_ly_err": 0.1, "distance_method": "parallax" | "cluster" | "spectroscopic" | ...,
 "teff_k": 7079, "radius_rsun": 3.5, "radius_err": 0.1, "mass_msun": 1.9, "luminosity_lsun": 27.3,
 "vsini_kms": 70, "rotation_period_days": 1.12, "rotation_method": "...",
 "age_myr": 1100, "multiplicity": "spectroscopic binary, P=27 d", "variability": "δ Scuti, 0.10 d",
 "planets": "..." or null,
 "fun_fact": "One or two plain sentences (no hype, no jargon) that are TRUE and checkable, for a general audience.",
 "light_left_year": 1971, "earth_event": "short, true, verifiable event from that year (±1 yr), phrased like 'Apollo 15 astronauts drove the first car on the Moon'", "earth_event_source": "url",
 "sources": {"parallax": ["url"], "radius": ["url", "url"], "rotation": ["url"], ...},
 "confirmed_by": {"distance": 2, "radius": 1, ...},
 "caveats": "anything uncertain or disputed"
}
```
Use null for anything you could not source. Numbers must be the published values (with units as above), not your own estimates. light_left_year = round(2026.9 − distance_ly) (negative = BC); skip earth_event if the distance uncertainty is more than ~5 % of the distance or more than ~30 years.
Do not modify any file other than your output file. Return a short summary: how many stars done, which values you could not source, and any star whose identity or catalogue data looked wrong.
