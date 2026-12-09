# Analysis

These scripts look for every catalogued star in each photograph and check that the picture really shows it. The stars that pass are the ones the Stars button shows on each photograph's page, and the numbers here are the ones in each page's Checked section. The scripts read the full-size pictures in `../public/img/` and the site's plate solutions in `../public/assets/solutions.js`. They write `../public/assets/stars/<slug>.json` and `results.json`.

Nothing here runs on the site or in CI.

## Run

```sh
pip install -r requirements.txt   # tested with numpy 2.5, scipy 1.18, pillow 13, astropy 8
./run.sh fetch                    # the catalogues, about 330 MB, into cat/
./run.sh solve check site         # fit, check, and write the site's star files
./run.sh jpl                      # optional, needs the network: asteroids and comets from NASA/JPL, into research/
./run.sh gaia                     # optional, needs the network and lsdb: Gaia DR3 and TESS checks, into research/
```

Each step can also run alone:
- `solve`: fits this pipeline's own lens model to each picture. It takes about a minute, and writes `out/` and `solution/`.
- `check`: runs every check against `solution/`. It takes about 15 minutes, and writes `out/`.
- `site`: writes the star files, the numbers in each page's Checked section, and `results.json`.

## Catalogues

| catalogue | used for |
|---|---|
| AT-HYG v3.2 (astronexus) | Tycho-2 and Hipparcos positions and proper motions, Gaia DR3 or Hipparcos distances, to V 12.5 |
| HYG v4.1 | Hipparcos distances for V ≤ 4, where Gaia is unreliable; Gliese names; known variable stars |
| OpenNGC | clusters, nebulae and galaxies |
| Stellarium `ssystem_minor.ini` | orbits of asteroids and comets |
| NASA/JPL Small-Body Identification | asteroids and comets in the frames on the night (`./run.sh jpl`) |
| Gaia DR3, STScI's copy on Amazon S3 (`stpubdata`, HATS format) | sources Tycho-2 lacks; researched temperatures and rotation speeds (`./run.sh gaia`) |
| TESS Input Catalog and 2-minute light curves, same bucket | researched rotation periods (`./run.sh gaia`) |
| GCVS 5.1, Stellarium's `gcvs.cat` | names, types and ranges of variable stars |

## Pipeline

| step | script | output in `out/` |
|---|---|---|
| detect stars, first fit | `solve2.py` | `*_det2.npy`, `*_solve.json` |
| lens model | `solve3.py`, `physfit.py`, `solve4.py`, `rmax2.py` | `*_final.json`, copied to `solution/` |
| check every star | `verify2.py` | `*_verify2.json` |
| decoys | `decoy.py` | `decoy.json` |
| proper motion | `pmtest.py`, `spotcheck.py` | `pmtest.json`, `spotcheck.json` |
| variable stars | `varstars.py`, `blindvar.py` | `varstars.json`, `blindvar.json` |
| new objects | `discover.py`, `minorbodies.py`, `farthest.py`, `galaxymap.py`, `clusters.py` | one JSON each |
| researched facts | `crosscheck.py` reads `research/out_*.json` | `merged.json` |
| against Gaia DR3 and TESS | `transients.py`, `gaia_facts.py`, `tess_rotation.py` | `research/transients.json`, `gaia_facts.json`, `tess_rotation.json` |
| site | `build_site_data.py` | `../public/assets/stars/*.json`, `results.json` |

**Lens model.** A tangent-plane projection, radial distortion `1 + k1 r² + k2 r⁴ + k3 r⁶`, an affine map to pixels, and a smooth grid of residual corrections (48 × 32 cells). It is fitted to Tycho-2 stars at their positions on the night (epoch 2026.94). Star matching starts from the site's astrometry.net solution for the same picture. Everything after that is fitted here, and its accuracy is measured on stars left out of the fit.

**A star passes when all of these hold:**
- **Position:** a peak of light within 2 px of where the star was on the night (3 px for V < 3).
- **Signal:** at least 8 times the noise.
- **Brightness:** within max(1.2 mag, 3σ) of its catalogue V. This is checked only for V > 4.5, because brighter stars saturate.
- **Colour:** within 3σ of its catalogue B−V. Skipped for saturated stars.
- **Alone:** no comparably bright catalogued star within 10 px.

**Drawn on the site.** A star is drawn from its sky position with the site's own plate solution, as every marker is. A star that the site's solution would place more than 6 px (the `npm run label` tolerance) from the light measured here is left out.

## Results

Numbers from `results.json`. The two photographs are the wide one (`cassiopeia-to-andromeda`, 17 mm) and the close-up (`cassiopeia`, 56 mm).

| | wide | close-up |
|---|---|---|
| catalogued stars looked for | 10,289 (to V 9) | 4,012 (to V 10) |
| passed every check | 6,091 | 3,193 |
| shown on the site | 5,868 | 3,182 |
| left out (site solution more than 6 px off) | 223 | 11 |
| stars the lens model is fitted to | 14,351 | 5,811 |
| lens model on stars left out of the fit, median / 95% | 0.38 / 1.10 px (19″) | 0.30 / 0.93 px (4.9″) |
| site solution against the measured star, median / 95% | 1.71 / 2.95 px | 1.96 / 3.96 px |
| decoys that passed | 0.62% of 49,287 | 0.54% of 19,045 |
| measured brightness against catalogue V (Spearman) | 0.92 | 0.89 |
| measured colour against catalogue B−V (Spearman) | 0.92 | 0.93 |

**Decoys.** `decoy.py` moves every catalogued star 25 to 40 px and runs the same checks. About 0.6% of decoys pass, and nearly all of those land on another catalogued star, usually one fainter than the stars looked for. In the wide photograph, 37% of decoys land within 3 px of a catalogued star, and 306 of the 307 that pass do. None of the 9,813 decoys more than 6 px from every catalogued star pass (1 of 14,550 in the close-up). So the test measures how often the checks take a neighbouring star for the one looked for, not how often empty sky passes. Applied to the 10,289 stars looked for in the wide photograph, 0.62% is about 64 such mix-ups, about 1 in 92 of the 5,868 stars shown. Decoys keep the blend flag of the star they were moved from.

**Proper motion.** Stars that moved at least 1.2 px since the J2000 catalogue epoch sit where they are in 2026, not where they were in 2000. That is a check the plate solution cannot fake. In the close-up, all 8 such stars are closer to their 2026 positions (median 0.23 px) than to their 2000 positions (2.69 px). μ Cas moved 6.43 px, and is 0.52 px from its 2026 position and 6.84 px from its 2000 one. In the wide photograph, μ Cas is 0.18 px from its 2026 position against 1.88 px, and Groombridge 34 A is 0.26 against 1.65 (it moved 1.63 px).

**Site solution.** The site draws stars with its own plate solution from `npm run solve`, a third-order distortion polynomial. In the wide photograph it places stars a median 1.71 px from where this pipeline measures them, 95% within 2.95 px. The 17 mm lens bends the corners more than a third-order polynomial follows, so 223 stars there would land more than the 6 px label tolerance from their light, and are left out. The site keeps the third-order solution because `npm run solve` reproduces it. The close-up keeps its order-3 solution too, a median 2.0 px off with 11 stars left out.

**Variable stars.** `blindvar.py` compares the brightness of 552 stars measured in both photographs. No star changed between the two. Among stars only in the wide photograph, two are more than 0.8 mag fainter than the catalogue in every aperture and comparison set: S Cep and V Cas, both known long-period variables. R Cas, another long-period variable, measures about V 8.2. A star that seemed brighter than the catalogue (HIP 115542) is inside the cluster M52, where neighbouring stars add light. No unknown variable was found.

**Asteroids and comets.** The NASA/JPL Small-Body Identification service lists one body brighter than V 13 in either frame on the night: (96) Aegle, at V 12.7, too faint to see here. Stellarium's orbits agree.

**Unlisted sources.** `discover.py` looks for compact sources brighter than about V 10 with no Tycho-2 star within 4 px. The close-up has none. The wide photograph has six. Four are the nuclei of M31, M32, M110 and M33. Gaia DR3 identifies the other two, at the right edge of the frame. One is a close pair of stars, Gaia DR3 296107758490073216 and a companion 13″ away (G 10.3 and 11.1). The other is V And, a Mira variable: Gaia DR3 363994423887868672, G 10.3, flagged as variable by Gaia, with a GCVS range of V 9.0 to 15.2. V And is so red that Tycho-2, which measured blue and visual light, does not list it.

**Supernovae, novae and other new objects.** `transients.py` goes deeper. It takes every compact source with no Tycho-2 star within 4 px, to V 12 in the close-up and V 11 in the wide photograph, and checks it against Gaia DR3, which lists stars far fainter than these photographs show. Gaia explains 2,380 of the close-up's 2,383. Among them are 22 variable stars named in the GCVS, such as the Miras AD Cas and HI Cas. The other three are at the limit, V 11.3 to 11.7. Two are pairs of faint knots, like the image's noise grain, and one is a ring with a dark centre, which is no star's image. Gaia's stars within 2 px of them add up to only G 14.8 to 15.4. That they are also in the first processing proves nothing, because both processings come from the same frames. In the wide photograph, the four sources Gaia does not explain are the nuclei above and a bright patch in M31's disk. So nothing new is in the close-up brighter than about V 12, or in the wide photograph brighter than about V 10: no nova, and no supernova in M31 or M33.

**Researched facts against Gaia and TESS.** `gaia_facts.py` finds 85 of the 92 researched stars in Gaia DR3 by their source_id. Where both give a value, the researched temperature agrees with Gaia's `teff_gspphot` within 10% for 13 of 13 stars (median ratio 1.00). The researched v sin i agrees with Gaia's line broadening, `vbroad`, for 18 of 19 (rank correlation 0.95). The other, ι And, is below `vbroad`, which also includes other line broadening, so it still holds as the lower limit its card gives. Gaia gives no temperature for most of the rest, which are too bright for it. `tess_rotation.py` looks for the researched rotation periods in NASA TESS light curves. For α Lac (0.7085 days) and ι Cas (1.74 days), the claimed period is the strongest signal across 8 and 10 sectors (0.7078 and 1.7403 days), and their cards say so. ζ Cas's 5.37 days is the second-strongest signal. TESS cannot test the others. β Cas's light is dominated by its 2.4-hour pulsation, and the periods of HR 511, HR 8832 and λ And are close to or longer than a TESS sector.

**The farthest light.** `farthest.py` measures the light at every catalogued galaxy in the wide photograph, with the stars masked. `galaxymap.py` then checks that the light peaks at the galaxy's catalogued position and not somewhere nearby. IC 342, 11 million light-years away, passes. Its light stands 7.6 times the scatter of the same measurement in the surroundings, and peaks within 5 px of its catalogued centre in both processings of the frames. It is the farthest object shown. NGC 2300 and NGC 2336, about 100 million light-years away, are flagged at the left edge of the wide frame but fail: each has a spot at least as bright within 90 px, and in the first processing of the same frames both are weak (1.9 and 2.9 times the scatter).

## Limitations

- **Saturated stars:** the brightest stars in the close-up are saturated, so their centres can be a pixel or two out, and the brightness and colour checks skip them.
- **Faint stars:** below about V 8.5 (wide) and V 10 (close-up), most stars are too faint to pass the signal check. A star that is not shown can still be in the picture.
- **Researched facts:** sizes, temperatures, spins and distances in `research/out_*.json` were gathered from the literature by research agents, then checked again against SIMBAD, Gaia DR3 and the cited papers. Distances use Gaia DR3 unless its fit is poor (RUWE) or an orbital parallax is better. A spin speed is shown only where modern measurements support it as a lower limit: the Bright Star Catalogue's 1970 values, many of them upper limits, are not used. `crosscheck.py` tests every fact against AT-HYG distances, the Stefan–Boltzmann law and v sin i, and facts that fail are not shown. Each card lists its sources.
- **The site's plate solutions:** both are third order, so 223 stars in the wide photograph's corners and 11 in the close-up's are left out. See Site solution above.
- **Variable-star phases:** the GCVS ephemerides are years old. Extrapolated to the night, they put V Cas and R Cas near maximum, which the photograph does not show. Mira cycles drift too much over 10 to 17 cycles for that to test anything, and AAVSO's recent observations were not reachable.
- **Independence:** the two processings of each photograph come from the same frames, so they are not independent data. The two photographs were taken minutes apart with different focal lengths, and are.
