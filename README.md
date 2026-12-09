# Observable Universe

Nuno Gonçalves's astrophotography log. The home page lists the photographs. Each photograph has its own page with a zoomable picture, marked objects, capture details and a single-frame comparison.

Live at https://universe.nunocgoncalves.com, deployed on Vercel.

## Layout

```
public/                    everything that is served, and nothing else
  index.html               the hub: one entry per photograph, newest first
  <slug>/index.html        a photograph's page; <body data-photo="<slug>"> names its catalogue entry
  assets/catalog.js        the objects and their sky coordinates, and what each photograph marks
  assets/solutions.js      which piece of sky each photograph shows; written by `npm run solve`
  assets/wcs.js            sky to picture and back, from a solution
  assets/explorer.js       the zoomable picture, the objects table, the layer of checked stars, the comparison slider
  assets/stars/<slug>.json every star in a photograph that passed every check; written by analysis/
  assets/site.css          all styles
  img/                     the pictures
tools/                     solve, label and lookup: the labelling tools, run from npm
analysis/                  measures every catalogued star in each picture: the numbers behind the stars layer
tests/                     end-to-end tests driven by the catalogue, and a check of the sky maths
.agents/setup              prepares an Amp orb: dependencies, the plate solver, its star index
vercel.json                hosting: serves public/, no build, no install
```

The site is static. There is no build step and no runtime dependency; Node is used only to run the tools and the tests.

## Develop

```sh
npm install     # once: installs the test runner and the picture library the tools use
npm run dev     # serves public/ at http://localhost:4173
npm run label   # checks every marker against its picture
npm test        # runs the tests on desktop and phone profiles
```

`npm test` starts its own server. It needs a browser: run `npx playwright install chromium` once, or set `CHROME_PATH` to a Chrome you already have. In an Amp orb that is `CHROME_PATH=$(ls -d ~/.agent-browser/browsers/chrome-*/chrome | tail -1)`.

CI runs `npm run label` and `npm test` on every push to `main` and on pull requests.

## Labelling

No position in a picture is typed by hand. An object has sky coordinates, a photograph has a plate solution, and the site works out where each marker goes from the two. Three commands do the work:

```sh
npm run solve [-- <slug>]     # finds which piece of sky a photograph shows, from its stars alone; about 5 seconds
npm run label [-- <slug>]     # checks every marker against the picture and lists what else is in the frame
npm run lookup -- "<name>"    # an object's coordinates from SIMBAD, in the form the catalogue stores, with its distance by parallax
```

`solve` needs [astrometry.net](https://astrometry.net) installed (`sudo apt-get install astrometry.net`, or `brew install astrometry-net`); it downloads its 11 MB star index on first use. `label` and `lookup` work without it, but `label` then cannot list objects that are not in the catalogue yet.

To label an object in a photograph:

1. Run `npm run label -- <slug>`. It lists the catalogue objects in the frame that the photograph does not mark, then named stars and deep-sky objects in the frame that are not in the catalogue. It measures those too and draws them on `out/labels/<slug>-candidates.jpg`, so you can see what each would look like before adding it.
2. For an object not in the catalogue, add an entry to `O` in `public/assets/catalog.js`. Take `ra` and `dec` from `npm run lookup`, using the name SIMBAD knows it by, such as `"eta Cas"` or `"NGC 869"`. The coordinates in the candidate list are where the star was in 2000, which is enough to find it but can be several pixels out today. Set `star: true` for a single star. Check the distance and every fact against a source before writing them.
3. Add the id to the photograph's `spots`, with the zoom the view flies to: 4 for a bright star, 6 for something small or faint.
4. Run `npm run label -- <slug>` again and open `out/labels/<slug>.jpg`. The work passes when the command exits without problems and every crosshair on the sheet sits on its object. The command measures stars itself. Clusters, nebulae and galaxies have no single centre, so the sheet is the only check they get.
5. Open the page in a browser at desktop and phone widths. Where labels collide, give the id a place in `sides` (`'left'`, `'upper-left'`, `'above'` or `'below'`) to move its label from the right of the marker, or give it a `minz` to hide the label until the view is zoomed in.

The rest of the catalogue follows the same idea:

- An object too large for one position, such as the Milky Way, has no `ra` and `dec`. Each photograph says where its label points with a `where` entry.
- A constellation line is a pair of ids in `LINES`. A photograph draws it when both ends are in its frame. A line through a star that has no marker needs that star in `WAYPOINTS`.
- `label` fails when a star marker is more than 0.125% of the picture's width from the star it measures (6 pixels at 4800 wide), or when any marker is outside the frame.
- A star marker that fails is never fixed by nudging it. Check its coordinates with `npm run lookup`. If they are right, leave the star unmarked and say why. There are two known causes: the solution is weakest in the far corners of a wide picture (stars there land up to 11 pixels out at 17 mm), and the check measures the brightest star near the marker, so a star with a brighter neighbour within 0.6% of the picture's width is measured against the neighbour.

## Checking the stars

Each photograph's page can show every catalogued star that the picture really contains, and says how each one was checked. `analysis/` produces them in Python. The site only reads its output, and neither the site nor CI runs it.

```sh
cd analysis
pip install -r requirements.txt
./run.sh fetch    # the star catalogues, about 330 MB, into analysis/cat/
./run.sh solve    # fits its own lens model to each picture, starting from the site's plate solution
./run.sh check    # looks for every catalogued star in each picture and runs every check
./run.sh site     # writes public/assets/stars/<slug>.json and the numbers in each page's Checked section
./run.sh gaia     # optional, needs the network: checks against Gaia DR3 and NASA TESS, into analysis/research/
```

Run `solve`, `check` and `site` after `npm run solve` for a replaced picture. Run `./run.sh fetch` once.

How a star passes, and what else was checked:
- **Where it is.** A star passes only if there is light within 2 pixels of where the star was that night. That is its catalogue position moved on by its own motion through space.
- **Is it real?** The light must also be bright enough to be sure of, as bright and as coloured as the catalogue says, and not confusable with a neighbour.
- **Could chance pass it?** The same checks are run on catalogue stars moved to places they are not, to measure how often chance would pass one.
- **Where is it drawn?** A star is drawn from its sky position with the photograph's plate solution, like every marker. A star the solution would place more than 6 pixels from the light that was measured is left out.
- **What else is there?** Every source the catalogue does not explain is checked against Gaia DR3, to find supernovae, novae or anything new. The researched temperatures, rotation speeds and spin periods are checked against Gaia and NASA's TESS where those measured them.

`analysis/README.md` has the details and the results, and `analysis/results.json` has every number. `npm test` checks that each page's Checked section shows the numbers in its star file.

## Adding or replacing a photograph

1. Put the pictures in `public/img/`: full size, a 1600 px preview, the stacked comparison and the single frame. When replacing a file, change its `?v=` number wherever it is referenced.
2. For a new photograph, add an entry to `photos` in `public/assets/catalog.js` shaped like the others, with `spots`, `tour`, `sides` and `minz` empty. Copy an existing photograph folder in `public/` to the new slug and edit its text, and add the entry to the top of the list in `public/index.html`.
3. Run `npm run solve -- <slug>`, then label it as above. A replaced picture needs only the solve and the label check: its markers follow the new solution. Then run `analysis/run.sh solve check site` for its stars (see Checking the stars).
4. Run `npm test`. The tests read the catalogue, so a new page is covered without changing them.

## Working rules

- Only `public/` is served. Tools, tests and notes live outside it.
- Keep it static: ask before adding a build step or a dependency the site needs at run time.
- Never type a position in a picture. `catalog.js` says what each photograph marks and where objects are in the sky, `solutions.js` is written only by `npm run solve`, and positions are worked out from the two.
- Pictures are cached for a year. When a file in `public/img/` changes, change its `?v=` number wherever it is referenced, and run `npm run solve` for that photograph.
- RAW files and full-size masters do not go in git. Masters are published as GitHub release assets.
- The site states only what the capture data supports. Do not invent places, dates or biography.
- Check a change to a page in a browser at desktop and phone widths, and run `npm run label` and `npm test`, before pushing.
