// Everything the photo pages know about the sky: the objects, where each is in the sky, and what each photograph marks.
// Nothing here says where an object sits in a picture. That is worked out from its sky coordinates and the photograph's
// plate solution (solutions.js, written by `npm run solve`), and `npm run label` checks the result against the picture.
import solutions from './solutions.js';
import { toPicture } from './wcs.js';

// Objects. dist is in light-years. ra and dec are ICRS degrees from SIMBAD (`npm run lookup`), with each star moved to
// where its proper motion has taken it. star: true marks a single star, which `npm run label` can measure in the picture.
const O = {
  milkyway: { name: 'Milky Way', kind: 'Our own galaxy', dist: null, distLabel: 'We are inside it',
        fact: 'This glow is the combined light of billions of stars too faint to see one by one, from a few hundred to many thousands of light-years away. Here we are looking outward, away from the centre of the galaxy, through the Perseus Arm. The dark lanes are clouds of dust hiding the stars behind them.' },
  achird: { name: 'Achird', kind: 'η Cassiopeiae · Sun-like star', dist: 19.3, distLabel: '19 light-years',
    fact: 'The nearest star labelled here. A yellow star a little larger than the Sun, with a small orange companion that circles it about every 470 years.', ra: 12.2914, dec: 57.8111, star: true },
  muCas: { name: 'μ Cassiopeiae', kind: 'Yellow dwarf', dist: 25, distLabel: '25 light-years',
    fact: 'One of the first stars found to be moving unusually fast: about 167 km/s against its neighbours. It is poor in heavy elements and is thought to be older than the disc of the Milky Way.', ra: 17.1131, dec: 54.9084, star: true },
  titawin: { name: 'Titawin', kind: 'υ Andromedae · Yellow-white star', dist: 44, distLabel: '44 light-years',
    fact: 'Three giant planets circle it. In 1999 it became the first star like the Sun known to have more than one. The name is Amazigh, after the old towns of Tétouan in Morocco and Tataouine in Tunisia.', ra: 24.1976, dec: 41.4026, star: true },
  errai: { name: 'Errai', kind: 'γ Cephei · Orange giant', dist: 45, distLabel: '45 light-years',
    fact: 'The name is Arabic for “the shepherd”. The Earth’s axis is slowly swinging towards it: from about the year 3150 it will be nearer the pole than Polaris.', ra: 354.8349, dec: 77.6336, star: true },
  caph: { name: 'Caph', kind: 'β Cassiopeiae · Yellow-white giant', dist: 54.7, distLabel: '55 light-years',
    fact: 'The western tip of the W. It spins so fast that one turn takes about 21 hours. The Sun takes about 25 days.', ra: 2.3022, dec: 59.1484, star: true },
  kurhah: { name: 'Kurhah', kind: 'ξ Cephei · Multiple star', dist: 101, distLabel: '101 light-years',
    fact: 'At least three stars: a close pair that circle each other every 820 days, and a third a little way off. The name is from the Arabic for a white blaze on a horse’s face.', ra: 330.9515, dec: 64.6287, star: true },
  ruchbah: { name: 'Ruchbah', kind: 'δ Cassiopeiae · White subgiant', dist: 99, distLabel: '99 light-years',
    fact: 'The name comes from the Arabic for “knee”. It is often listed as an eclipsing binary, but modern measurements find no dimming larger than a hundredth of a magnitude.', ra: 21.4584, dec: 60.2349, star: true },
  alaybasan: { name: 'Alaybasan', kind: 'β Trianguli · Double star', dist: 141, distLabel: '141 light-years',
    fact: 'The brightest star in Triangulum: two white giants that circle each other every 31 days. The name, from an old Arabian star group called the Two Joints, was approved in November 2025.', ra: 32.3873, dec: 34.9870, star: true },
  thetaCas: { name: 'θ Cassiopeiae', kind: 'White star', dist: 137, distLabel: '137 light-years',
    fact: 'It shares the old name Marfak, from the Arabic for “the elbow”, with μ Cassiopeiae beside it. It is about 2.5 times as wide as the Sun and some 650 million years old.', ra: 17.7786, dec: 55.1498, star: true },
  nembus: { name: 'Nembus', kind: '51 Andromedae · Orange giant', dist: 176, distLabel: '176 light-years',
    fact: 'Ptolemy placed it in Andromeda, Johann Bayer’s atlas of 1603 moved it to Perseus, and it was later moved back. Nobody knows where the name Nembus comes from.', ra: 24.4989, dec: 48.6274, star: true },
  yildun: { name: 'Yildun', kind: 'δ Ursae Minoris · White star', dist: 182, distLabel: '182 light-years',
    fact: 'The second star in the tail of the Little Bear. The name is from the Turkish yıldız, “star”. It spins once every 19 hours, fast enough to bulge at its equator.', ra: 263.0554, dec: 86.5869, star: true },
  castula: { name: 'Castula', kind: 'υ² Cassiopeiae · Yellow giant', dist: 196, distLabel: '196 light-years',
    fact: 'Castula is Latin for a kind of woman’s tunic, and the name stands beside this star in Johann Bayer’s atlas of 1603. A giant about ten times as wide as the Sun.', ra: 14.1649, dec: 59.1807, star: true },
  mirach: { name: 'Mirach', kind: 'β Andromedae · Red giant', dist: 197, distLabel: '197 light-years',
    fact: 'Stargazers use it as a signpost: hop up two stars from Mirach and you land on the Andromeda Galaxy. The line in the photo follows that path.', ra: 17.4346, dec: 35.6197, star: true },
  adhil: { name: 'Adhil', kind: 'ξ Andromedae · Orange giant', dist: 223, distLabel: '223 light-years',
    fact: 'The name comes from the Arabic for “the train”, as of a robe. An ageing giant about ten times as wide as the Sun.', ra: 20.5854, dec: 45.5288, star: true },
  schedar: { name: 'Schedar', kind: 'α Cassiopeiae · Orange giant', dist: 228, distLabel: '228 light-years',
    fact: 'A giant about 40 times wider than the Sun. The warm colour in the photo is real: it is a cooler star than its blue-white neighbours.', ra: 10.1275, dec: 56.5371, star: true },
  rho2Cep: { name: 'ρ² Cephei', kind: 'White star', dist: 240, distLabel: '240 light-years',
    fact: 'A young star, about 85 million years old, spinning at more than 130 km/s. The fainter ρ¹ Cephei sits beside it in the sky but is not its companion.', ra: 337.4709, dec: 78.8241, star: true },
  veritate: { name: 'Veritate', kind: '14 Andromedae · Orange giant', dist: 248, distLabel: '248 light-years',
    fact: 'Named by public vote in 2015. Veritate is Latin for “where there is truth”, and the planet reported around it in 2008 was named Spe, “where there is hope”. Recent studies doubt the planet is there.', ra: 352.8253, dec: 39.2356, star: true },
  piCep: { name: 'π Cephei', kind: 'Triple star', dist: 250, distLabel: '~250 light-years',
    fact: 'Three stars. Two circle each other every year and a half, and the third takes about 160 years to go round them both.', ra: 346.9746, dec: 75.3872, star: true },
  kappaCep: { name: 'κ Cephei', kind: 'Double star', dist: 320, distLabel: '320 light-years',
    fact: 'Two stars bound together: a blue-white giant and a much fainter white star 7 arcseconds from it.', ra: 302.2227, dec: 77.7116, star: true },
  and49: { name: '49 Andromedae', kind: 'Orange giant', dist: 333, distLabel: '333 light-years',
    fact: 'An ageing giant about eleven times as wide as the Sun. It was once one of the stars called Adhil, a name that now belongs to ξ Andromedae.', ra: 22.5254, dec: 47.0070, star: true },
  almach: { name: 'Almach', kind: 'γ Andromedae · Double star', dist: 393, distLabel: '~390 light-years',
    fact: 'Through a small telescope it splits into a golden star and a blue one, one of the prettiest pairs in the sky.', ra: 30.9752, dec: 42.3294, star: true },
  polaris: { name: 'Polaris', kind: 'α Ursae Minoris · The North Star', dist: 433, distLabel: '433 light-years',
    fact: 'The whole sky turns around a point less than a degree from it. During each sequence the sky rotated about a degree around here, which is why the frames had to be rotated to line up.', ra: 37.9805, dec: 89.2640, star: true },
  segin: { name: 'Segin', kind: 'ε Cassiopeiae · Blue-white main-sequence star', dist: 460, distLabel: '~460 light-years',
    fact: 'The eastern tip of the W. A hot star, thousands of times more luminous than the Sun.', ra: 28.5994, dec: 63.6700, star: true },
  tiansi: { name: 'Tiansi', kind: 'γ Cassiopeiae · Shell star', dist: 550, distLabel: '~550 light-years',
    fact: 'The name is Chinese: 天駟, the Heavenly Quadriga, the team of four horses that drew the chariot of the charioteer Wangliang. Apollo crews knew it as Navi, a navigation star named for Gus Grissom: his middle name, Ivan, spelled backwards. It spins so fast it throws off a disc of gas, and its brightness changes without warning.', ra: 14.1776, dec: 60.7167, star: true },
  fulu: { name: 'Fulu', kind: 'ζ Cassiopeiae · Blue-white subgiant', dist: 590, distLabel: '~590 light-years', // by Hipparcos. Gaia's parallax in SIMBAD gives about 490
    fact: 'The name is Chinese: 附路, the Auxiliary Road. A hot star of about nine times the Sun’s mass, which seems to pulse about once every day and a half.', ra: 9.2431, dec: 53.8968, star: true },
  alfirk: { name: 'Alfirk', kind: 'β Cephei · Blue-white pulsating star', dist: 685, distLabel: '~690 light-years',
    fact: 'It pulses every 4 hours 34 minutes, and a whole class of pulsating stars, the Beta Cephei variables, is named after it. The name comes from the Arabic for “the flock”.', ra: 322.1653, dec: 70.5608, star: true },
  miram: { name: 'Miram', kind: 'η Persei · Orange supergiant', dist: 999, distLabel: '~1,000 light-years',
    fact: 'A supergiant about 170 times as wide as the Sun and 7,500 times as bright. The name Miram appeared in the twentieth century and nobody has traced where it came from.', ra: 42.6744, dec: 55.8954, star: true },
  ngc752: { name: 'NGC 752', kind: 'Open star cluster', dist: 1460, distLabel: '~1,500 light-years',
    fact: 'A loose cluster about 1.3 billion years old, spread over more than twice the width of the full Moon. Caroline Herschel discovered it in 1783, though Giovanni Hodierna may have seen it more than a century earlier.', ra: 29.2230, dec: 37.7938 },
  m52: { name: 'M52', kind: 'Open star cluster', dist: 5000, distLabel: '~5,000 light-years',
    fact: 'A loose family of a few hundred stars that formed together and are slowly drifting apart.', ra: 351.1950, dec: 61.5900 },
  ngc663: { name: 'NGC 663', kind: 'Open star cluster', dist: 6800, distLabel: '~6,800 light-years',
    fact: 'Larger and richer than its famous neighbour M103, yet most people skip right past it.', ra: 26.5875, dec: 61.2117 },
  double: { name: 'Double Cluster', kind: 'NGC 869 & NGC 884 · Twin star clusters', dist: 7500, distLabel: '~7,500 light-years',
    fact: 'Two young clusters, each about 13 million years old, sitting side by side. The Greek astronomer Hipparchus noted them around 130 BC.', ra: 35.1625, dec: 57.1414 },
  ngc7789: { name: 'Caroline’s Rose', kind: 'NGC 7789 · Open star cluster', dist: 7600, distLabel: '~7,600 light-years',
    fact: 'Discovered by Caroline Herschel in 1783. Through a telescope its star chains swirl like petals. Here it is a soft knot of light.', ra: 359.3342, dec: 56.7261 },
  ngc457: { name: 'Owl Cluster', kind: 'NGC 457 · Open star cluster', dist: 9100, distLabel: '~9,100 light-years',
    fact: 'Two bright stars make the eyes and the cluster makes the body. Some see an owl, others see E.T.', ra: 19.8871, dec: 58.2781 },
  ngc281: { name: 'Pacman Nebula', kind: 'NGC 281 · Emission nebula', dist: 9500, distLabel: '~9,500 light-years',
    fact: 'A cloud of hydrogen lit up by young stars forming inside it. The pink is light from hydrogen atoms, and it is real. Through a telescope a dark wedge gives it a Pac-Man mouth.', ra: 13.1046, dec: 56.5650 },
  m103: { name: 'M103', kind: 'Open star cluster', dist: 10000, distLabel: '~10,000 light-years',
    fact: 'The last entry in Charles Messier’s catalogue as he published it in 1781.', ra: 23.3391, dec: 60.6589 },
  m31: { name: 'Andromeda Galaxy', kind: 'M31 · Spiral galaxy', dist: 2.5e6, distLabel: '2.5 million light-years',
    fact: 'About 220,000 light-years across, with roughly a trillion stars. It is heading our way at about 110 km/s and will merge with the Milky Way in around 4.5 billion years. Its two companion galaxies, M32 and M110, sit right beside it.', ra: 10.6847, dec: 41.2687 },
  m33: { name: 'Triangulum Galaxy', kind: 'M33 · Spiral galaxy', dist: 2.73e6, distLabel: '2.73 million light-years',
    fact: 'About 60,000 light-years across with some 40 billion stars. Under very dark skies it is one of the most distant things the naked eye can see.', ra: 23.4621, dec: 30.6602 },
  // ra and dec from OpenNGC: SIMBAD could not be reached when this was added. Distance: 3.45 Mpc from the tip of the red giant branch
  // (Wu et al. 2014, arXiv:1404.2987); other measurements give 3.0 to 3.9 Mpc. analysis/galaxymap.py measures its glow in the 17 mm picture.
  ic342: { name: 'Hidden Galaxy', kind: 'IC 342 · Spiral galaxy', dist: 1.1e7, distLabel: '~11 million light-years',
    fact: 'A spiral galaxy about two-thirds as wide in the sky as the full Moon, seen through the dust of our own Milky Way, which hides most of it. Here its centre is a faint smudge. It is the farthest thing this photograph shows: its light left about 11 million years ago.', ra: 56.7021, dec: 68.0964 },
};
for (const k in O) O[k].id = k;

// Stars a constellation line passes through without a marker of their own.
const WAYPOINTS = {
  muAnd: { ra: 14.1898, dec: 38.4996, star: true },
  nuAnd: { ra: 12.4537, dec: 41.0788, star: true },
};

// Constellation lines, between objects or waypoints. A photograph draws the ones whose two ends are both in its frame.
const LINES = [['caph', 'schedar'], ['schedar', 'tiansi'], ['tiansi', 'ruchbah'], ['ruchbah', 'segin'],
               ['mirach', 'muAnd'], ['muAnd', 'nuAnd'], ['nuAnd', 'm31'], ['mirach', 'almach']];

// What each photograph marks. spots gives each object's zoom when the view flies to it.
// where gives the sky position a label points at, for an object too large to have one position of its own.
// sides puts a label somewhere other than to the right of its marker: 'left', 'upper-left', 'above' or 'below'.
// minz hides a label until the view is zoomed in that far.
const IMAGES = {
  wide: {
    src: '/img/wide.jpg?v=3', sm: '/img/wide-sm.jpg?v=3',
    spots: {
      milkyway: 2, caph: 4, schedar: 4, achird: 5, tiansi: 4, ruchbah: 4, segin: 4, polaris: 4, double: 6,
      m31: 6, m33: 6, almach: 5, mirach: 5, ngc7789: 6, m52: 6, ngc281: 6, m103: 6, ngc457: 6, ngc663: 6, ngc752: 6,
      titawin: 5, errai: 5, kurhah: 5, alaybasan: 5, thetaCas: 5, nembus: 5, yildun: 5, castula: 5, adhil: 5,
      rho2Cep: 5, piCep: 5, veritate: 5, kappaCep: 5, and49: 5, alfirk: 5, miram: 5, ic342: 6,
    },
    // In the frame but not marked here, and marked in the 56 mm photograph instead: μ Cassiopeiae, because θ Cassiopeiae, 33 pixels away,
    // is brighter and `npm run label` would measure that star; and Fulu, because its marker falls on Schedar's label in the opening view.
    where: { milkyway: { ra: 356.90, dec: 61.95 } }, // on the galactic plane at longitude 115.5°, between M52 and Caph
    tour: ['milkyway', 'schedar', 'achird', 'tiansi', 'polaris', 'double', 'm31', 'm33', 'almach', 'ic342'],
    sides: { milkyway: 'left', double: 'left', m33: 'above', mirach: 'left', segin: 'left', ngc457: 'above', achird: 'left', tiansi: 'left', almach: 'left', ruchbah: 'upper-left' },
    minz: {
      caph: 1.7, tiansi: 1.7, ruchbah: 1.7, segin: 1.7, m52: 1.7, ngc7789: 1.7, achird: 2.6, ngc281: 2.6, m103: 2.6, ngc457: 2.6,
      errai: 1.7, alfirk: 1.7, nembus: 1.7, miram: 1.7, alaybasan: 1.7, ngc663: 2.6, ngc752: 2.6, titawin: 2.6, kurhah: 2.6,
      thetaCas: 2.6, yildun: 2.6, castula: 2.6, adhil: 2.6, rho2Cep: 2.6, piCep: 2.6, veritate: 2.6, kappaCep: 2.6, and49: 2.6, ic342: 2.6,
    },
  },
  tele: {
    src: '/img/tele.jpg?v=3', sm: '/img/tele-sm.jpg?v=3',
    spots: {
      schedar: 4, achird: 4, tiansi: 3.5, ruchbah: 3.5, segin: 3.5, ngc281: 6, m103: 5, ngc457: 5, ngc663: 5,
      thetaCas: 4, muCas: 5, fulu: 4, castula: 4,
    },
    tour: ['schedar', 'ngc281', 'achird', 'tiansi', 'ngc457', 'm103', 'ngc663', 'segin'],
    sides: { ngc663: 'left', fulu: 'left', ruchbah: 'upper-left', m103: 'below', ngc457: 'above' },
    minz: { ngc663: 1.5, achird: 1.5, muCas: 1.5, castula: 1.5 },
  },
};

export const objects = O, waypoints = WAYPOINTS, lines = LINES;
export const photos = {
  'cassiopeia-to-andromeda': {
    ...IMAGES.wide, no: 1, title: 'Cassiopeia to Andromeda', focal: '17 mm',
    alt: 'Wide view from Cassiopeia to the Andromeda Galaxy, with the Milky Way running through it',
    cmp: '/img/wide-cmp.jpg?v=3', single: '/img/wide-single.jpg?v=2',
  },
  cassiopeia: {
    ...IMAGES.tele, no: 2, title: 'The W of Cassiopeia', focal: '56 mm',
    alt: 'Close view of the constellation Cassiopeia',
    cmp: '/img/tele-cmp.jpg?v=3', single: '/img/tele-single.jpg?v=2',
  },
};
for (const slug in photos) photos[slug].solution = solutions[slug];

/** Where an object or waypoint is in the sky, for this photograph: { ra, dec } in degrees. Undefined when nothing says. */
export const skyOf = (photo, id) => photo.where?.[id] ?? [O[id], WAYPOINTS[id]].find(o => o?.ra != null);

/** Where it falls in the photograph, as fractions [x, y] of its width and height, which are outside 0 to 1 when it is out of frame.
    Null when nothing says where it is in the sky, or the photograph has not been solved. */
export function locate(photo, id) {
  const sky = skyOf(photo, id);
  return sky && photo.solution ? toPicture(photo.solution, sky.ra, sky.dec) : null;
}
