"""Shared helpers: the site's plate solutions, starting guesses, HYG loading, star detection."""
import csv, json, math, re
import numpy as np
from PIL import Image

from paths import *
HYG = CAT + '/hyg.csv'

# Rough starting guesses, used only when the site has no plate solution for a picture.
MODELS = {
    'wide': dict(ra0=20.382291666666667, dec0=48.0625, k=-0.16, flip=1,
                 M=[[0.33171654343643125, 0.8280895812048935, 0.6887717269594102],
                    [-1.241226876375883, 0.4972112901755385, 0.6561063431617682]]),
    'tele': dict(ra0=15.251388888888888, dec0=59.16111111111112, k=0, flip=1,
                 M=[[1.006535802250038, 2.436251153866166, 0.6468390788474652],
                    [-3.700196444615344, 1.5287340925229749, 0.4030036912762009]]),
}
D2R = math.pi / 180
SLUG = {'wide': 'cassiopeia-to-andromeda', 'tele': 'cassiopeia'}


def site_solution(name):
    """The site's own plate solution for a picture (public/assets/solutions.js, written by `npm run solve`), or None."""
    f = os.path.join(REPO, 'public', 'assets', 'solutions.js')
    if not os.path.exists(f):
        return None
    txt = open(f).read(); txt = txt[txt.index('{', txt.index('export default')):txt.rindex('}') + 1]
    return json.loads(re.sub(r',\s*}', '}', txt)).get(SLUG[name])


def site_to_picture(sol, ra, dec):
    """public/assets/wcs.js toPicture, in pixels of the solved picture rather than fractions. Arrays are fine."""
    ra0, de0 = sol['crval'][0] * D2R, sol['crval'][1] * D2R; a = np.radians(ra) - ra0; d = np.radians(dec)
    cosc = np.sin(de0) * np.sin(d) + np.cos(de0) * np.cos(d) * np.cos(a)
    xi = np.cos(d) * np.sin(a) / cosc / D2R; eta = (np.cos(de0) * np.sin(d) - np.sin(de0) * np.cos(d) * np.cos(a)) / cosc / D2R
    (c11, c12), (c21, c22) = sol['cd']; det = c11 * c22 - c12 * c21
    U = np.atleast_1d((c22 * xi - c12 * eta) / det).astype(float); V = np.atleast_1d((c11 * eta - c21 * xi) / det).astype(float)
    poly = lambda t, u, v: sum(c * u ** p * v ** q for p, q, c in t)
    # As in wcs.js: the distortion terms mean nothing well outside the frame, so a place there is left undistorted.
    fx, fy = (sol['crpix'][0] + U - 0.5) / sol['w'], (sol['crpix'][1] + V - 0.5) / sol['h']
    near = (cosc > 0) & (fx >= -0.5) & (fx <= 1.5) & (fy >= -0.5) & (fy <= 1.5)
    u, v = U.copy(), V.copy()
    for _ in range(20):
        u[near], v[near] = U[near] - poly(sol['a'], u[near], v[near]), V[near] - poly(sol['b'], u[near], v[near])
    x, y = sol['crpix'][0] + u - 0.5, sol['crpix'][1] + v - 0.5
    return (x, y) if np.ndim(ra) or np.ndim(dec) else (float(x[0]), float(y[0]))


def fwd(p, ra, dec):
    """ra, dec in degrees (arrays ok) -> fractional photo coords (fx, fy). Exactly the JS fwd()."""
    a, d, a0, d0 = np.radians(ra), np.radians(dec), p['ra0'] * D2R, p['dec0'] * D2R
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    x = np.cos(d) * np.sin(a - a0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c
    X, Y = -x * p['flip'], -y
    f = 1 + p['k'] * (X * X + Y * Y)
    X, Y = X * f, Y * f
    M = p['M']
    return M[0][0] * X + M[0][1] * Y + M[0][2], M[1][0] * X + M[1][1] * Y + M[1][2], c


def load_hyg(maglim=8.0):
    rows = []
    with open(HYG) as fh:
        for r in csv.DictReader(fh):
            try:
                m = float(r['mag'])
            except ValueError:
                continue
            if m > maglim or r['proper'] == 'Sol':
                continue
            r['mag'] = m
            r['ra_deg'] = float(r['ra']) * 15
            r['dec'] = float(r['dec'])
            # Gaia-era epoch: HYG positions are J2000 epoch 2000; apply proper motion to 2026.9
            pmra, pmdec = float(r['pmra'] or 0), float(r['pmdec'] or 0)  # mas/yr; pmra already * cos(dec)
            dt = 26.94
            r['dec26'] = r['dec'] + pmdec * dt / 3.6e6
            r['ra26'] = r['ra_deg'] + pmra * dt / 3.6e6 / max(1e-6, math.cos(math.radians(r['dec'])))
            rows.append(r)
    return rows


def lum(name):
    im = Image.open(f'{IMG}/{name}.jpg').convert('RGB')
    a = np.asarray(im, dtype=np.float32)
    return a, a.mean(axis=2)


def detect(L, thresh_sigma=6, box=7):
    """Local-maximum star detection with background subtraction. Returns (x, y, flux, peak) arrays in pixels."""
    from scipy import ndimage as ndi
    bg = ndi.median_filter(L[::4, ::4], size=31)
    bg = ndi.zoom(bg, (L.shape[0] / bg.shape[0], L.shape[1] / bg.shape[1]), order=1)[:L.shape[0], :L.shape[1]]
    S = L - bg
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    mx = ndi.maximum_filter(S, size=box)
    pk = (S == mx) & (S > thresh_sigma * noise)
    ys, xs = np.nonzero(pk)
    out = []
    r = 4
    for y, x in zip(ys, xs):
        if y < r or x < r or y >= L.shape[0] - r or x >= L.shape[1] - r:
            continue
        cut = np.clip(S[y - r:y + r + 1, x - r:x + r + 1], 0, None)
        tot = cut.sum()
        gy, gx = np.mgrid[-r:r + 1, -r:r + 1]
        out.append((x + (gx * cut).sum() / tot, y + (gy * cut).sum() / tot, tot, S[y, x]))
    return np.array(out), S, noise
