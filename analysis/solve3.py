"""Plate solution v3: local offset voting (robust to 100+ px errors) + polynomial + residual grid,
anchored on Tycho-2/Gaia stars (AT-HYG v3.2), with 5-fold cross-validation.

usage: solve3.py <wide|tele> <poly_deg> <vlim_anchor>
"""
import sys, json, pickle, numpy as np
from paths import *
from sky import *
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, gaussian_filter, median_filter

name = sys.argv[1]; DEG = int(sys.argv[2]); VLIM = float(sys.argv[3])
EPOCH_DT = 2026.94 - 2000.0
sol0 = json.load(open(f'{name}_solve.json'))
W, H = sol0['W'], sol0['H']
det = np.load(f'{name}_det2.npy')            # x, y, flux, peak, apflux
D = cKDTree(det[:, :2]); ap = det[:, 4]

cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb'))
R = cat['rows']
ra = np.array([r[10] for r in R]); de = np.array([r[11] for r in R])
pmra = np.array([r[12] for r in R]); pmde = np.array([r[13] for r in R]); mag = np.array([r[14] for r in R])
de26 = de + pmde * EPOCH_DT / 3.6e6
ra26 = ra + pmra * EPOCH_DT / 3.6e6 / np.cos(np.radians(de))

a0, d0 = sol0['ra0'] * D2R, sol0['dec0'] * D2R
A, Dd = np.radians(ra26), np.radians(de26)
cc = np.sin(d0) * np.sin(Dd) + np.cos(d0) * np.cos(Dd) * np.cos(A - a0)
ok = cc > 0.3
xi = np.where(ok, np.cos(Dd) * np.sin(A - a0) / cc, 0); eta = np.where(ok, (np.cos(d0) * np.sin(Dd) - np.sin(d0) * np.cos(Dd) * np.cos(A - a0)) / cc, 0)


def basis(u, v, deg):
    return np.stack([u ** i * v ** j for i in range(deg + 1) for j in range(deg + 1 - i)], -1)


def poly(cx, cy, deg, idx):
    B = basis(xi[idx], eta[idx], deg); return B @ cx, B @ cy


GX, GY = 48, 32


def gridcorr(grid, px, py):
    gx = np.clip(px / W * GX, 0, GX); gy = np.clip(py / H * GY, 0, GY)
    return map_coordinates(grid[..., 0], [gy, gx], order=1, mode='nearest'), map_coordinates(grid[..., 1], [gy, gx], order=1, mode='nearest')


# ---- starting prediction: previous solution (poly + grid)
deg0 = sol0['deg']; B0 = basis(xi, eta, deg0)
px0, py0 = B0 @ np.array(sol0['cx']), B0 @ np.array(sol0['cy'])
if 'grid' in sol0:
    g = sol0['grid']; G0 = np.stack([np.array(g['dx']), np.array(g['dy'])], -1)
    dx, dy = gridcorr(G0, px0, py0); px0 += dx; py0 += dy
inimg = ok & (px0 > -100) & (px0 < W + 100) & (py0 > -100) & (py0 < H + 100)

# ---- 1. local offset voting on a coarse grid of windows
cells_x, cells_y, WIN, MAXOFF = 16, 11, 420, 260
vote = np.full((cells_y, cells_x, 3), np.nan)
bright = np.nonzero(inimg & (mag < 7.5))[0]
BT = cKDTree(np.c_[px0[bright], py0[bright]])
for j, cy_ in enumerate(np.linspace(0, H, cells_y)):
    for i, cx_ in enumerate(np.linspace(0, W, cells_x)):
        ks = BT.query_ball_point([cx_, cy_], WIN)
        if len(ks) < 6:
            continue
        offs = []
        for k in ks:
            s = bright[k]
            for q in D.query_ball_point([px0[s], py0[s]], MAXOFF):
                offs.append((det[q, 0] - px0[s], det[q, 1] - py0[s]))
        offs = np.array(offs)
        hist, xe, ye = np.histogram2d(offs[:, 0], offs[:, 1], bins=int(2 * MAXOFF / 3), range=[[-MAXOFF, MAXOFF], [-MAXOFF, MAXOFF]])
        hs = gaussian_filter(hist, 1.0)
        m = np.unravel_index(np.argmax(hs), hs.shape)
        bg = np.median(hs) + 1e-9
        peak_count = hist[max(0, m[0] - 1):m[0] + 2, max(0, m[1] - 1):m[1] + 2].sum()
        if peak_count >= max(5, 0.35 * len(ks)):
            vote[j, i] = [(xe[m[0]] + xe[m[0] + 1]) / 2, (ye[m[1]] + ye[m[1] + 1]) / 2, peak_count / len(ks)]
nv = np.isfinite(vote[..., 0]).sum()
print(f'voting: {nv}/{cells_x * cells_y} cells with a clear offset peak; |offset| max {np.nanmax(np.hypot(vote[..., 0], vote[..., 1])):.0f}px')
for j in range(cells_y):
    print('   ' + ' '.join(f'{np.hypot(*vote[j, i, :2]):4.0f}' if np.isfinite(vote[j, i, 0]) else '   .' for i in range(cells_x)))
# fill holes by nearest valid neighbour, median-smooth to kill outliers
from scipy.ndimage import distance_transform_edt
for c in range(2):
    a = vote[..., c].copy(); bad = ~np.isfinite(a)
    idx = distance_transform_edt(bad, return_distances=False, return_indices=True)
    a = a[tuple(idx)]; vote[..., c] = median_filter(a, size=3, mode='nearest')
Gv = np.zeros((GY + 1, GX + 1, 2))
for c in range(2):
    Gv[..., c] = map_coordinates(vote[..., c], np.meshgrid(np.linspace(0, cells_y - 1, GY + 1), np.linspace(0, cells_x - 1, GX + 1), indexing='ij'), order=1)
dx, dy = gridcorr(Gv, px0, py0); pxv, pyv = px0 + dx, py0 + dy


# ---- 2. match anchors with the voted prediction; fit poly + grid, iterating with shrinking radius
def match(px, py, sel, rad):
    pairs = []
    for s in sel:
        ks = D.query_ball_point([px[s], py[s]], rad)
        if ks:
            # nearest, unless a much brighter detection is in the circle (bright star halo)
            k = min(ks, key=lambda k: np.hypot(det[k, 0] - px[s], det[k, 1] - py[s]))
            pairs.append((s, k))
    pairs = np.array(pairs)
    u, c = np.unique(pairs[:, 1], return_counts=True); dup = set(u[c > 1])
    return np.array([p for p in pairs if p[1] not in dup])


def fit(pairs, deg, sig_grid):
    s, k = pairs[:, 0], pairs[:, 1]
    B = basis(xi[s], eta[s], deg); w = np.ones(len(s), bool)
    for _ in range(4):
        cx = np.linalg.lstsq(B[w], det[k[w], 0], rcond=None)[0]; cy = np.linalg.lstsq(B[w], det[k[w], 1], rcond=None)[0]
        rx, ry = det[k, 0] - B @ cx, det[k, 1] - B @ cy
        r = np.hypot(rx, ry); w = r < max(2.0, 4 * 1.48 * np.median(r[w]))
    # residual grid (Gaussian-weighted mean of residuals of inliers)
    ax, ay = (B @ cx)[w], (B @ cy)[w]; T = cKDTree(np.c_[ax, ay]); G = np.zeros((GY + 1, GX + 1, 2))
    for j, gy in enumerate(np.linspace(0, H, GY + 1)):
        for i, gx in enumerate(np.linspace(0, W, GX + 1)):
            ks = T.query_ball_point([gx, gy], 3 * sig_grid)
            if len(ks) < 6:
                ks = T.query([gx, gy], k=min(12, len(ax)))[1]
            ks = np.atleast_1d(ks); wt = np.exp(-((ax[ks] - gx) ** 2 + (ay[ks] - gy) ** 2) / (2 * sig_grid ** 2)) + 1e-12
            G[j, i] = [np.sum(wt * rx[w][ks]) / wt.sum(), np.sum(wt * ry[w][ks]) / wt.sum()]
    return cx, cy, G, w


def predict(cx, cy, G, deg, idx):
    px, py = poly(cx, cy, deg, idx); dx, dy = gridcorr(G, px, py); return px + dx, py + dy


sel = np.nonzero(inimg & (mag < VLIM))[0]
PX, PY = pxv, pyv
for rad, sig in [(12, 220), (8, 180), (5, 150), (3.5, 130), (3.0, 120), (3.0, 120)]:
    pairs = match(PX, PY, sel, rad)
    cx, cy, G, w = fit(pairs, DEG, sig)
    PX = np.zeros_like(px0); PY = np.zeros_like(py0)
    PX[sel], PY[sel] = predict(cx, cy, G, DEG, sel)
    s, k = pairs[w, 0], pairs[w, 1]
    r = np.hypot(det[k, 0] - PX[s], det[k, 1] - PY[s])
    print(f'rad {rad:4.1f}: anchors {w.sum():5d}/{len(sel)}  in-sample rms {np.sqrt(np.mean(r ** 2)):.2f}px median {np.median(r):.2f}px')

# ---- 3. 5-fold cross-validation: refit without a fold, predict the fold
pairs_in = pairs[w]; rng = np.random.default_rng(3); fold = rng.integers(0, 5, len(pairs_in)); cv = []
for f in range(5):
    tr, te = pairs_in[fold != f], pairs_in[fold == f]
    cxf, cyf, Gf, wf = fit(tr, DEG, 120)
    ex, ey = predict(cxf, cyf, Gf, DEG, te[:, 0])
    cv.append(np.hypot(det[te[:, 1], 0] - ex, det[te[:, 1], 1] - ey))
cv = np.concatenate(cv)
print(f'5-fold CV on {len(cv)} held-out anchors: rms {np.sqrt(np.mean(cv ** 2)):.2f}px median {np.median(cv):.2f}px 95% {np.percentile(cv, 95):.2f}px')
# CV by region (edge quality)
s_all = pairs_in[:, 0]; ex_all, ey_all = PX[s_all], PY[s_all]
edge = (ex_all < 0.12 * W) | (ex_all > 0.88 * W) | (ey_all < 0.12 * H) | (ey_all > 0.88 * H)
print(f'   held-out median in border 12%: {np.median(cv[np.isin(np.arange(len(cv)), np.nonzero(edge)[0])]):.2f}px (n={edge.sum()})')

out = dict(sol0); out.update(deg=DEG, cx=cx.tolist(), cy=cy.tolist(), grid=dict(nx=GX, ny=GY, dx=np.round(G[..., 0], 2).tolist(), dy=np.round(G[..., 1], 2).tolist()),
                             n=int(w.sum()), rms=float(np.sqrt(np.mean(r ** 2))), cv_rms=float(np.sqrt(np.mean(cv ** 2))), cv_median=float(np.median(cv)),
                             cv_p95=float(np.percentile(cv, 95)), anchors_vlim=VLIM, catalogue='AT-HYG v3.2 (Tycho-2 + Gaia DR3)')
json.dump(out, open(f'{name}_solve.json', 'w'))
