"""Physical lens model: gnomonic projection about (ra0, dec0) + radial distortion (k1, k2, k3) + affine.
Fit on anchors where the current solution is reliable, then test extrapolation where it was not.
usage: physfit.py <wide|tele> <xmin_fit>   (anchors used only at x >= xmin_fit, to test extrapolation honestly)
"""
import sys, json, pickle, numpy as np
from paths import *
from sky import *
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates

name = sys.argv[1]; XMIN = float(sys.argv[2])
if __name__ != "__main__": pass
sol = json.load(open(f'{name}_solve.json')); W, H = sol['W'], sol['H']
det = np.load(f'{name}_det2.npy'); D = cKDTree(det[:, :2])
cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb'))['rows']
ra = np.array([r[10] for r in cat]); de = np.array([r[11] for r in cat]); mag = np.array([r[14] for r in cat])
pmra = np.array([r[12] for r in cat]); pmde = np.array([r[13] for r in cat])
dt = 26.94; de = de + pmde * dt / 3.6e6; ra = ra + pmra * dt / 3.6e6 / np.cos(np.radians(de))


def tan(ra0, dec0, ra, de):
    a0, d0, A, Dd = np.radians(ra0), np.radians(dec0), np.radians(ra), np.radians(de)
    cc = np.sin(d0) * np.sin(Dd) + np.cos(d0) * np.cos(Dd) * np.cos(A - a0)
    return np.cos(Dd) * np.sin(A - a0) / cc, (np.cos(d0) * np.sin(Dd) - np.sin(d0) * np.cos(Dd) * np.cos(A - a0)) / cc, cc


def model(p, ra, de):
    ra0, dec0, a, b, c, d, x0, y0, k1, k2, k3 = p
    xi, eta, cc = tan(ra0, dec0, ra, de)
    r2 = xi * xi + eta * eta; f = 1 + k1 * r2 + k2 * r2 * r2 + k3 * r2 ** 3
    u, v = xi * f, eta * f
    return a * u + b * v + x0, c * u + d * v + y0, cc


def cur_pred(idx):
    a0, d0 = sol['ra0'] * D2R, sol['dec0'] * D2R
    xi, eta, cc = tan(sol['ra0'], sol['dec0'], ra[idx], de[idx]); deg = sol['deg']
    B = np.stack([xi ** i * eta ** j for i in range(deg + 1) for j in range(deg + 1 - i)], -1)
    px, py = B @ np.array(sol['cx']), B @ np.array(sol['cy'])
    g = sol.get('grid')
    if g is None:                                   # solve2 output: polynomial only
        return px, py, cc
    gx = np.clip(px / W * g['nx'], 0, g['nx']); gy = np.clip(py / H * g['ny'], 0, g['ny'])
    return px + map_coordinates(np.array(g['dx']), [gy, gx], order=1, mode='nearest'), py + map_coordinates(np.array(g['dy']), [gy, gx], order=1, mode='nearest'), cc


if __name__ == '__main__':
    # anchors from the current solution where it is trustworthy
    idx = np.nonzero(mag < 9.5)[0]
    px, py, cc = cur_pred(idx)
    m = (cc > 0.3) & (px >= XMIN) & (px < W - 5) & (py > 5) & (py < H - 5)
    idx, px, py = idx[m], px[m], py[m]
    d, k = D.query(np.c_[px, py], distance_upper_bound=2.0)
    g = np.isfinite(d); A_idx, A_det = idx[g], det[k[g], :2]
    print(f'anchors for fit (x >= {XMIN:.0f}): {len(A_idx)}')

    # initial guess: centre of field, linear scale from current polynomial
    p0 = [sol['ra0'], sol['dec0'], sol['cx'][deg_i] if False else 0, 0, 0, 0, W / 2, H / 2, 0, 0, 0] if False else None
    deg = sol['deg']; terms = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
    lin = {t: n for n, t in enumerate(terms)}
    p0 = [sol['ra0'], sol['dec0'], sol['cx'][lin[(1, 0)]], sol['cx'][lin[(0, 1)]], sol['cy'][lin[(1, 0)]], sol['cy'][lin[(0, 1)]],
          sol['cx'][lin[(0, 0)]], sol['cy'][lin[(0, 0)]], 0, 0, 0]


    def resid(p, ii, tgt):
        X, Y, _ = model(p, ra[ii], de[ii]); return np.r_[X - tgt[:, 0], Y - tgt[:, 1]]


    # free the tangent point last (it is degenerate with the affine offset at first order)
    r = least_squares(resid, p0, args=(A_idx, A_det), loss='soft_l1', f_scale=1.0, x_scale='jac')
    for _ in range(2):
        rr = resid(r.x, A_idx, A_det); n = len(A_idx); e = np.hypot(rr[:n], rr[n:])
        keep = e < max(1.5, 4 * np.median(e))
        r = least_squares(resid, r.x, args=(A_idx[keep], A_det[keep]), loss='soft_l1', f_scale=1.0, x_scale='jac')
    rr = resid(r.x, A_idx[keep], A_det[keep]); n = keep.sum(); e = np.hypot(rr[:n], rr[n:])
    print('params', np.round(r.x, 6).tolist())
    print(f'fit: {n} anchors, rms {np.sqrt(np.mean(e ** 2)):.2f}px median {np.median(e):.2f}px')

    # extrapolation test: stars at x < XMIN that were NOT used
    ii = np.nonzero(mag < 7.0)[0]
    X, Y, cc = model(r.x, ra[ii], de[ii])
    inn = (cc > 0.3) & (X > 5) & (X < W - 5) & (Y > 5) & (Y < H - 5)
    for lo, hi in [(0, 600), (600, 1200), (1200, XMIN), (XMIN, W)]:
        s = inn & (X >= lo) & (X < hi)
        dd = D.query(np.c_[X[s], Y[s]])[0]
        print(f'  V<7 stars at x in [{lo:.0f},{hi:.0f}): {np.mean(dd < 3):.3f} have a detection within 3px (n={s.sum()}), median dist {np.median(dd):.1f}px')
    rng = np.random.default_rng(0); rp = np.c_[rng.uniform(0, 1200, 5000), rng.uniform(0, H, 5000)]
    print(f'  chance (random points x<1200): {np.mean(D.query(rp)[0] < 3):.3f}')
    pol = [i for i in range(len(cat)) if cat[i][9] == 'Polaris'][0]
    Xp, Yp, _ = model(r.x, ra[[pol]], de[[pol]]); print(f'  Polaris predicted at ({Xp[0]:.1f}, {Yp[0]:.1f}); original hand label (465, 945)')
    json.dump(dict(params=r.x.tolist(), W=W, H=H, xmin_fit=XMIN), open(f'{name}_phys.json', 'w'))
