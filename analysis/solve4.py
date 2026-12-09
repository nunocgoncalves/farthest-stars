"""Final plate solution: physical lens model (gnomonic + radial k1..k3 + affine) grown over the whole frame,
plus a smooth residual grid; 5-fold cross-validation; region-wise held-out errors.
usage: solve4.py <wide|tele> <vlim>"""
import sys, json, numpy as np
from paths import *
from physfit import model, ra, de, mag, cat, det, D, W, H, name, least_squares
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
VLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 9.5
p = np.array(json.load(open(f'{name}_phys.json'))['params'])
GX, GY = 48, 32
sel = np.nonzero(mag < VLIM)[0]

def resid(p, ii, tgt):
    X, Y, _ = model(p, ra[ii], de[ii]); return np.r_[X - tgt[:, 0], Y - tgt[:, 1]]

def match(p, rad, G=None):
    X, Y, cc = model(p, ra[sel], de[sel])
    if G is not None:
        dx, dy = gc(G, X, Y); X, Y = X + dx, Y + dy
    m = (cc > 0.3) & (X > 3) & (X < W - 3) & (Y > 3) & (Y < H - 3)
    d, k = D.query(np.c_[X[m], Y[m]], distance_upper_bound=rad); g = np.isfinite(d)
    ii, kk = sel[m][g], k[g]
    u, c = np.unique(kk, return_counts=True); dup = set(u[c > 1]); keep = np.array([q not in dup for q in kk])
    return ii[keep], kk[keep]

def gc(G, X, Y):
    gx = np.clip(X / W * GX, 0, GX); gy = np.clip(Y / H * GY, 0, GY)
    return map_coordinates(G[..., 0], [gy, gx], order=1, mode='nearest'), map_coordinates(G[..., 1], [gy, gx], order=1, mode='nearest')

def fitphys(p, ii, kk):
    tgt = det[kk, :2]; r = least_squares(resid, p, args=(ii, tgt), loss='soft_l1', f_scale=1.0, x_scale='jac')
    e = resid(r.x, ii, tgt); n = len(ii); e = np.hypot(e[:n], e[n:]); keep = e < max(1.5, 4 * np.median(e))
    r = least_squares(resid, r.x, args=(ii[keep], tgt[keep]), loss='soft_l1', f_scale=1.0, x_scale='jac')
    return r.x, keep

def fitgrid(p, ii, kk, sig):
    X, Y, _ = model(p, ra[ii], de[ii]); rx, ry = det[kk, 0] - X, det[kk, 1] - Y
    T = cKDTree(np.c_[X, Y]); G = np.zeros((GY + 1, GX + 1, 2))
    for j, gy in enumerate(np.linspace(0, H, GY + 1)):
        for i, gx in enumerate(np.linspace(0, W, GX + 1)):
            ks = T.query_ball_point([gx, gy], 3 * sig)
            if len(ks) < 8: ks = T.query([gx, gy], k=12)[1]
            ks = np.atleast_1d(ks); w = np.exp(-((X[ks] - gx) ** 2 + (Y[ks] - gy) ** 2) / (2 * sig * sig)) + 1e-12
            # robust: weighted median-clipped mean
            mx, my = np.median(rx[ks]), np.median(ry[ks]); ok = np.hypot(rx[ks] - mx, ry[ks] - my) < 2.5
            if ok.sum() >= 3: ks, w = ks[ok], w[ok]
            G[j, i] = [np.sum(w * rx[ks]) / w.sum(), np.sum(w * ry[ks]) / w.sum()]
    return G

G = None
for rad in [8, 6, 4, 3, 3]:
    ii, kk = match(p, rad, G)
    p, keep = fitphys(p, ii, kk)
    ii, kk = ii[keep], kk[keep]
    e = resid(p, ii, det[kk, :2]); n = len(ii); e = np.hypot(e[:n], e[n:])
    print(f'phys rad {rad}: anchors {n}, rms {np.sqrt(np.mean(e**2)):.2f}px median {np.median(e):.2f}px')
G = fitgrid(p, ii, kk, 140)
for _ in range(2):
    ii, kk = match(p, 2.5, G); p, keep = fitphys(p, ii, kk); ii, kk = ii[keep], kk[keep]; G = fitgrid(p, ii, kk, 140)
X, Y, _ = model(p, ra[ii], de[ii]); dx, dy = gc(G, X, Y); e = np.hypot(det[kk, 0] - X - dx, det[kk, 1] - Y - dy)
e0 = np.hypot(det[kk, 0] - X, det[kk, 1] - Y)
print(f'final: {len(ii)} anchors; phys-only rms {np.sqrt(np.mean(e0**2)):.2f}px; phys+grid in-sample rms {np.sqrt(np.mean(e**2)):.2f} median {np.median(e):.2f}px; |grid| max {np.abs(G).max():.1f}px')
# 5-fold CV
rng = np.random.default_rng(11); fold = rng.integers(0, 5, len(ii)); cv = np.zeros(len(ii)); cv0 = np.zeros(len(ii))
for f in range(5):
    tr, te = fold != f, fold == f
    pf, kf = fitphys(p, ii[tr], kk[tr]); Gf = fitgrid(pf, ii[tr][kf], kk[tr][kf], 140)
    Xt, Yt, _ = model(pf, ra[ii[te]], de[ii[te]]); dxt, dyt = gc(Gf, Xt, Yt)
    cv[te] = np.hypot(det[kk[te], 0] - Xt - dxt, det[kk[te], 1] - Yt - dyt); cv0[te] = np.hypot(det[kk[te], 0] - Xt, det[kk[te], 1] - Yt)
print(f'5-fold CV held-out: phys-only median {np.median(cv0):.2f}px; phys+grid rms {np.sqrt(np.mean(cv**2)):.2f} median {np.median(cv):.2f} p95 {np.percentile(cv,95):.2f}px')
Xa = det[kk, 0]
for lo, hi in [(0, 600), (600, 1200), (1200, 2400), (2400, 3600), (3600, 4800)]:
    s = (Xa >= lo) & (Xa < hi); print(f'   x in [{lo},{hi}): n={s.sum():5d} held-out median {np.median(cv[s]):.2f}px p95 {np.percentile(cv[s],95):.2f}px')
# completeness test: V<7 stars with a detection within 3px, per region
jj = np.nonzero(mag < 7)[0]; Xs, Ys, cc = model(p, ra[jj], de[jj]); dxs, dys = gc(G, Xs, Ys); Xs, Ys = Xs + dxs, Ys + dys
m = (cc > 0.3) & (Xs > 5) & (Xs < W - 5) & (Ys > 5) & (Ys < H - 5); dd = D.query(np.c_[Xs[m], Ys[m]])[0]
print(f'V<7 within 3px overall: {np.mean(dd<3):.3f} (n={m.sum()}); x<600: {np.mean(dd[Xs[m]<600]<3):.3f} (n={(Xs[m]<600).sum()})')
json.dump(dict(kind='phys', params=p.tolist(), W=W, H=H, grid=dict(nx=GX, ny=GY, dx=np.round(G[..., 0], 2).tolist(), dy=np.round(G[..., 1], 2).tolist()),
               n=int(len(ii)), rms=float(np.sqrt(np.mean(e**2))), cv_rms=float(np.sqrt(np.mean(cv**2))), cv_median=float(np.median(cv)), cv_p95=float(np.percentile(cv, 95)),
               phys_only_cv_median=float(np.median(cv0)), catalogue='AT-HYG v3.2 (Tycho-2 positions, Gaia DR3/Hipparcos)'), open(f'{name}_final.json', 'w'))
