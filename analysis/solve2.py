import sys, json
from paths import *
from sky import *
from scipy.spatial import cKDTree
from scipy import ndimage as ndi
name = sys.argv[1]; DEG = int(sys.argv[2]); SM = float(sys.argv[3]) if len(sys.argv) > 3 else 1.2
a, L = lum(name); H, W = L.shape
Ls = ndi.gaussian_filter(L, SM) if SM > 0 else L
TH = float(sys.argv[4]) if len(sys.argv) > 4 else 5; BX = int(sys.argv[5]) if len(sys.argv) > 5 else 7
det, S, noise = detect(Ls, thresh_sigma=TH, box=BX)
# aperture flux r=8
yy, xx = np.mgrid[-8:9, -8:9]; disk = (xx**2 + yy**2) <= 64
Sp = np.pad(S, 9)
ap = np.array([np.clip(Sp[int(round(y))+9-8:int(round(y))+9+9, int(round(x))+9-8:int(round(x))+9+9], 0, None)[disk].sum() for x, y, *_ in det])
rows = load_hyg(8.0)
ra = np.array([r['ra26'] for r in rows]); de = np.array([r['dec26'] for r in rows]); mag = np.array([r['mag'] for r in rows])
# Starting positions: the site's astrometry.net solution for this very picture when there is one, otherwise a rough guess.
# They only decide which detection is tried for which star; everything after is fitted here, on this pipeline's own terms.
site = site_solution(name)
if site and (site['w'], site['h']) == (W, H):
    p = dict(MODELS[name], ra0=site['crval'][0], dec0=site['crval'][1]); X0, Y0 = site_to_picture(site, ra, de); seeded = True
else:
    p = MODELS[name]; fx, fy, c = fwd(p, ra, de); X0, Y0 = fx*W, fy*H; seeded = False
print('starting positions from', 'the site plate solution' if seeded else 'the rough guess in sky.py')
a0, d0 = p['ra0']*D2R, p['dec0']*D2R; A, Dd = np.radians(ra), np.radians(de)
cc = np.sin(d0)*np.sin(Dd)+np.cos(d0)*np.cos(Dd)*np.cos(A-a0)
xi = np.cos(Dd)*np.sin(A-a0)/cc; eta = (np.cos(d0)*np.sin(Dd)-np.sin(d0)*np.cos(Dd)*np.cos(A-a0))/cc
def basis(u, v, deg): return np.stack([u**i*v**j for i in range(deg+1) for j in range(deg+1-i)], 1)
dt = cKDTree(det[:, :2])
inf = (cc > 0.2) & (X0 > -50) & (X0 < W+50) & (Y0 > -50) & (Y0 < H+50)
bright = np.nonzero(inf & (mag < (6.0 if seeded else 4.6)))[0]
pairs = []
for i in bright:
    ks = dt.query_ball_point([X0[i], Y0[i]], 15 if seeded else 120)
    if ks: pairs.append((i, max(ks, key=lambda k: ap[k])))
pairs = np.array(pairs); print('bright pairs', len(pairs))
rng = np.random.default_rng(0); best = None
Bp = basis(xi[pairs[:, 0]], eta[pairs[:, 0]], 2); tgt = det[pairs[:, 1], :2]
for t in range(4000):
    s = rng.choice(len(pairs), 8, replace=False)
    cx = np.linalg.lstsq(Bp[s], tgt[s, 0], rcond=None)[0]; cy = np.linalg.lstsq(Bp[s], tgt[s, 1], rcond=None)[0]
    r = np.hypot(Bp @ cx - tgt[:, 0], Bp @ cy - tgt[:, 1]); n = (r < 6).sum()
    if best is None or n > best[0]: best = (n, cx, cy)
print('RANSAC inliers (deg2, <6px):', best[0], '/', len(pairs))
# grow with full catalogue, increasing degree
B2 = basis(xi, eta, 2); px, py = B2 @ best[1], B2 @ best[2]
for deg, rad, ml in [(2, 6, 5.5), (3, 5, 6.5), (DEG, 4, 7.5), (DEG, 3, 8.0), (DEG, 3, 8.0)]:
    sel = np.nonzero((cc > 0.2) & (px > 4) & (px < W-4) & (py > 4) & (py < H-4) & (mag < ml))[0]
    d, k = dt.query(np.c_[px[sel], py[sel]], distance_upper_bound=rad); g = np.isfinite(d); m, kk = sel[g], k[g]
    u, cnt = np.unique(kk, return_counts=True); dup = set(u[cnt > 1]); keep = np.array([q not in dup for q in kk]); m, kk = m[keep], kk[keep]
    B = basis(xi[m], eta[m], deg); w = np.ones(len(m), bool)
    for _ in range(3):
        cx = np.linalg.lstsq(B[w], det[kk[w], 0], rcond=None)[0]; cy = np.linalg.lstsq(B[w], det[kk[w], 1], rcond=None)[0]
        r = np.hypot(det[kk, 0]-B@cx, det[kk, 1]-B@cy); w = r < max(1.5, 3*1.48*np.median(r[w]))
    Ba = basis(xi, eta, deg); px, py = Ba @ cx, Ba @ cy
    print(f'deg {deg} V<{ml}: fit on {w.sum()} stars, rms {np.sqrt(np.mean(r[w]**2)):.2f}px, median {np.median(r[w]):.2f}px')
infield = (cc > 0.2) & (px > 4) & (px < W-4) & (py > 4) & (py < H-4)
dall = dt.query(np.c_[px, py])[0]
rp = np.c_[rng.uniform(0, W, 20000), rng.uniform(0, H, 20000)]; chance = np.mean(dt.query(rp)[0] < 3)
for lim in [3, 4, 5, 6, 7, 8]:
    s = infield & (mag < lim); print(f'  V<{lim}: {np.mean(dall[s] < 3):.3f} within 3px (n={s.sum()})')
print('chance', chance)
json.dump({'deg': deg, 'cx': cx.tolist(), 'cy': cy.tolist(), 'ra0': p['ra0'], 'dec0': p['dec0'], 'W': W, 'H': H, 'n': int(w.sum()),
           'rms': float(np.sqrt(np.mean(r[w]**2))), 'chance3': float(chance)}, open(f'{name}_solve.json', 'w'))
np.save(f'{name}_det2.npy', np.c_[det, ap])
