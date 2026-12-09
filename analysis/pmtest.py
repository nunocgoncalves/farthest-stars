"""Proper-motion test: for every catalogue star whose 26.94-year proper motion moves it >= 1.2 px in a photo,
measure the light centroid and compare its distance to the epoch-2000 and epoch-2026.94 predictions."""
import sys, json, numpy as np
from paths import *
from verify2 import *
from scipy.spatial import cKDTree
C = load_cat()
ra26 = np.array([s['ra26'] for s in C]); de26 = np.array([s['dec26'] for s in C]); ra0 = np.array([s['ra'] for s in C]); de0 = np.array([s['dec'] for s in C]); v = np.array([s['v'] for s in C])
out = {}
for name, vlim in [('wide', 9.4), ('tele', 11.0)]:
    sol = json.load(open(f'{name}_final.json'))
    rgb, L = lum(name); H, W = L.shape
    S, Rc, Bc = bgsub(L, H, W), bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    X, Y, cc = project(sol, ra26, de26); X0, Y0, _ = project(sol, ra0, de0)
    xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], ra26, de26)
    inside = (cc > 0.3) & (np.degrees(np.arctan(np.hypot(xi_, eta_))) <= sol['rmax_deg']) & (X > 20) & (X < W - 20) & (Y > 20) & (Y < H - 20)
    ii = np.nonzero(inside)[0]; T = cKDTree(np.c_[X[ii], Y[ii]])
    shift = np.hypot(X - X0, Y - Y0)
    rows = []
    for i in np.nonzero(inside & (v <= vlim) & (shift >= 1.2))[0]:
        near = [ii[j] for j in T.query_ball_point([X[i], Y[i]], 8) if ii[j] != i and v[ii[j]] < v[i] + 2]
        if near: continue
        m = measure(S, Rc, Bc, noise, X[i], Y[i], 4)
        if not m or m['snr'] < 10: continue
        d26 = float(np.hypot(m['cx'] - X[i], m['cy'] - Y[i])); d00 = float(np.hypot(m['cx'] - X0[i], m['cy'] - Y0[i]))
        rows.append(dict(hip=C[i]['hip'], name=designation(C[i]), v=round(float(v[i]), 2), shift=round(float(shift[i]), 2), d2026=round(d26, 2), d2000=round(d00, 2), snr=round(m['snr'])))
    d26 = np.array([r['d2026'] for r in rows]); d00 = np.array([r['d2000'] for r in rows])
    summ = dict(n=len(rows), median_shift_px=round(float(np.median([r['shift'] for r in rows])), 2), median_offset_2026=round(float(np.median(d26)), 2),
                median_offset_2000=round(float(np.median(d00)), 2), closer_to_2026=int(np.sum(d26 < d00)))
    print(name, summ)
    for r in sorted(rows, key=lambda r: -r['shift'])[:12]: print('   ', r)
    out[name] = dict(summary=summ, stars=rows)
json.dump(out, open('pmtest.json', 'w'), indent=1)
