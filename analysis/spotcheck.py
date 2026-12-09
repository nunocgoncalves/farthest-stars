"""Measure named faint / nearby stars below the V<=8 verification limit (same method as verify2).
Proper-motion test: compare light centroid with the catalogue position at epoch 2000 and at 2026.94."""
import sys, json, numpy as np
from paths import *
from verify2 import *
TARGETS = {'1475': 'Groombridge 34 A', '110893': 'Kruger 60', '104214': '61 Cyg A', '104217': '61 Cyg B', '103096': 'HIP 103096 (M2 V)', '4856': 'HIP 4856 (M3.5 V)', '86162': 'HIP 86162 (M3.5 V)'}
C = load_cat(); byhip = {s['hip']: s for s in C if s['hip']}
res = {}
for name in ['wide', 'tele']:
    sol = json.load(open(f'{name}_final.json'))
    rgb, L = lum(name); H, W = L.shape
    S, Rc, Bc = bgsub(L, H, W), bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    rng = np.random.default_rng(7); co = []
    while len(co) < 4000:
        q = measure(S, Rc, Bc, noise, rng.uniform(15, W - 15), rng.uniform(15, H - 15), 4)
        if q: co.append((q['offset'], q['snr']))
    co = np.array(co)
    for hip, lab in TARGETS.items():
        s = byhip.get(hip)
        if not s: continue
        X, Y, cc = project(sol, np.array([s['ra26'], s['ra']]), np.array([s['dec26'], s['dec']]))
        xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], np.array([s['ra26']]), np.array([s['dec26']]))
        if not (cc[0] > 0.3 and np.degrees(np.arctan(np.hypot(xi_[0], eta_[0]))) <= sol['rmax_deg'] and 14 < X[0] < W - 14 and 14 < Y[0] < H - 14):
            print(name, lab, 'outside frame'); continue
        m = measure(S, Rc, Bc, noise, X[0], Y[0], 4)
        if not m: print(name, lab, 'no measurement'); continue
        d26 = float(np.hypot(m['cx'] - X[0], m['cy'] - Y[0])); d00 = float(np.hypot(m['cx'] - X[1], m['cy'] - Y[1]))
        pmshift = float(np.hypot(X[0] - X[1], Y[0] - Y[1]))
        r = dict(image=name, v=round(s['v'], 2), x=round(float(X[0]), 1), y=round(float(Y[0]), 1), offset_2026=round(d26, 2), offset_2000=round(d00, 2),
                 pm_shift_px=round(pmshift, 2), snr=round(m['snr'], 1), p_chance=round(float(np.mean((co[:, 0] <= d26) & (co[:, 1] >= min(m['snr'], 8)))), 4))
        res.setdefault(lab, []).append(r); print(lab, r)
json.dump(res, open('spotcheck.json', 'w'), indent=1)
