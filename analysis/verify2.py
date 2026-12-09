"""Per-star verification v2: final physical plate solutions + AT-HYG v3.2 (Tycho-2 + Gaia DR3).

For every catalogue star to V<=VLIM inside a photo:
  offset  distance from predicted pixel to the local light centroid (search radius 5 px)
  snr     aperture S/N
  dmag    instrumental mag minus fitted photometric relation
  dcol    measured log(R/B) minus fitted colour relation, in sigma
  blend   comparably bright catalogue star within 10 px
Chance baseline: identical measurement at random positions.
usage: verify2.py <wide|tele>
"""
import sys, json, pickle, numpy as np
from paths import *
from sky import *
from scipy import ndimage as ndi
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

import os
VLIM = float(os.environ.get('VLIM', 8.0))
CATPKL = CAT + '/athyg_field.pkl'
GRK = dict(Alp='α', Bet='β', Gam='γ', Del='δ', Eps='ε', Zet='ζ', Eta='η', The='θ', Iot='ι', Kap='κ', Lam='λ', Mu='μ', Nu='ν', Xi='ξ', Omi='ο', Pi='π', Rho='ρ', Sig='σ', Tau='τ', Ups='υ', Phi='φ', Chi='χ', Psi='ψ', Ome='ω')


def load_cat():
    c = pickle.load(open(CATPKL, 'rb')); cols = c['cols']; out = []
    for r in c['rows']:
        d = dict(zip(cols, r))
        ci = float(d['ci']) if d['ci'] not in ('', None) else None
        v = d['mag']
        if d['mag_src'] == 'T' and ci is not None:      # Tycho VT, BT-VT -> Johnson V, B-V (ESA 1997, Vol. 1 §1.3)
            v = v - 0.090 * ci; ci = 0.850 * ci
        dt = 26.94
        dec = d['dec'] + d['pmde'] * dt / 3.6e6; ra = d['ra'] + d['pmra'] * dt / 3.6e6 / np.cos(np.radians(d['dec']))
        out.append(dict(d, v=v, bv=ci, ra26=ra, dec26=dec))
    return out


def designation(s):
    b = s['bayer']
    if b:
        base = b.rstrip('0123456789'); sup = b[len(base):]
        return f"{GRK.get(base, base)}{('-' + sup) if sup else ''} {s['con']}"
    if s['flam']:
        return f"{s['flam']} {s['con']}"
    if s['hr']:
        return f"HR {s['hr']}"
    if s['hd']:
        return f"HD {s['hd']}"
    if s['hip']:
        return f"HIP {s['hip']}"
    return f"TYC {s['tyc']}"


def tan(ra0, dec0, ra, de):
    a0, d0, A, Dd = np.radians(ra0), np.radians(dec0), np.radians(ra), np.radians(de)
    cc = np.sin(d0) * np.sin(Dd) + np.cos(d0) * np.cos(Dd) * np.cos(A - a0)
    return np.cos(Dd) * np.sin(A - a0) / cc, (np.cos(d0) * np.sin(Dd) - np.sin(d0) * np.cos(Dd) * np.cos(A - a0)) / cc, cc


def project(sol, ra, de):
    ra0, dec0, a, b, c, d, x0, y0, k1, k2, k3 = sol['params']
    xi, eta, cc = tan(ra0, dec0, ra, de); r2 = xi * xi + eta * eta; f = 1 + k1 * r2 + k2 * r2 ** 2 + k3 * r2 ** 3
    X, Y = a * xi * f + b * eta * f + x0, c * xi * f + d * eta * f + y0
    g = sol['grid']; gx = np.clip(np.atleast_1d(X) / sol['W'] * g['nx'], 0, g['nx']); gy = np.clip(np.atleast_1d(Y) / sol['H'] * g['ny'], 0, g['ny'])
    X = X + map_coordinates(np.array(g['dx']), [gy, gx], order=1, mode='nearest').reshape(np.shape(X))
    Y = Y + map_coordinates(np.array(g['dy']), [gy, gx], order=1, mode='nearest').reshape(np.shape(Y))
    return X, Y, cc


def bgsub(ch, H, W):
    bg = ndi.median_filter(ch[::4, ::4], size=31)
    bg = ndi.zoom(bg, (H / bg.shape[0], W / bg.shape[1]), order=1)[:H, :W]
    return ch - bg


def measure(S, Rc, Bc, noise, X, Y, rap):
    H, W = S.shape; xi, yi = int(round(X)), int(round(Y))
    if not (14 <= xi < W - 14 and 14 <= yi < H - 14):
        return None
    win = S[yi - 5:yi + 6, xi - 5:xi + 6]; gy, gx = np.mgrid[-5:6, -5:6]
    w = np.where(gx ** 2 + gy ** 2 <= 25, win, -np.inf); k = np.unravel_index(np.argmax(w), w.shape)
    cx, cy = float(xi - 5 + k[1]), float(yi - 5 + k[0])
    yy, xx = np.mgrid[-rap:rap + 1, -rap:rap + 1]; ap = xx ** 2 + yy ** 2 <= rap * rap
    for _ in range(6):
        ix, iy = int(round(cx)), int(round(cy))
        if not (rap + 1 <= ix < W - rap - 1 and rap + 1 <= iy < H - rap - 1):
            return None
        cut = np.clip(S[iy - rap:iy + rap + 1, ix - rap:ix + rap + 1], 0, None) * ap; tot = cut.sum()
        if tot <= 0:
            return None
        cx, cy = ix + (xx * cut).sum() / tot, iy + (yy * cut).sum() / tot
    ix, iy = int(round(cx)), int(round(cy))
    sl = (slice(iy - rap, iy + rap + 1), slice(ix - rap, ix + rap + 1))
    f = S[sl][ap].sum(); r = np.clip(Rc[sl][ap], 0, None).sum(); b = np.clip(Bc[sl][ap], 0, None).sum()
    return dict(cx=float(cx), cy=float(cy), offset=float(np.hypot(cx - X, cy - Y)), flux=float(f),
                snr=float(f / (noise * np.sqrt(ap.sum()))), col=float(np.log10((r + 1) / (b + 1))))


def run(name):
    sol = json.load(open(f'{name}_final.json'))
    rgb, L = lum(name); H, W = L.shape
    S, Rc, Bc = bgsub(L, H, W), bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    C = load_cat()
    ra = np.array([s['ra26'] for s in C]); de = np.array([s['dec26'] for s in C]); v = np.array([s['v'] for s in C])
    X, Y, cc = project(sol, ra, de)
    xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], ra, de)
    inside = (cc > 0.3) & (np.degrees(np.arctan(np.hypot(xi_, eta_))) <= sol['rmax_deg']) & (X > 14) & (X < W - 14) & (Y > 14) & (Y < H - 14)
    ii = np.nonzero(inside)[0]; T = cKDTree(np.c_[X[ii], Y[ii]])
    out = []
    for i in np.nonzero(inside & (v <= VLIM))[0]:
        rap = 4 if v[i] > 5 else (6 if v[i] > 3 else 9)
        m = measure(S, Rc, Bc, noise, X[i], Y[i], rap)
        if not m:
            continue
        near = [ii[j] for j in T.query_ball_point([X[i], Y[i]], 10) if ii[j] != i]
        blend = [round(float(v[j]), 2) for j in near if v[j] < v[i] + 1.5]
        s = C[i]
        dist_ly = float(s['dist']) * 3.26156 if s['dist'] not in ('', None) else None
        out.append(dict(id=s['id'], tyc=s['tyc'], gaia=s['gaia'], hip=s['hip'], hd=s['hd'], hr=s['hr'], proper=s['proper'], bayer=s['bayer'],
                        flam=s['flam'], con=s['con'], designation=designation(s), ra=float(ra[i]), dec=float(de[i]), v=round(float(v[i]), 3),
                        bv=None if s['bv'] is None else round(float(s['bv']), 3), dist_ly=dist_ly, dist_src=s['dist_src'], spect=s['spect'],
                        x=float(X[i]), y=float(Y[i]), fx=float(X[i] / W), fy=float(Y[i] / H), blend=blend, **m))
    rng = np.random.default_rng(7); ctrl = []
    while len(ctrl) < 5000:
        q = measure(S, Rc, Bc, noise, rng.uniform(15, W - 15), rng.uniform(15, H - 15), 4)
        if q: ctrl.append(q)
    co = np.array([q['offset'] for q in ctrl]); cs = np.array([q['snr'] for q in ctrl])
    clean = [s for s in out if s['offset'] < 2 and not s['blend'] and s['snr'] > 10 and 4.5 < s['v'] < min(VLIM, 9.5) and s['bv'] is not None]
    vv = np.array([s['v'] for s in clean]); im = np.array([-2.5 * np.log10(s['flux']) for s in clean])
    pm = np.polyfit(vv, im, 2); rho_m = spearmanr(vv, im).statistic; sm = np.std(im - np.polyval(pm, vv))
    bv = np.array([s['bv'] for s in clean]); co_ = np.array([s['col'] for s in clean])
    pc = np.polyfit(bv, co_, 1); rho_c = spearmanr(bv, co_).statistic; sc = np.std(co_ - np.polyval(pc, bv))
    for s in out:
        s['dmag'] = float(-2.5 * np.log10(max(s['flux'], 1e-3)) - np.polyval(pm, s['v']))
        s['dcol'] = None if s['bv'] is None else float((s['col'] - np.polyval(pc, s['bv'])) / sc)
        tol = 3.0 if s['v'] < 3 else 2.0
        photo_ok = s['v'] <= 4.5 or abs(s['dmag']) < max(1.2, 3 * sm)
        col_ok = s['dcol'] is None or s['v'] <= 3 or s['snr'] > 150 or abs(s['dcol']) < 3   # saturated cores distort colour
        s['checks'] = dict(position=s['offset'] <= tol, signal=s['snr'] >= 8, brightness=bool(photo_ok), colour=bool(col_ok), unblended=not s['blend'])
        s['verified'] = all(s['checks'].values())
        s['p_chance_position'] = float(np.mean(co <= s['offset']))
    summ = dict(image=name, anchors=sol['n'], cv_median_px=round(sol['cv_median'], 2), cv_p95_px=round(sol['cv_p95'], 2),
                n_measured=len(out), n_verified=sum(s['verified'] for s in out),
                photometry=dict(spearman=round(rho_m, 3), scatter_mag=round(sm, 2), n=len(vv)), colour=dict(spearman=round(rho_c, 3), n=len(bv)),
                chance_position_le_2px=round(float(np.mean(co <= 2)), 4), chance_position_and_snr=round(float(np.mean((co <= 2) & (cs >= 8))), 4))
    for lim in [3, 4, 5, 6, 7, 8, 9, 10]:
        sub = [s for s in out if s['v'] < lim]
        summ[f'verified_frac_V<{lim}'] = round(np.mean([s['verified'] for s in sub]), 3) if sub else None
        summ[f'position_ok_frac_V<{lim}'] = round(np.mean([s['checks']['position'] for s in sub]), 3) if sub else None
    json.dump(dict(summary=summ, stars=out), open(f'{name}_verify2.json', 'w'))
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    run(sys.argv[1])
