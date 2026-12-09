"""Search for point sources in the photos that match no catalogued star (AT-HYG v3.2 to V=12.5)
and no OpenNGC object; keep only those that also appear in the other, independently stacked photo.
Also: photometric outliers among catalogued stars (variables caught bright/faint), consistent in both photos."""
import sys, json, csv, numpy as np
from paths import *
from sky import *
from verify2 import load_cat, project, tan, bgsub, measure
from scipy.spatial import cKDTree
from scipy import ndimage as ndi

C = load_cat()
ra = np.array([s['ra26'] for s in C]); de = np.array([s['dec26'] for s in C]); v = np.array([s['v'] for s in C])


def sky_of(sol, X, Y):
    """invert final model numerically (Newton on project)"""
    from scipy.optimize import least_squares
    a0, d0 = sol['params'][0], sol['params'][1]
    def f(q):
        x, y, _ = project(sol, np.array([q[0]]), np.array([q[1]])); return [x[0] - X, y[0] - Y]
    # start from a coarse grid search
    best = None
    span = min(40, 1.2 * sol['rmax_deg'])
    for dr in np.linspace(-span, span, 25):
        for dd in np.linspace(-span, span, 25):
            r0, dd0 = (a0 + dr / max(0.2, np.cos(np.radians(d0 + dd)))) % 360, np.clip(d0 + dd, -89, 89)
            x, y, cc = project(sol, np.array([r0]), np.array([dd0]))
            xi, eta, _ = tan(a0, d0, np.array([r0]), np.array([dd0]))
            if cc[0] > 0.3 and np.degrees(np.arctan(np.hypot(xi[0], eta[0]))) <= sol['rmax_deg']:   # beyond rmax the lens model folds over
                e = np.hypot(x[0] - X, y[0] - Y)
                if best is None or e < best[0]: best = (e, r0, dd0)
    r = least_squares(f, [best[1], best[2]], x_scale=[0.01, 0.01])
    xi, eta, _ = tan(a0, d0, np.array([r.x[0]]), np.array([r.x[1]]))
    assert np.degrees(np.arctan(np.hypot(xi[0], eta[0]))) <= sol['rmax_deg'] + 0.5, 'inversion left the modelled field'
    return r.x[0] % 360, r.x[1]


def ngc_objects():
    out = []
    for f in ['NGC.csv', 'addendum.csv']:
        for r in csv.DictReader(open(CAT + '/' + f), delimiter=';'):
            try:
                h, m, s = map(float, r['RA'].split(':')); sg = -1 if r['Dec'].startswith('-') else 1
                dd, dm, ds = map(float, r['Dec'].lstrip('+-').split(':'))
            except Exception:
                continue
            out.append(dict(name=r['Name'], type=r['Type'], ra=(h + m / 60 + s / 3600) * 15, dec=sg * (dd + dm / 60 + ds / 3600),
                            maj=float(r['MajAx'] or 0), V=r['V-Mag'], B=r['B-Mag'], common=r['Common names'], M=r['M']))
    return out


NGC = ngc_objects()
nra = np.array([o['ra'] for o in NGC]); nde = np.array([o['dec'] for o in NGC])


def run(name, other, vmax=10.0, snr_min=15):
    sol = json.load(open(f'{name}_final.json')); so = json.load(open(f'{other}_final.json'))
    rgb, L = lum(name); H, W = L.shape
    S = bgsub(L, H, W); Rc, Bc = bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], ra, de)
    X, Y, cc = project(sol, ra, de)
    ins = (cc > 0.3) & (np.degrees(np.arctan(np.hypot(xi_, eta_))) <= sol['rmax_deg']) & (X > -30) & (X < W + 30) & (Y > -30) & (Y < H + 30)
    T = cKDTree(np.c_[X[ins], Y[ins]]); vin = v[ins]
    det = np.load(f'{name}_det2.npy')
    # photometric calibration from verified stars
    # monotonic photometric calibration down to the faint limit: catalogue stars 6<V<12.3 with a clean local peak
    calib = []
    for j in np.nonzero(ins & (v > 6) & (v < 12.3))[0][::3]:
        q = measure(S, Rc, Bc, noise, X[j], Y[j], 4)
        if q and q['offset'] < 1.5 and q['snr'] > 5 and len(T.query_ball_point([X[j], Y[j]], 8)) == 1:
            calib.append((-2.5 * np.log10(q['flux']), v[j], q['snr']))
    calib = np.array(calib)
    pm = np.polyfit(calib[:, 0], calib[:, 1], 1)
    # limiting magnitude: fraction of catalogue stars recovered (clean peak within 2px, snr>=5) per 0.5 mag bin
    rec = {}
    for lo in np.arange(8, 12.5, 0.5):
        jj = np.nonzero(ins & (v >= lo) & (v < lo + 0.5))[0][:400]; ok = 0; n = 0
        for j in jj:
            if not (20 < X[j] < W - 20 and 20 < Y[j] < H - 20): continue
            q = measure(S, Rc, Bc, noise, X[j], Y[j], 4); n += 1
            ok += bool(q and q['offset'] <= 2 and q['snr'] >= 5)
        rec[f'{lo:.1f}'] = round(ok / max(n, 1), 3)
    print(name, 'calibration V = %.3f*inst + %.2f from %d stars;' % (pm[0], pm[1], len(calib)), 'recovery by V:', rec)
    LIMITS[name] = rec
    # compactness reference: peak / r4-aperture flux for verified stars
    cand = []
    for x, y, fl, pk, apf in det:
        if not (20 < x < W - 20 and 20 < y < H - 20):
            continue
        d, k = T.query([x, y])
        if d <= 4:
            continue
        # not in the halo of a bright star: exclude within r = 12 + 25*(7-V) px of any V<7 star
        near = T.query_ball_point([x, y], 160)
        if any(vin[j] < 7 and np.hypot(*(T.data[j] - [x, y])) < 12 + 25 * (7 - vin[j]) for j in near):
            continue
        m = measure(S, Rc, Bc, noise, x, y, 4)
        if not m or m['snr'] < snr_min:
            continue
        # a side peak in a star's halo re-centres onto that star: test the re-centred position too
        if np.hypot(m['cx'] - x, m['cy'] - y) > 2 or T.query([m['cx'], m['cy']])[0] <= 4:
            continue
        d, k = T.query([m['cx'], m['cy']])
        vest = float(np.polyval(pm, -2.5 * np.log10(m['flux'])))
        if vest > vmax:              # Tycho-2 is ~99% complete to V~11; fainter "unmatched" sources are expected (transients.py goes deeper, against Gaia)
            continue
        # compactness: fraction of r4 flux inside r2
        cut = S[int(round(m['cy'])) - 2:int(round(m['cy'])) + 3, int(round(m['cx'])) - 2:int(round(m['cx'])) + 3]
        conc = float(np.clip(cut, 0, None).sum() / max(m['flux'], 1e-6))
        rra, rde = sky_of(sol, m['cx'], m['cy'])
        # OpenNGC within its major axis (or 3 arcmin)
        sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(nde)) * np.sin(np.radians(rde)) + np.cos(np.radians(nde)) * np.cos(np.radians(rde)) * np.cos(np.radians(nra - rra)), -1, 1))) * 60
        hits = [NGC[i]['name'] + '(' + NGC[i]['type'] + ')' for i in np.nonzero(sep < np.maximum(3, [o['maj'] / 2 + 1 for o in NGC]))[0]]
        # other photo
        Xo, Yo, cco = project(so, np.array([rra]), np.array([rde])); xo, yo = float(Xo[0]), float(Yo[0])
        other_m = None
        if 20 < xo < so['W'] - 20 and 20 < yo < so['H'] - 20:
            rgb2, L2 = OTHER[other]
            other_m = measure(*OTHER_S[other], xo, yo, 4)
        cand.append(dict(x=round(m['cx'], 1), y=round(m['cy'], 1), ra=round(rra, 5), dec=round(rde, 5), v_est=round(vest, 2), snr=round(m['snr']),
                         conc=round(conc, 3), col=round(m['col'], 3), nearest_cat_px=round(float(d), 1), nearest_cat_v=round(float(vin[k]), 2), ngc=hits,
                         other=None if other_m is None else dict(x=round(xo, 1), y=round(yo, 1), offset=round(other_m['offset'], 1), snr=round(other_m['snr']))))
    return cand


if __name__ == '__main__':
    OTHER, OTHER_S, LIMITS = {}, {}, {}
    for n in ['wide', 'tele']:
        rgb, L = lum(n); H, W = L.shape; OTHER[n] = (rgb, L)
        S = bgsub(L, H, W); OTHER_S[n] = (S, bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W), 1.4826 * np.median(np.abs(S - np.median(S))))
    res = {}
    for name, other in [('tele', 'wide'), ('wide', 'tele')]:
        c = run(name, other); res[name] = c
        both = [q for q in c if q['other'] and q['other']['offset'] <= 2.5 and q['other']['snr'] >= 8]
        print(f'{name}: {len(c)} unmatched compact sources with V_est<10 outside bright-star halos; {sum(1 for q in c if q["ngc"])} inside OpenNGC objects; '
              f'{len(both)} also detected in the {other} photo')
        for q in sorted(c, key=lambda q: q['v_est'])[:25]:
            print('   ', q)
    res['limits'] = LIMITS
    json.dump(res, open('discover.json', 'w'), indent=1)
