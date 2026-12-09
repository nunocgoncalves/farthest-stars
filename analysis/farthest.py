"""What is the most distant thing actually recorded? Test every OpenNGC galaxy (B or V < 13.5) in each frame,
plus named AGN, for excess light at its position after masking catalogued stars; significance from random positions."""
import sys, json, numpy as np
from paths import *
from sky import *
from verify2 import load_cat, project, tan, bgsub, measure
from discover import NGC, ngc_objects
from scipy.spatial import cKDTree

EXTRA = [dict(name='BL Lacertae', type='BLLac', ra=330.680381, dec=42.277772, maj=0.1, V='14', B='', common='BL Lac (z=0.069)'),
         dict(name='3C 66A', type='BLLac', ra=35.665048, dec=43.035500, maj=0.1, V='15', B='', common='blazar'),
         dict(name='S5 0716+714', type='BLLac', ra=110.472701, dec=71.343434, maj=0.1, V='14', B='', common='blazar'),
         dict(name='3C 48', type='QSO', ra=24.422081, dec=33.159759, maj=0.1, V='16.2', B='', common='quasar z=0.367')]
C = load_cat(); cra = np.array([s['ra26'] for s in C]); cde = np.array([s['dec26'] for s in C]); cv = np.array([s['v'] for s in C])


def mag(o):
    for k in ('V', 'B'):
        try:
            return float(o[k])
        except (TypeError, ValueError):
            pass
    return 99


def run(name):
    sol = json.load(open(f'{name}_final.json')); rgb, L = lum(name); H, W = L.shape; S = bgsub(L, H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    scale = 1 / np.hypot(sol['params'][2], sol['params'][3]) * 206265   # arcsec per px at centre
    # star mask from catalogue: radius grows with brightness
    X, Y, cc = project(sol, cra, cde); xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], cra, cde)
    ins = (cc > 0.3) & (np.degrees(np.arctan(np.hypot(xi_, eta_))) <= sol['rmax_deg']) & (X > -50) & (X < W + 50) & (Y > -50) & (Y < H + 50)
    mask = np.zeros((H, W), bool)
    for x, y, m in zip(X[ins], Y[ins], cv[ins]):
        r = int(np.clip(3 + 3.0 * (11 - m), 3, 40)); xi0, yi0 = int(round(x)), int(round(y))
        y0, y1, x0, x1 = max(0, yi0 - r), min(H, yi0 + r + 1), max(0, xi0 - r), min(W, xi0 + r + 1)
        if y1 <= y0 or x1 <= x0: continue
        yy, xx = np.mgrid[y0:y1, x0:x1]; mask[y0:y1, x0:x1] |= (xx - x) ** 2 + (yy - y) ** 2 <= r * r
    def excess(x, y, rap):
        rin, rout = rap + 6, rap + 18; xi0, yi0 = int(round(x)), int(round(y))
        if not (rout < xi0 < W - rout and rout < yi0 < H - rout): return None
        sl = (slice(yi0 - rout, yi0 + rout + 1), slice(xi0 - rout, xi0 + rout + 1)); yy, xx = np.mgrid[-rout:rout + 1, -rout:rout + 1]
        rr = np.hypot(xx - (x - xi0), yy - (y - yi0)); sub = S[sl]; mk = ~mask[sl]
        a = (rr <= rap) & mk; b = (rr >= rin) & (rr <= rout) & mk
        if a.sum() < 0.3 * (rr <= rap).sum() or b.sum() < 20: return None
        return float(np.mean(sub[a]) - np.median(sub[b])), int(a.sum())
    objs = [o for o in NGC if o['type'] in ('G', 'GPair', 'GTrpl', 'GGroup') and mag(o) < 13.5] + EXTRA
    ora = np.array([o['ra'] for o in objs]); ode = np.array([o['dec'] for o in objs])
    OX, OY, occ = project(sol, ora, ode); oxi, oeta, _ = tan(sol['params'][0], sol['params'][1], ora, ode)
    oin = (occ > 0.3) & (np.degrees(np.arctan(np.hypot(oxi, oeta))) <= sol['rmax_deg']) & (OX > 30) & (OX < W - 30) & (OY > 30) & (OY < H - 30)
    rng = np.random.default_rng(5); out = []
    for i in np.nonzero(oin)[0]:
        o = objs[i]; rap = int(np.clip(o['maj'] * 60 / 2 / scale * 0.7, 2, 25))
        e = excess(OX[i], OY[i], rap)
        if e is None:
            out.append(dict(name=o['name'], common=o['common'], mag=mag(o), x=round(float(OX[i])), y=round(float(OY[i])), note='masked by star / edge')); continue
        ctrl = []
        while len(ctrl) < 1500:
            q = excess(rng.uniform(40, W - 40), rng.uniform(40, H - 40), rap)
            if q: ctrl.append(q[0])
        ctrl = np.array(ctrl); p = float((np.sum(ctrl >= e[0]) + 1) / (len(ctrl) + 1)); z = float((e[0] - np.median(ctrl)) / (1.4826 * np.median(np.abs(ctrl - np.median(ctrl)))))
        pt = measure(S, S, S, noise, OX[i], OY[i], 3) if o['type'] in ('BLLac', 'QSO') else None
        out.append(dict(name=o['name'], common=o['common'], type=o['type'], mag=mag(o), maj_arcmin=o['maj'], x=round(float(OX[i])), y=round(float(OY[i])), rap_px=rap,
                        excess=round(e[0], 3), z=round(z, 2), p=round(p, 4), point=None if pt is None else dict(offset=round(pt['offset'], 1), snr=round(pt['snr'], 1))))
    out.sort(key=lambda d: d.get('p', 2))
    print(f'{name}: {scale:.1f}"/px; {len(out)} galaxies/AGN in frame (mag<13.5)')
    for d in out: print('  ', d)
    return out


if __name__ == '__main__':
    json.dump({n: run(n) for n in ['wide', 'tele']}, open('farthest.json', 'w'), indent=1)
