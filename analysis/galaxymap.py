"""Second test for the faint galaxies farthest.py flags: is the excess light centred on the catalogued position?
For each galaxy, measure the same aperture excess on a grid of positions up to 150 px around it (stars masked the same way).
A real galaxy gives a peak at the catalogued position that stands out from its own surroundings; a lumpy background does not."""
import json, numpy as np
from paths import *
from sky import lum
from verify2 import load_cat, project, tan, bgsub
from discover import NGC

C = load_cat(); cra = np.array([s['ra26'] for s in C]); cde = np.array([s['dec26'] for s in C]); cv = np.array([s['v'] for s in C])
NAMES = ['NGC0205', 'NGC0221', 'IC0342', 'NGC0661', 'NGC0891', 'NGC0185', 'NGC0147', 'NGC0404', 'NGC2300', 'NGC2336', 'IC0010', 'NGC2146']


def run(name, path):
    sol = json.load(open(f'{name}_final.json')); rgb = np.asarray(__import__('PIL.Image', fromlist=['Image']).open(path).convert('RGB'), dtype=np.float32)
    L = rgb.mean(axis=2); H, W = L.shape; S = bgsub(L, H, W)
    scale = 1 / np.hypot(sol['params'][2], sol['params'][3]) * 206265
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
        return float(np.mean(sub[a]) - np.median(sub[b]))

    out = {}
    for o in NGC:
        if o['name'] not in NAMES: continue
        ox, oy, occ = project(sol, np.array([o['ra']]), np.array([o['dec']])); ox, oy = float(ox[0]), float(oy[0])
        if not (occ[0] > 0.3 and 30 < ox < W - 30 and 30 < oy < H - 30): continue
        rap = int(np.clip(o['maj'] * 60 / 2 / scale * 0.7, 2, 25))
        e0 = excess(ox, oy, rap)
        grid = []
        for dy in range(-150, 151, 3):
            for dx in range(-150, 151, 3):
                e = excess(ox + dx, oy + dy, rap)
                if e is not None: grid.append((dx, dy, e))
        g = np.array(grid); r = np.hypot(g[:, 0], g[:, 1])
        ring = g[r > 2 * rap + 20, 2]                       # the surroundings, clear of the galaxy itself
        med, sig = np.median(ring), 1.4826 * np.median(np.abs(ring - np.median(ring)))
        k = np.argmax(g[:, 2]); inner = r <= max(6, rap)
        out[o['name']] = dict(common=o['common'], x=round(ox), y=round(oy), rap_px=rap, excess=None if e0 is None else round(e0, 3),
                              local_z=None if e0 is None else round((e0 - med) / sig, 2),
                              frac_surroundings_higher=None if e0 is None else round(float(np.mean(ring >= e0)), 4),
                              peak_offset_px=[int(g[k, 0]), int(g[k, 1])], peak_local_z=round((g[k, 2] - med) / sig, 2),
                              inner_peak_local_z=round((g[inner, 2].max() - med) / sig, 2) if inner.any() else None)
        print(name, path, o['name'], out[o['name']])
    return out


if __name__ == '__main__':
    import os
    paths = {'current': f'{IMG}/wide.jpg'}
    if os.path.exists('wide-v1.jpg'): paths['first version'] = 'wide-v1.jpg'   # first processing of the same frames (run.sh takes it from git history)
    json.dump({k: run('wide', p) for k, p in paths.items()}, open('galaxymap.json', 'w'), indent=1)
