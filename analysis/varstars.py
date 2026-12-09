import sys, json, numpy as np
from paths import *
from sky import *
from verify2 import load_cat, project, tan, bgsub, measure
from astropy.time import Time
JD = Time('2026-12-08 21:30', scale='utc').jd
C = load_cat(); byhip = {str(s['hip']): s for s in C if s['hip']}
targets = {'R Cas': '118188', 'R And': '1901', 'ρ Cas': '117863', 'V509 Cas (HR 8752)': '113561', 'δ Cep': '110991', 'γ Cas': '4427',
           'ζ Cep': '109492', 'WZ Cas': '54', 'SU Cas': '13367', 'RZ Cas': '13133', 'Mirach (β And)': '5447', 'κ Cas': '2599'}
out = {}
for name in ['wide', 'tele']:
    sol = json.load(open(f'{name}_final.json')); rgb, L = lum(name); H, W = L.shape
    S, Rc, Bc = bgsub(L, H, W), bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W)
    noise = 1.4826 * np.median(np.abs(S - np.median(S)))
    ver = [s for s in json.load(open(f'{name}_verify2.json'))['stars'] if s['verified'] and s['bv'] is not None and 3.5 < s['v'] < 9.5 and not s['blend']]
    vx = np.array([s['x'] for s in ver]); vy = np.array([s['y'] for s in ver])
    for t, hip in targets.items():
        s = byhip.get(hip)
        if not s: continue
        X, Y, cc = project(sol, np.array([s['ra26']]), np.array([s['dec26']]))
        xi_, eta_, _ = tan(sol['params'][0], sol['params'][1], np.array([s['ra26']]), np.array([s['dec26']]))
        if not (cc[0] > 0.3 and np.degrees(np.arctan(np.hypot(xi_[0], eta_[0]))) <= sol['rmax_deg'] and 30 < X[0] < W - 30 and 30 < Y[0] < H - 30): continue
        res = {}
        for rap in [4, 6, 9]:
            m = measure(S, Rc, Bc, noise, X[0], Y[0], rap)
            if not m: continue
            # local ensemble within 500 px, comps re-measured with the same aperture
            near = np.nonzero(np.hypot(vx - X[0], vy - Y[0]) < 600)[0]
            comps = []
            for j in near:
                q = measure(S, Rc, Bc, noise, ver[j]['x'], ver[j]['y'], rap)
                if q and q['flux'] > 0: comps.append((-2.5 * np.log10(q['flux']), ver[j]['bv'], ver[j]['v']))
            comps = np.array(comps)
            if len(comps) < 12: continue
            A = np.c_[np.ones(len(comps)), comps[:, 0], comps[:, 0] ** 2, comps[:, 1]]
            coef, *_ = np.linalg.lstsq(A, comps[:, 2], rcond=None); sc = np.std(comps[:, 2] - A @ coef)
            inst = -2.5 * np.log10(max(m['flux'], 1e-3)); bv = s['bv'] if s['bv'] is not None else 1.0
            vest = coef @ [1, inst, inst ** 2, bv]
            inrange = comps[:, 0].min() <= inst <= comps[:, 0].max()
            res[f'r{rap}'] = dict(V=round(float(vest), 2), scatter=round(float(sc), 2), n=len(comps), offset=round(m['offset'], 1), snr=round(m['snr']), in_comp_range=bool(inrange))
        out.setdefault(t, {})[name] = dict(cat_V=s['v'], bv=s['bv'], **res)
print(json.dumps(out, indent=1, ensure_ascii=False))
# delta Cep ephemeris (GCVS: Max JD 2436075.445, P 5.366249 d)
ph = ((JD - 2436075.445) / 5.366249) % 1
print('JD', round(JD, 4), ' delta Cep phase since maximum =', round(ph, 3))
json.dump(dict(jd=JD, delta_cep_phase=ph, results=out), open('varstars.json', 'w'), indent=1, ensure_ascii=False)
