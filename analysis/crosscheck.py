"""Independent checks on the research agents' numbers.
1. parallax -> distance arithmetic
2. agent distance vs AT-HYG v3.2 distance (Gaia DR3 where dist_src=G_R3, else Hipparcos 2007)
3. Stefan-Boltzmann: L = R^2 (T/5772)^4
4. rotation: P_rot <= 2 pi R / (v sin i)  ->  P[d] <= 50.6 R[Rsun] / vsini[km/s]
5. light_left_year = round(2026.9 - d)
"""
import json, pickle, numpy as np
from paths import *
R = RESEARCH + '/'
cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb')); cols = cat['cols']
byhip = {}
for r in cat['rows']:
    d = dict(zip(cols, r))
    if d['hip']: byhip[str(d['hip'])] = d
rep = []
allstars = []
for g in ['nearest', 'near', 'middle', 'farthest']:
    for s in json.load(open(R + f'out_{g}.json')):
        s['group'] = g; allstars.append(s)
        flags = []
        hip = str(s.get('hip') or '')
        a = byhip.get(hip)
        d = s.get('distance_ly'); plx = s.get('parallax_mas')
        if plx and d and s.get('distance_method', '').startswith('parallax'):
            dd = 3261.56 / plx
            if abs(dd - d) / d > 0.01: flags.append(f'parallax {plx} mas -> {dd:.1f} ly but distance_ly={d}')
        if a and d:
            ad = float(a['dist']) * 3.26156 if a['dist'] else None
            if ad and ad < 50000:
                rel = (d - ad) / ad
                s['athyg_dist_ly'] = round(ad, 1); s['athyg_dist_src'] = a['dist_src']
                if abs(rel) > 0.05: flags.append(f'distance {d} ly vs AT-HYG {ad:.0f} ly ({a["dist_src"]}) differ {rel*100:+.0f}%')
        T, Rr, L = s.get('teff_k'), s.get('radius_rsun'), s.get('luminosity_lsun')
        if T and Rr and L:
            Lsb = Rr ** 2 * (T / 5772) ** 4
            s['sb_ratio'] = round(L / Lsb, 2)
            if not 0.75 < L / Lsb < 1.33: flags.append(f'Stefan-Boltzmann: L={L} vs R²T⁴={Lsb:.3g} (ratio {L/Lsb:.2f})')
        P, vs = s.get('rotation_period_days'), s.get('vsini_kms')
        if P and vs and Rr:
            pmax = 50.6 * Rr / vs
            if P > pmax * 1.15: flags.append(f'rotation P={P} d > 2πR/vsini={pmax:.2f} d')
        if d and s.get('light_left_year') is not None:
            if abs(round(2026.9 - d) - s['light_left_year']) > 1: flags.append(f'light_left_year {s["light_left_year"]} vs {round(2026.9 - d)}')
        rep.append((g, s.get('designation'), s.get('proper'), d, s.get('athyg_dist_ly'), s.get('athyg_dist_src'), flags))
for g, dz, p, d, ad, src, fl in rep:
    if fl: print(f'{g:8s} {dz:12s} {p or "":10s} d={d} athyg={ad} ({src})\n      ' + '\n      '.join(fl))
print('\nchecked', len(rep), 'stars;', sum(1 for r in rep if r[-1]), 'with flags')
json.dump(allstars, open('merged.json', 'w'), indent=1)
