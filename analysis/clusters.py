"""Independent cluster distances from Gaia DR3 parallaxes of Tycho-2 stars (AT-HYG v3.2):
parallax excess inside the cluster radius over a background annulus; zero-point corrected (+0.017 mas, Lindegren+2021 global)."""
import pickle, numpy as np, json
from paths import *
cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb')); cols = cat['cols']
I = {c: i for i, c in enumerate(cols)}
rows = [r for r in cat['rows'] if r[I['dist_src']] == 'G_R3' and r[I['dist']] not in ('', None)]
ra = np.array([r[I['ra']] for r in rows]); de = np.array([r[I['dec']] for r in rows]); plx = 1000 / np.array([float(r[I['dist']]) for r in rows]) + 0.017
CL = {'M52 (NGC 7654)': (351.20, 61.59, 6), 'NGC 663': (26.58, 61.23, 8), 'NGC 869 (h Per)': (34.75, 57.13, 7), 'NGC 884 (χ Per)': (35.58, 57.15, 7),
      'NGC 7789': (359.33, 56.72, 9), 'NGC 457': (19.73, 58.29, 6), 'IC 1590 (in NGC 281)': (13.19, 56.63, 3), 'M103 (NGC 581)': (23.34, 60.66, 4),
      'NGC 654': (25.98, 61.88, 3), 'NGC 659': (26.10, 60.67, 3), 'Stock 2': (33.8, 59.5, 30), 'NGC 7790': (359.61, 61.21, 3), 'M34 (NGC 1039)': (40.53, 42.76, 18), 'NGC 752': (29.42, 37.79, 30)}
out = {}
for n, (r0, d0, rad) in CL.items():
    sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(de)) * np.sin(np.radians(d0)) + np.cos(np.radians(de)) * np.cos(np.radians(d0)) * np.cos(np.radians(ra - r0)), -1, 1))) * 60
    inn = sep < rad; bg = (sep > 3 * rad) & (sep < 6 * rad)
    bins = np.arange(0.0, 3.0, 0.03 if rad < 20 else 0.05)
    hi, _ = np.histogram(plx[inn], bins); hb, _ = np.histogram(plx[bg], bins)
    area = rad ** 2 / ((6 * rad) ** 2 - (3 * rad) ** 2); ex = hi - hb * area
    from scipy.ndimage import gaussian_filter1d
    exs = gaussian_filter1d(ex, 1.0); k = np.argmax(exs); pk = (bins[k] + bins[k + 1]) / 2
    sel = inn & (np.abs(plx - pk) < 0.08 if rad < 20 else np.abs(plx - pk) < 0.12)
    p_med = np.median(plx[sel]); n_ex = ex[max(0, k - 2):k + 3].sum()
    d_ly = 3261.56 / p_med
    out[n] = dict(parallax_mas=round(float(p_med), 3), distance_ly=round(float(d_ly), -1), n_in=int(inn.sum()), excess_stars_near_peak=round(float(n_ex), 1))
    print(f'{n:22s} plx {p_med:.3f} mas -> {d_ly:7.0f} ly   (stars in r<{rad}\': {inn.sum()}, excess near peak {n_ex:.1f})')
json.dump(out, open('clusters.json', 'w'), indent=1)
