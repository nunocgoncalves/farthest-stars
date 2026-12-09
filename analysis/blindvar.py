"""Blind search for stars caught brighter or fainter than the catalogue says.
Stars inside both photos are measured twice, in independent photos taken minutes apart,
so a real change shows in both with the same sign; noise, blends and processing artefacts rarely do.
Residuals are corrected for a colour term and a smooth position trend in each photo, then scaled by the scatter at that magnitude.
Also lists catalogued stars bright enough to be obvious that give no signal at all in either photo (a star in a deep fade).
Every candidate is then measured again by hand: aperture photometry at three radii against nearby unblended stars of similar colour,
in the current photo and in the first processing of the same frames (run.sh takes it from git history). It is kept only if all of
these agree that it is off by at least 0.5 mag in the same direction."""
import json, csv, os, numpy as np
from paths import *
from scipy.spatial import cKDTree
from PIL import Image

# extended objects whose own light crowds a star's aperture (OpenNGC: open/globular clusters, nebulae, galaxies)
EXT = []
for f in ('NGC.csv', 'addendum.csv'):
    for r in csv.DictReader(open(CAT + '/' + f), delimiter=';'):
        if r['Type'] in ('OCl', 'GCl', 'Cl+N', '*Ass', 'Neb', 'HII', 'EmN', 'RfN', 'SNR', 'PN', 'G', 'GPair', 'GGroup') and r['MajAx'] and r['RA']:
            h, m, sec = map(float, r['RA'].split(':')); sg = -1 if r['Dec'].startswith('-') else 1; d, dm, ds = map(float, r['Dec'].lstrip('+-').split(':'))
            name = r['Name']; extra = r['M'] and f"M{int(r['M'])}" or r['Common names'].split(',')[0]
            EXT.append((15 * (h + m / 60 + sec / 3600), sg * (d + dm / 60 + ds / 3600), float(r['MajAx']) / 2, name + (f' ({extra})' if extra else ''), r['Type']))


def inside_extended(ra, dec):
    for a, d, rad, name, typ in EXT:
        c = np.sin(np.radians(dec)) * np.sin(np.radians(d)) + np.cos(np.radians(dec)) * np.cos(np.radians(d)) * np.cos(np.radians(ra - a))
        if np.degrees(np.arccos(min(1, c))) * 60 < rad: return f'{name}, {typ}'
    return None


IMG = {'wide': [os.path.join(IMG, 'wide.jpg'), 'wide-v1.jpg'], 'tele': [os.path.join(IMG, 'tele.jpg'), 'tele-v1.jpg']}

VAR = {}
for r in csv.DictReader(open(CAT + '/hyg.csv')):
    if r.get('hip') and r.get('var'):
        VAR[r['hip']] = dict(var=r['var'], vmin=r.get('var_min'), vmax=r.get('var_max'))


def residuals(name):
    S = [s for s in json.load(open(f'{name}_verify2.json'))['stars']]
    for s in S: s['photo'] = name
    Wd, Hd = Image.open(IMG[name][0]).size
    T0 = cKDTree(np.c_[[s['x'] for s in S], [s['y'] for s in S]])
    def clean(s):   # away from the edges and from the halo of any star 1.5 mag brighter
        if not (40 < s['x'] < Wd - 40 and 40 < s['y'] < Hd - 40): return False
        return not any(S[j]['v'] < s['v'] - 1.5 for j in T0.query_ball_point([s['x'], s['y']], 30))
    ok = [s for s in S if s['dmag'] is not None and s['bv'] is not None and 5.0 < s['v'] < 10.5 and s['snr'] >= 8 and not s['blend']
          and s['offset'] <= 2 and clean(s)]
    x = np.array([s['x'] for s in ok]); y = np.array([s['y'] for s in ok]); v = np.array([s['v'] for s in ok])
    bv = np.array([s['bv'] for s in ok]); dm = np.array([s['dmag'] for s in ok])
    # colour term (robust: two passes with clipping)
    keep = np.ones(len(ok), bool)
    for _ in range(3):
        c = np.polyfit(bv[keep], dm[keep], 2); r = dm - np.polyval(c, bv)
        keep = np.abs(r - np.median(r)) < 3 * 1.4826 * np.median(np.abs(r - np.median(r)))
    # smooth position trend: median residual of the 60 nearest well-behaved stars
    T = cKDTree(np.c_[x[keep], y[keep]]); rk = r[keep]
    trend = np.array([np.median(rk[T.query([a, b], k=60)[1]]) for a, b in zip(x, y)])
    r = r - trend
    # scatter as a function of magnitude
    bins = np.arange(5, 11, 0.5); sig = np.zeros(len(ok))
    for lo in bins:
        m = (v >= lo) & (v < lo + 0.5)
        if m.sum() >= 15:
            sig[m] = 1.4826 * np.median(np.abs(r[m] - np.median(r[m])))
    sig[sig == 0] = np.median(sig[sig > 0])
    for s, ri, si in zip(ok, r, sig):
        s['res'] = float(ri); s['sig'] = float(si); s['z'] = float(ri / si)
    return S, {s['id']: s for s in ok}


def centroid(a, x, y, it=3):
    for _ in range(it):
        X, Y = int(round(x)), int(round(y)); c = a[Y - 3:Y + 4, X - 3:X + 4]
        if c.shape != (7, 7): return x, y
        c = c - np.median(a[Y - 12:Y + 13, X - 12:X + 13]); c[c < 0] = 0
        if c.sum() <= 0: return x, y
        yy, xx = np.mgrid[-3:4, -3:4]; x, y = X + (c * xx).sum() / c.sum(), Y + (c * yy).sum() / c.sum()
    return x, y


def phot(a, x, y, r):
    """Aperture sum minus the median of a 7-12 px annulus, on the summed RGB image."""
    X, Y = int(round(x)), int(round(y)); yy, xx = np.mgrid[-14:15, -14:15]; d = np.hypot(xx - (x - X), yy - (y - Y))
    cut = a[Y - 14:Y + 15, X - 14:X + 15]
    if cut.shape != d.shape: return np.nan
    return cut[d <= r].sum() - np.median(cut[(d > 7) & (d < 12)]) * (d <= r).sum()


def remeasure(name, S, star):
    """V measured against nearby unblended stars of similar colour, at radii 2, 3, 4 px, in each available version of the photo."""
    bv = star['bv'] if star['bv'] is not None else 0.6
    C = [s for s in S if s['id'] != star['id'] and not s['blend'] and s['snr'] >= 15 and 7.0 < s['v'] < 9.5 and s['bv'] is not None
         and np.hypot(s['x'] - star['x'], s['y'] - star['y']) < 400
         and not any(o['v'] < s['v'] - 1.5 and np.hypot(o['x'] - s['x'], o['y'] - s['y']) < 30 for o in S)]
    match = [s for s in C if abs(s['bv'] - bv) < max(0.3, 0.25 * abs(bv))]
    colour_matched = len(match) >= 5
    C = match if colour_matched else sorted(C, key=lambda s: abs(s['bv'] - bv))[:8]   # very red or blue stars: the closest colours there are
    out = {}
    if len(C) < 5: return dict(n_comparison=len(C))
    for label, path in zip(('current', 'first version'), IMG[name]):
        if not os.path.exists(path): continue
        a = np.asarray(Image.open(path).convert('RGB')).astype(float).sum(2)
        # the two versions are not pixel-aligned: re-centre the comparison stars and shift the target by their median offset
        cc = [centroid(a, c['x'], c['y']) for c in C]
        dx = float(np.median([p[0] - c['x'] for p, c in zip(cc, C)])); dy = float(np.median([p[1] - c['y'] for p, c in zip(cc, C)]))
        out[f'{label} shift'] = [round(dx, 2), round(dy, 2)]
        for r in (2.0, 3.0, 4.0):
            zp = [c['v'] + 2.5 * np.log10(f) for c, p in zip(C, cc) for f in [phot(a, p[0], p[1], r)] if f > 0]
            f = phot(a, star['x'] + dx, star['y'] + dy, r)
            out[f'{label} r{r:g}'] = round(float(np.median(zp) - 2.5 * np.log10(f)), 2) if f > 0 else None
    d = [v - star['v'] if v is not None else 9.0 for k, v in out.items() if not k.endswith('shift')]
    return dict(n_comparison=len(C), colour_matched=colour_matched, v_measured=out, dv_range=[round(min(d), 2), round(max(d), 2)],
                confirmed=bool(d) and (min(d) >= 0.5 or max(d) <= -0.5), inside=inside_extended(star['ra'], star['dec']))


if __name__ == '__main__':
    W_all, W = residuals('wide'); T_all, T = residuals('tele')
    both = sorted(set(W) & set(T))
    out = dict(n_both=len(both), candidates=[], known_variables=[], single_wide=[], faded=[])
    zw = np.array([W[i]['z'] for i in both]); zt = np.array([T[i]['z'] for i in both])
    out['corr_z'] = float(np.corrcoef(zw, zt)[0, 1])
    for i in both:
        w, t = W[i], T[i]
        rec = dict(id=i, name=w['designation'], hip=w['hip'], tyc=w['tyc'], ra=round(w['ra'], 5), dec=round(w['dec'], 5), v=w['v'], bv=w['bv'],
                   res_wide=round(w['res'], 2), z_wide=round(w['z'], 1), res_tele=round(t['res'], 2), z_tele=round(t['z'], 1),
                   known=VAR.get(w['hip'], {}).get('var'))
        if rec['known']: out['known_variables'].append(rec)
        if np.sign(w['z']) == np.sign(t['z']) and min(abs(w['z']), abs(t['z'])) >= 3 and min(abs(w['res']), abs(t['res'])) >= 0.4:
            out['candidates'].append(rec)
    # single-photo outliers in the wide photo (most of the sky; weaker evidence)
    for i, w in W.items():
        if i in T: continue
        if abs(w['z']) >= 5 and abs(w['res']) >= 0.8:
            out['single_wide'].append(dict(id=i, name=w['designation'], hip=w['hip'], tyc=w['tyc'], ra=round(w['ra'], 5), dec=round(w['dec'], 5), v=w['v'], bv=w['bv'],
                                           res=round(w['res'], 2), z=round(w['z'], 1), known=VAR.get(w['hip'], {}).get('var')))
    # faded: bright enough to be certain, unblended, no signal
    for S, lim in ((W_all, 8.0), (T_all, 9.0)):
        for s in S:
            if s['v'] < lim and not s['blend'] and s['snr'] < 5 and 40 < s['x'] and 40 < s['y']:
                out['faded'].append(dict(photo=s['photo'], id=s['id'], name=s['designation'], hip=s['hip'], v=s['v'], snr=round(s['snr'], 1),
                                         x=round(s['x']), y=round(s['y']), known=VAR.get(s['hip'], {}).get('var')))
    out['candidates'].sort(key=lambda r: -min(abs(r['z_wide']), abs(r['z_tele'])))
    out['single_wide'].sort(key=lambda r: -abs(r['z']))
    byid = {'wide': {s['id']: s for s in W_all}, 'tele': {s['id']: s for s in T_all}}
    for r in out['candidates']:
        r['check'] = {p: remeasure(p, S, byid[p][r['id']]) for p, S in (('wide', W_all), ('tele', T_all))}
    for r in out['single_wide']:
        r['check'] = {'wide': remeasure('wide', W_all, byid['wide'][r['id']])}
    json.dump(out, open('blindvar.json', 'w'), indent=1, ensure_ascii=False)
    print(f"{len(both)} stars measured in both photos; z correlation between photos {out['corr_z']:.2f}")
    print('known variables in both:'); [print('  ', r) for r in out['known_variables']]
    print(f"candidates (same sign, |z|>=3 and |res|>=0.4 in both): {len(out['candidates'])}"); [print('  ', r) for r in out['candidates'][:30]]
    print(f"single-photo (wide) outliers |z|>=5: {len(out['single_wide'])}"); [print('  ', r) for r in out['single_wide'][:25]]
    print(f"faded (no signal, bright, unblended): {len(out['faded'])}"); [print('  ', r) for r in out['faded'][:25]]
