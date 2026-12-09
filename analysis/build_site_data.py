"""Build what the site shows from the analysis outputs (run.sh site).
  ../public/assets/stars/<slug>.json  for each photograph: every star that passed every check, with its proof numbers,
                                      researched facts for some of them, and the summary behind the page's Checked section
  results.json                        every summary number from every check, committed so a reader can see them without running anything
Stars carry sky coordinates only (ICRS, moved by proper motion to the date of the photographs). The site places them with
its own plate solution (public/assets/solutions.js), like every other marker, and this script checks each one against the
star measured in the picture: a star the site's solution would place more than the label tolerance from it is left out.
usage: build_site_data.py
"""
import json, os, re, csv, numpy as np
from paths import *
from verify2 import GRK
from sky import SLUG, site_solution, site_to_picture
SUP = str.maketrans('0123456789', '⁰¹²³⁴⁵⁶⁷⁸⁹')
TOLERANCE = 0.00125                 # tools/label.js: a marker may sit this far from its star, as a fraction of the picture's width


def fix_desig(n):
    n = (n or '').replace('Ups-22 Cas', 'υ² Cas')
    m = re.match(r'^([A-Z][a-z]{1,2})-+(\d)\s+(\w+)$', n or '')
    return f'{GRK.get(m.group(1), m.group(1))}{m.group(2).translate(SUP)} {m.group(3)}' if m else n


W = OUT
NOW = 2026.94
os.makedirs(SITE_DATA, exist_ok=True)

SITE_SOL = {SLUG[n]: site_solution(n) for n in SLUG}
to_picture = site_to_picture


# ---------- catalogues ----------
hyg = {r['hip']: r for r in csv.DictReader(open(f'{CAT}/hyg.csv')) if r['hip']}

stars = {}
for n in ['wide', 'tele']:
    for s in json.load(open(f'{W}/{n}_verify2.json'))['stars']:
        if s['verified']:
            e = stars.setdefault(s['id'], dict(s, photos={}))
            e['photos'][n] = dict(cx=s['cx'], cy=s['cy'], off=s['offset'], snr=s['snr'])

# faint nearby stars below the verification limit, measured the same way (spotcheck.py). They are reported with the
# proper-motion checks, not shown as stars: they were checked for position and signal only.
spot = json.load(open(f'{W}/spotcheck.json'))
SPOT_HIP = {'Groombridge 34 A': '1475', 'HIP 4856 (M3.5 V)': '4856', 'Kruger 60': '110893'}

def dist_for(s):
    """Hipparcos 2007 (via HYG) for V<=4, where Gaia is unreliable; otherwise the AT-HYG choice (Gaia DR3 where available)."""
    h = hyg.get(str(s['hip'] or ''))
    if s['v'] <= 4 and h and h['dist'] and float(h['dist']) < 50000:
        return round(float(h['dist']) * 3.26156, 1), 'H'
    if s['dist_ly'] and s['dist_ly'] < 160000:
        return round(s['dist_ly'], 1), ('G' if s['dist_src'] == 'G_R3' else 'H' if s['dist_src'] == 'HIP' else 'O')
    return None, ''


def nice_name(s):
    h = hyg.get(str(s['hip'] or ''))
    if (s['designation'] or '').startswith(('HIP', 'HD', 'TYC')) and h and h['gl']:
        return re.sub(r'^Gl\s+', 'Gliese ', h['gl'].strip())
    return fix_desig(s['designation'])



# rows in the old order, which the researched-card code below indexes
rows = []
for k, s in sorted(stars.items(), key=lambda kv: kv[1]['v']):
    d, src = dist_for(s)
    rows.append([round(s['ra'], 4), round(s['dec'], 4), round(s['v'], 2), None if s['bv'] is None else round(float(s['bv']), 2), d, src,
                 s['proper'] or '', nice_name(s), (s['spect'] or '').strip(), str(s['hip'] or ''), s['photos'].get('wide', 0), s['photos'].get('tele', 0), s])
by_hip = {r[9]: r for r in rows if r[9]}
# ---------- featured (researched) cards ----------
COL = [('O', 'Blue'), ('B', 'Blue-white'), ('A', 'White'), ('F', 'Yellow-white'), ('G', 'Yellow'), ('K', 'Orange'), ('M', 'Red')]
merged = json.load(open(f'{W}/merged.json'))
# rotation periods NASA's TESS light curves confirm: the claimed period is the strongest signal there (tess_rotation.py)
tess = {str(t['hip']): t for t in json.load(open(f'{RESEARCH}/tess_rotation.json'))['stars'] if t.get('strongest_periods')}
tess_ok = {h: t['strongest_periods'][0] for h, t in tess.items() if abs(t['strongest_periods'][0] - t['claimed_days']) / t['claimed_days'] < 0.01}
# AT-HYG distances known to be wrong for these stars (bright, binary or supergiant Gaia solutions; see research caveats)
IGNORE_ATHYG = {'7918', '3504', '113726', '117863', '6242', '113561', '117447', '118243', '10064'}
# Gaia corrupted by binarity: Hipparcos only, error unknown
FORCE_UNCERTAIN = {'3504': (630, 780)}


def kind_of(sp):
    sp = (sp or '').split('(')[0].replace(' ', '')
    c = next((w for l, w in COL if sp.startswith(l)), None)
    if not c:
        return 'Star'
    m = re.match(r'^[OBAFGKM][0-9.]*[-+:−]?(Ia0|Iab|Ia|Ib|III|II|IV|V|I)?', sp)
    lc = m.group(1) if m else None
    word = {'Ia0': 'hypergiant', 'Ia': 'supergiant', 'Iab': 'supergiant', 'Ib': 'supergiant', 'I': 'supergiant', 'II': 'bright giant',
            'III': 'giant', 'IV': 'subgiant', 'V': 'dwarf star' if c in ('Yellow', 'Orange', 'Red') else 'main-sequence star'}.get(lc, 'star')
    if word == 'hypergiant' and c in ('White', 'Yellow-white', 'Yellow'):
        c = 'Yellow'                               # yellow hypergiants are a class: late A to early K
    return f'{c} {word}'


def fmt(x, nd=0):
    return f'{x:,.{nd}f}'


def year_text(y):
    return f'{-y:,} BC' if y < 0 else f'AD {y}' if y < 1000 else f'{y}'


def num(x, big):
    """Two significant figures below 1, one decimal below `big`, none above it."""
    return f'{x:.2g}' if x < 1 else fmt(x, 1 if x < big else 0)


featured = {}
for s in merged:
    hip = str(s.get('hip') or '')
    cat = by_hip.get(hip)
    if not cat:
        continue                                   # only stars measured in a photo
    d, derr = s.get('distance_ly'), s.get('distance_ly_err')
    lo, hi = s.get('distance_ly_low'), s.get('distance_ly_high')
    source_range = lo is not None and not derr     # the sources give a range, not an error: show it as one
    ad = None if hip in IGNORE_ATHYG else s.get('athyg_dist_ly')
    if d is None and cat[4]:
        d, derr, ad = cat[4], None, None
    if d is not None and derr and not (lo and hi):
        lo, hi = d - derr, d + derr
    if d is not None and ad is not None and abs(d - ad) / ad > 0.05:   # sources disagree: show the full spread
        lo, hi = min(lo or d, d, ad), max(hi or d, d, ad)
    if hip in FORCE_UNCERTAIN:
        lo, hi = FORCE_UNCERTAIN[hip]
    spread = (hi - lo) if (lo is not None and hi is not None) else None
    if d is None:
        dist_label, left = 'Distance not reliably known', ''
    else:
        rel = spread / d if spread is not None else 0
        yr = int(np.floor(NOW - d))                # calendar year in which the light left
        if spread is None:                         # catalogue distance only, no error available
            r = -2 if d > 2000 else (-1 if d > 200 else 0)
            dist_label = f'~{fmt(round(d, r))} light-years'
            left = f'Its light left around {year_text(int(round(yr, r)))}.'
        elif rel > 0.3 or source_range:
            r = -2 if d > 2000 else -1
            dist_label = f'~{fmt(round(d, r))} light-years (estimates {fmt(round(lo, r))}–{fmt(round(hi, r))})'
            left = f'Its light left around {year_text(int(round(yr, -2 if d > 2000 else -1)))}; the distance is uncertain.'
        else:
            half = spread / 2 if spread is not None else 0
            dd, yy = d, yr
            if half >= 100:                        # keep only meaningful digits
                q = 10 ** int(np.floor(np.log10(half)))
                if half / q < 2:                   # two figures when the error starts with 1
                    q //= 10
                half = round(half / q) * q; dd = round(d / q) * q; yy = int(round(yr / q) * q)
            dist_label = f'{fmt(dd, 0 if d >= 100 else 1)} light-years' + (f' (± {fmt(half, 0 if half >= 1 else 1)})' if half >= 0.95 else '')
            ev = s.get('earth_event'); m = re.search(r'\b(1[0-9]{3}|20[0-2][0-9])\b', ev or '')
            ev_ok = bool(ev) and half <= 10 and bool(m) and abs(int(m.group(1)) - yr) <= half + (0 if half < 1 else 0.5)
            ev = re.sub(r'\s*\([^()]*\b\d{4}\b[^()]*\)\s*$', '', ev or '').rstrip('.')
            if ': ' in ev:
                a_, b_ = ev.split(': ', 1); ev = f"{b_} ({'the' + a_[3:] if a_.startswith('The ') else a_})"
            first = ev.split(' ')[0]
            if first in ('The', 'Fragments', 'Astronomers', 'Construction', 'Carving'):
                ev = first.lower() + ev[len(first):]
            when = f'about {fmt(dd)} years ago (± {fmt(half)} years)' if half >= 100 and abs(yy) < 500 else f'in {year_text(yr)}' if half < 1 else (f'around {year_text(yr)}' if half < 2 else f'around {year_text(yy)} (± {fmt(half)} years)')
            left = f'Its light left {when}' + ((f', the year {ev}.' if half < 1 else f", {'about' if when.startswith('around') else 'around'} when {ev}.") if ev_ok else '.')
    facts = []
    T, Rr, L = s.get('teff_k'), s.get('radius_rsun'), s.get('luminosity_lsun')
    sb_ok = not (T and Rr and L) or 0.75 < (L / (Rr ** 2 * (T / 5772) ** 4)) < 1.33
    if Rr and sb_ok:
        facts.append(['Size', f'{num(Rr, 20)} × the Sun’s width'])
    if s.get('mass_msun'):
        facts.append(['Mass', f'{num(s["mass_msun"], 20)} × the Sun'])
    if T and sb_ok:
        facts.append(['Surface', f'{fmt(round(T, -1))} K (Sun 5,772 K)'])
    if L and sb_ok:
        facts.append(['Light output', f'{num(L, 10)} × the Sun'])
    P = s.get('rotation_period_days'); vs = s.get('vsini_kms')
    if P and vs and Rr and P > 1.15 * 50.6 * Rr / vs:   # equator would have to move slower than v sin i allows
        P = None
    if P:
        seen = tess_ok.get(str(hip)) if P == s.get('rotation_period_days') else None
        facts.append(['Spin', (f'once every {P * 24:.0f} hours' if P < 2 else f'once every {fmt(P, 2 if P < 10 else 0)} days')
                      + ((f' (TESS: {seen * 24:.1f} hours)' if P < 2 else f' (TESS: {fmt(seen, 2)} days)') if seen else '')])
    elif vs:
        facts.append(['Spin', f'at least {fmt(vs, 1 if vs < 10 else 0)} km/s at the equator (Sun 2 km/s)'])
    if s.get('age_myr') and s['age_myr'] >= 1:
        a = s['age_myr']
        facts.append(['Age', f'about {fmt(a / 1000, 1)} billion years' if a >= 1000 else f'about {fmt(a)} million years'])
    pl = str(s.get('planets') or '')
    if pl and not pl.lower().startswith(('none', 'no ')) and 'candidate' not in pl.lower()[:40]:
        facts.append(['Planets', re.split(r'[;(]', pl)[0].strip().rstrip('.:,')[:110]])
    srcs = []
    for v in (s.get('sources') or {}).values():
        for u in (v if isinstance(v, list) else [v]):
            u = str(u).split(' ')[0]
            if u.startswith('http') and u not in srcs:
                srcs.append(u)
    name = (s.get('proper') or cat[6] or s.get('designation') or cat[7]).split(' (')[0]
    featured[hip] = dict(name=fix_desig(name), kind=f"{fix_desig((s.get('designation') or cat[7]).split(' (')[0])} · {kind_of(s.get('spectral_type') or cat[8])}",
                         dist=d, distLabel=dist_label, left=left, fact=(s.get('fun_fact') or '').strip(), facts=facts, sources=srcs[:5])
print('researched cards:', len(featured))


# ---------- one file per photograph ----------
def sig3(x):
    return None if x is None else float(f'{x:.3g}') if x < 1000 else int(float(f'{x:.3g}'))


load = lambda f: json.load(open(f'{W}/{f}'))
pmt = load('pmtest.json')
results = dict(verify={n: load(f'{n}_verify2.json')['summary'] for n in SLUG}, decoy=load('decoy.json'), proper_motion=pmt, spotcheck=spot,
               variables=load('varstars.json'), blind_variables=load('blindvar.json'), minor_bodies=load('minorbodies.json'),
               galaxies=load('farthest.json'), galaxy_centring=load('galaxymap.json'), clusters_gaia=load('clusters.json'),
               unmatched_sources=load('discover.json'), small_bodies_jpl=json.load(open(os.path.join(RESEARCH, 'jpl_small_bodies.json'))),
               transients_gaia=json.load(open(os.path.join(RESEARCH, 'transients.json'))),
               facts_gaia=json.load(open(os.path.join(RESEARCH, 'gaia_facts.json')))['summary'],
               rotation_tess=json.load(open(os.path.join(RESEARCH, 'tess_rotation.json')))['stars'],
               site_solution={})
for n, slug in SLUG.items():
    sol = SITE_SOL[slug]; tol = TOLERANCE * sol['w']; col = 10 if n == 'wide' else 11
    kinds, out_rows, feats, gaps, dropped = [], [], {}, [], []
    for r in rows:
        ph, s = r[col], r[12]
        if not ph:
            continue
        x, y = to_picture(sol, s['ra'], s['dec'])
        # this pipeline puts a pixel's centre at its index; the site (like label.js) half a pixel further on
        gap = float(np.hypot(x - (ph['cx'] + 0.5), y - (ph['cy'] + 0.5)))
        if not (0 <= x <= sol['w'] and 0 <= y <= sol['h']) or gap > tol:
            dropped.append(dict(name=r[7], v=r[2], x=round(ph['cx']), y=round(ph['cy']), gap_px=round(gap, 1)))
            continue
        gaps.append(gap)
        k = kind_of(r[8])
        if k not in kinds: kinds.append(k)
        desig = fix_desig(s['designation'] or '')
        name = r[6] or r[7]
        if r[9] in featured: feats[len(out_rows)] = featured[r[9]]
        out_rows.append([round(s['ra'], 4), round(s['dec'], 4), r[2], r[3], sig3(r[4]), r[5], name, desig if desig != name else '', r[8],
                         kinds.index(k), round(ph['off'], 2), round(gap, 1), int(round(ph['snr']))])
    vs = results['verify'][n]; g = np.array(gaps); dec = results['decoy'][n]
    pm = [dict(name=fix_desig(p['name']), shift=p['shift'], d2026=p['d2026'], d2000=p['d2000']) for p in pmt[n]['stars']]
    pm_n, pm_closer = pmt[n]['summary']['n'], pmt[n]['summary']['closer_to_2026']
    for lab, meas in spot.items():
        for m in meas:
            if m['image'] == n and lab in SPOT_HIP and lab.split(' (')[0] not in [p['name'] for p in pm] and m['offset_2026'] <= 2 and m['snr'] >= 8:
                pm.append(dict(name=lab.split(' (')[0], shift=m.get('pm_shift_px'), d2026=m['offset_2026'], d2000=m.get('offset_2000')))
    deg_px = float(np.sqrt(abs(np.linalg.det(np.array(sol['cd'])))))
    summary = dict(measured=vs['n_measured'], passed=len(out_rows) + len(dropped), shown=len(out_rows), left_out=len(dropped), anchors=vs['anchors'],
                   held_out_median_px=vs['cv_median_px'], held_out_p95_px=vs['cv_p95_px'],
                   held_out_median_arcsec=round(vs['cv_median_px'] * deg_px * 3600, 1), arcsec_per_px=round(deg_px * 3600, 1),
                   decoys=dec['decoys'], decoy_pass_rate=dec['rate'], decoys_passed=dec['false_verified'], decoys_passed_near_star=dec['near_star_passed'],
                   decoys_far=dec['far_from_stars'], decoys_far_passed=dec['far_from_stars_passed'], site_solution_median_px=round(float(np.median(g)), 2),
                   site_solution_p95_px=round(float(np.percentile(g, 95)), 2), tolerance_px=round(tol, 1),
                   researched=len(feats), moving=pm_n, moving_closer_to_2026=pm_closer, proper_motion=pm)
    results['site_solution'][n] = dict(summary, dropped=dropped)
    doc = dict(about='Every star in this photograph that passed every check. Written by analysis/build_site_data.py; do not edit by hand.',
               summary=summary, kinds=kinds,
               cols=['ra', 'dec', 'v', 'bv', 'dist_ly', 'dist_src', 'name', 'designation', 'spectral_type', 'kind', 'offset_px', 'site_px', 'snr'],
               rows=out_rows, researched=feats)
    json.dump(doc, open(os.path.join(SITE_DATA, f'{slug}.json'), 'w'), separators=(',', ':'), ensure_ascii=False)
    print(f'{slug}: {len(out_rows)} stars shown, {len(dropped)} left out (site solution more than {tol:.0f} px from the measured star); '
          f'site solution vs measured star: median {np.median(g):.2f} px, 95% within {np.percentile(g, 95):.2f} px; {len(feats)} researched')
json.dump(results, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, ensure_ascii=False)


# ---------- the numbers in each photograph page's Checked section ----------
def shown(key, value):
    """As tests/stars.spec.js expects them: rates as percentages, whole numbers with commas, the rest as they are."""
    if key.endswith('_rate'): return f'{value * 100:.2f}%'
    if isinstance(value, int): return f'{value:,}'
    return f'{value:g}'


for n, slug in SLUG.items():
    page = os.path.join(REPO, 'public', slug, 'index.html'); html = open(page).read(); summ = results['site_solution'][n]

    def fill(m):
        key = m.group(2); kind, _, rest = key.partition(':')
        if kind == 'pm':
            name, field = rest.rsplit(':', 1); value = next(p[field] for p in summ['proper_motion'] if p['name'] == name)
        else:
            value = summ[key]
        return f'{m.group(1)}{shown(key, value)}{m.group(3)}'
    new = re.sub(r'(<(?:b|span) data-summary="([^"]+)">)[^<]*(</(?:b|span)>)', fill, html)
    if new != html:
        open(page, 'w').write(new); print('updated the numbers in', os.path.relpath(page, REPO))
