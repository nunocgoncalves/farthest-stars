"""Transient search: every compact source in either photo that no catalogued star explains, checked against Gaia DR3.
discover.py looks to V 10 against AT-HYG (Tycho-2). This goes to each photo's detection limit and checks every leftover
source against Gaia DR3 (1.8 billion stars, complete far below these photos' limit), read from STScI's public copy on
Amazon S3 in HATS format. A source Gaia also lacks would be a supernova, nova, comet or artefact, so each is then measured
in the other photo and in the first processing of the same frames. Needs the network and `pip install lsdb s3fs`."""
import json, os, gzip, numpy as np, pandas as pd, lsdb
from PIL import Image
import discover as D
from paths import *
from sky import lum
from verify2 import bgsub
from blindvar import centroid, phot

GAIA = 's3://stpubdata/gaia/gaia_dr3/public/hats/gaia'
COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag', 'bp_rp', 'phot_variable_flag']
VMAX = {'tele': 12.0, 'wide': 11.0}           # about where each photo still recovers most catalogued stars (discover.json limits)
ARCSEC_PX = {'tele': 16.2, 'wide': 50.7}
V1 = {'wide': 'wide-v1.jpg', 'tele': 'tele-v1.jpg'}   # first processing of the same frames (run.sh check takes it from git history)
GCVS = {}                                       # Stellarium's copy of the GCVS 5.1, keyed by Gaia DR3 source_id (or Hipparcos number)
for line in gzip.open(f'{CAT}/gcvs.cat', 'rt'):
    f = line.rstrip('\n').split('\t')
    if not line.startswith('#') and len(f) > 9: GCVS[f[0]] = dict(name=f[1], type=f[2], range=f'{f[3]}-{f[5]}', band=f[7], period_days=f[9] or None)


def first_version(name, cand):
    """Brightness at the candidate in the first processing, relative to the current one, from nearby verified stars."""
    if not os.path.exists(V1[name]): return None
    st = [s for s in json.load(open(f'{name}_verify2.json'))['stars'] if s['verified'] and 7 < s['v'] < 10]
    near = sorted(st, key=lambda s: np.hypot(s['cx'] - cand['x'], s['cy'] - cand['y']))[:12]
    a1 = np.asarray(Image.open(V1[name]).convert('RGB')).astype(float).sum(2)
    a0 = np.asarray(Image.open(f'{IMG}/{name}.jpg').convert('RGB')).astype(float).sum(2)
    c1 = [centroid(a1, s['cx'], s['cy']) for s in near]
    dx = float(np.median([p[0] - s['cx'] for p, s in zip(c1, near)])); dy = float(np.median([p[1] - s['cy'] for p, s in zip(c1, near)]))
    zp0 = np.median([s['v'] + 2.5 * np.log10(max(phot(a0, s['cx'], s['cy'], 3), 1e-9)) for s in near])
    zp1 = np.median([s['v'] + 2.5 * np.log10(max(phot(a1, p[0], p[1], 3), 1e-9)) for s, p in zip(near, c1)])
    p1 = centroid(a1, cand['x'] + dx, cand['y'] + dy); f0 = phot(a0, cand['x'], cand['y'], 3); f1 = phot(a1, p1[0], p1[1], 3)
    return dict(shift=[round(dx, 2), round(dy, 2)], recentred_px=round(float(np.hypot(p1[0] - cand['x'] - dx, p1[1] - cand['y'] - dy)), 2),
                v_current=round(float(zp0 - 2.5 * np.log10(f0)), 2) if f0 > 0 else None, v_first=round(float(zp1 - 2.5 * np.log10(f1)), 2) if f1 > 0 else None)


if __name__ == '__main__':
    D.OTHER, D.OTHER_S, D.LIMITS = {}, {}, {}
    for n in ['wide', 'tele']:
        rgb, L = lum(n); H, W = L.shape; D.OTHER[n] = (rgb, L)
        S = bgsub(L, H, W); D.OTHER_S[n] = (S, bgsub(rgb[..., 0], H, W), bgsub(rgb[..., 2], H, W), 1.4826 * np.median(np.abs(S - np.median(S))))
    gaia = lsdb.open_catalog(GAIA, columns=COLS, storage_options={'anon': True})
    res = dict(source='Gaia DR3 gaia_source, HATS copy at s3://stpubdata/gaia/gaia_dr3/public/hats (STScI)', limits_v=VMAX)
    for name, other in [('tele', 'wide'), ('wide', 'tele')]:
        cache = f'transient_candidates_{name}.json'          # finding the sources is the slow part
        if os.path.exists(cache): cand = json.load(open(cache))
        else: cand = D.run(name, other, vmax=VMAX[name], snr_min=10); json.dump(cand, open(cache, 'w'), default=float)
        uniq = []                                        # two detections can re-centre onto the same peak
        for c in cand:
            if all(np.hypot(c['x'] - u['x'], c['y'] - u['y']) > 1 for u in uniq): uniq.append(c)
        cand = uniq
        rad = 2 * ARCSEC_PX[name]
        df = pd.DataFrame([dict(i=i, ra=c['ra'], dec=c['dec']) for i, c in enumerate(cand)])
        m = lsdb.from_dataframe(df, ra_column='ra', dec_column='dec').crossmatch(gaia, radius_arcsec=rad, n_neighbors=50, suffixes=('', '_g'), suffix_method='all_columns').compute()
        for c in cand: c['gaia'] = []
        for _, r in m.iterrows():
            c = cand[int(r['i'])]
            if not pd.isna(r['phot_g_mean_mag_g']) and r['phot_g_mean_mag_g'] <= c['v_est'] + 2.5:     # bright enough to be what the photo shows
                c['gaia'].append(dict(source_id=int(r['source_id_g']), g=round(float(r['phot_g_mean_mag_g']), 2), bp_rp=None if pd.isna(r['bp_rp_g']) else round(float(r['bp_rp_g']), 2),
                                      sep_px=round(float(r['_dist_arcsec']) / ARCSEC_PX[name], 2), variable=r['phot_variable_flag_g'] == 'VARIABLE',
                                      gcvs=GCVS.get(str(int(r['source_id_g'])))))
        for c in cand:                                   # the cross-match can miss a star near a partition edge: cone-search what is left
            if c['gaia']: continue
            g = gaia.cone_search(c['ra'], c['dec'], rad).compute()
            for _, r in g.iterrows():
                if not pd.isna(r['phot_g_mean_mag']) and r['phot_g_mean_mag'] <= c['v_est'] + 2.5:
                    sep = np.degrees(np.arccos(np.clip(np.sin(np.radians(c['dec'])) * np.sin(np.radians(r['dec'])) + np.cos(np.radians(c['dec'])) * np.cos(np.radians(r['dec'])) * np.cos(np.radians(r['ra'] - c['ra'])), -1, 1))) * 3600
                    c['gaia'].append(dict(source_id=int(r['source_id']), g=round(float(r['phot_g_mean_mag']), 2), bp_rp=None if pd.isna(r['bp_rp']) else round(float(r['bp_rp']), 2),
                                          sep_px=round(float(sep) / ARCSEC_PX[name], 2), variable=r['phot_variable_flag'] == 'VARIABLE', gcvs=GCVS.get(str(int(r['source_id'])))))
        for c in cand:
            c['gaia'].sort(key=lambda g: g['g'])
            if not c['gaia']: c['first_version'] = first_version(name, c)
        un = [c for c in cand if not c['gaia']]
        res[name] = dict(searched_to_v=VMAX[name], candidates=len(cand), explained_by_gaia=len(cand) - len(un),
                         named_variables=[dict(ra=c['ra'], dec=c['dec'], v_est=c['v_est'], gaia=g) for c in cand for g in c['gaia'][:1] if g['gcvs']],
                         bright_unlisted=[dict(ra=c['ra'], dec=c['dec'], v_est=c['v_est'], gaia=c['gaia'][:2]) for c in cand if c['gaia'] and c['v_est'] <= 10],
                         gaia_variables=[dict(ra=c['ra'], dec=c['dec'], v_est=c['v_est'], gaia=c['gaia'][0]) for c in cand if c['gaia'] and c['gaia'][0]['variable']],
                         unexplained=un)
        print(f'{name}: {len(cand)} compact sources with no catalogued star within 4 px (V_est <= {VMAX[name]}, snr >= 10); Gaia DR3 explains {len(cand) - len(un)}; {len(un)} left')
        for c in un: print('   ', {k: c[k] for k in ('x', 'y', 'ra', 'dec', 'v_est', 'snr', 'conc', 'col', 'ngc', 'other', 'first_version')})
    json.dump(res, open(f'{RESEARCH}/transients.json', 'w'), indent=1, default=str)
