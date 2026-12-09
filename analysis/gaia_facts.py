"""Tests the researched temperatures and rotation speeds against Gaia DR3, which measured them independently:
teff_gspphot from Gaia's low-resolution spectra, and vbroad, the line broadening in its RVS spectra, which for a star
spinning faster than about 10 km/s is close to v sin i. Each researched star is found in Gaia by the source_id AT-HYG
gives it. Reads STScI's public HATS copy of Gaia DR3 on Amazon S3. Needs the network and `pip install lsdb s3fs`."""
import json, pickle, numpy as np, pandas as pd, lsdb
from paths import *

GAIA = 's3://stpubdata/gaia/gaia_dr3/public/hats/gaia'
COLS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag', 'teff_gspphot', 'teff_gspphot_lower', 'teff_gspphot_upper', 'vbroad', 'vbroad_error', 'grvs_mag', 'radial_velocity']
cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb')); cols = cat['cols']
byhip = {str(d['hip']): d for d in (dict(zip(cols, r)) for r in cat['rows']) if d['hip']}
stars = [s for g in ['nearest', 'near', 'middle', 'farthest'] for s in json.load(open(f'{RESEARCH}/out_{g}.json'))]
rows = []
for s in stars:
    a = byhip.get(str(s.get('hip') or ''))
    if a and a.get('gaia'): rows.append(dict(hip=str(s['hip']), name=s.get('designation'), gaia=int(a['gaia']), ra=float(a['ra']), dec=float(a['dec']),
                                           teff=s.get('teff_k'), vsini=s.get('vsini_kms')))

# AT-HYG positions are for epoch 2000 and Gaia's for 2016: search 90" around each star and keep only its own source_id
m = lsdb.from_dataframe(pd.DataFrame(rows), ra_column='ra', dec_column='dec').crossmatch(
    lsdb.open_catalog(GAIA, columns=COLS, storage_options={'anon': True}), radius_arcsec=90, n_neighbors=200, suffixes=('', '_g'), suffix_method='all_columns').compute()
m = m[m['gaia'] == m['source_id_g']]
ok = lambda x: x is not None and not pd.isna(x) and x != 0
missed = [r for r in rows if r['gaia'] not in set(m['gaia'])]
if missed:
    gaia = lsdb.open_catalog(GAIA, columns=COLS, storage_options={'anon': True})
    extra = []
    for r in missed:
        c = gaia.cone_search(r['ra'], r['dec'], 90).compute(); c = c[c['source_id'] == r['gaia']]
        if len(c): extra.append({**r, **{k + '_g': v for k, v in c.iloc[0].items()}})
    if extra: m = pd.concat([m, pd.DataFrame(extra)], ignore_index=True)
out, teff, vb = [], [], []
for _, r in m.iterrows():
    e = dict(hip=r['hip'], name=r['name'], gaia=int(r['gaia']), g=round(float(r['phot_g_mean_mag_g']), 2))
    if ok(r['teff']) and ok(r['teff_gspphot_g']):
        e.update(teff_researched=r['teff'], teff_gaia=round(float(r['teff_gspphot_g'])), teff_ratio=round(float(r['teff_gspphot_g']) / r['teff'], 3)); teff.append(e['teff_ratio'])
    if ok(r['vsini']) and ok(r['vbroad_g']):
        e.update(vsini_researched=r['vsini'], vbroad_gaia=round(float(r['vbroad_g']), 1), vbroad_err=round(float(r['vbroad_error_g']), 1)); vb.append((r['vsini'], float(r['vbroad_g']), float(r['vbroad_error_g'])))
    out.append(e)
teff = np.array(teff); vb = np.array(vb)
summary = dict(researched=len(stars), with_gaia_id=len(rows), found=len(out),
               teff_pairs=len(teff), teff_median_ratio=round(float(np.median(teff)), 3) if len(teff) else None,
               teff_within_10pct=int((abs(teff - 1) <= 0.10).sum()), teff_outliers=[e for e in out if 'teff_ratio' in e and abs(e['teff_ratio'] - 1) > 0.10],
               vsini_pairs=len(vb), vsini_spearman=round(float(pd.Series(vb[:, 0]).corr(pd.Series(vb[:, 1]), method='spearman')), 2) if len(vb) > 2 else None,
               vsini_outliers=[e for e in out if 'vbroad_gaia' in e and abs(e['vbroad_gaia'] - e['vsini_researched']) > max(10, 3 * e['vbroad_err'], 0.3 * e['vsini_researched'])])
json.dump(dict(source='Gaia DR3 gaia_source (teff_gspphot, vbroad), HATS copy at s3://stpubdata/gaia/gaia_dr3/public/hats (STScI)', summary=summary, stars=out),
          open(f'{RESEARCH}/gaia_facts.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))
