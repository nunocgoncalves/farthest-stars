"""Cut AT-HYG v3.2 down to the sky both photos cover (dec > 20, V <= 12.5) -> cat/athyg_field.pkl"""
import gzip, csv, numpy as np, math
from paths import CAT
cols = None; out = []
for f in [CAT + '/athyg_v32-1.csv.gz', CAT + '/athyg_v32-2.csv.gz']:
    with gzip.open(f, 'rt') as fh:
        r = csv.reader(fh)
        if cols is None:
            cols = next(r)
        I = {k: i for i, k in enumerate(cols)}
        for row in r:
            try:
                ra = float(row[I['ra']]) * 15; dec = float(row[I['dec']])
            except ValueError: continue
            if dec < 20: continue
            if not (ra > 290 or ra < 120 or dec > 62): continue
            try: mag = float(row[I['mag']])
            except ValueError: continue
            if mag > 12.5: continue
            pmra = float(row[I['pm_ra']] or 0); pmde = float(row[I['pm_dec']] or 0)
            out.append([row[I['id']], row[I['tyc']], row[I['gaia']], row[I['hip']], row[I['hd']], row[I['hr']], row[I['bayer']], row[I['flam']], row[I['con']], row[I['proper']],
                        ra, dec, pmra, pmde, mag, row[I['ci']], row[I['dist']], row[I['dist_src']], row[I['mag_src']], row[I['spect']]])
import pickle
pickle.dump(dict(cols=['id','tyc','gaia','hip','hd','hr','bayer','flam','con','proper','ra','dec','pmra','pmde','mag','ci','dist','dist_src','mag_src','spect'], rows=out), open(CAT + '/athyg_field.pkl', 'wb'))
print(len(out))
