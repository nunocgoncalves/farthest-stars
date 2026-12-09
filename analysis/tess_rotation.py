"""Tests the researched rotation periods that came from brightness changes against NASA TESS light curves (2-minute
cadence, SPOC pipeline), read from STScI's public copy on Amazon S3. For each star: find it in the TESS Input Catalog
by its Hipparcos number, fetch every sector's light curve, and look for the claimed period in a Lomb-Scargle
periodogram. Needs the network and `pip install lsdb s3fs`."""
import json, re, io, time, urllib.request, urllib.parse, pickle, numpy as np, lsdb
from astropy.io import fits
from astropy.timeseries import LombScargle
from paths import *

S3 = 'https://stpubdata.s3.amazonaws.com/'
TIC = 's3://stpubdata/tess/public/hats/tic'
cat = pickle.load(open(CAT + '/athyg_field.pkl', 'rb')); byhip = {str(d['hip']): d for d in (dict(zip(cat['cols'], r)) for r in cat['rows']) if d['hip']}
stars = [s for g in ['nearest', 'near', 'middle', 'farthest'] for s in json.load(open(f'{RESEARCH}/out_{g}.json')) if s.get('rotation_period_days')]


def get(url, tries=5):
    for k in range(tries):
        try: return urllib.request.urlopen(url, timeout=120).read()
        except OSError:
            if k == tries - 1: raise
            time.sleep(2 * (k + 1))


def ls(prefix, delim=True):
    keys, prefixes, token = [], [], None
    while True:
        q = f'{S3}?list-type=2&max-keys=1000&prefix={prefix}' + ('&delimiter=/' if delim else '') + (f'&continuation-token={urllib.parse.quote(token)}' if token else '')
        t = get(q).decode()
        keys += re.findall(r'<Key>([^<]*)</Key>', t); prefixes += re.findall(r'<Prefix>([^<]*)</Prefix>', t)[1:]
        m = re.search(r'<NextContinuationToken>([^<]*)</NextContinuationToken>', t)
        if not m: return keys, prefixes
        token = m.group(1)


sectors = [p.split('/')[-2] for p in ls('tess/public/tid/')[1] if re.search(r'/s\d{4}/$', p)]
tic = lsdb.open_catalog(TIC, columns=['ID', 'HIP', 'ra', 'dec', 'Tmag'], storage_options={'anon': True})
out = []
for s in stars:
    a = byhip[str(s['hip'])]; c = tic.cone_search(float(a['ra']), float(a['dec']), 120).compute()
    c = c[c['HIP'].astype('string') == str(s['hip'])]
    if not len(c): out.append(dict(hip=s['hip'], name=s.get('designation'), error='not in TIC')); continue
    tid = int(c.iloc[0]['ID']); t16 = f'{tid:016d}'; path = '/'.join(t16[i:i + 4] for i in range(0, 16, 4))
    files = []
    for sec in sectors:
        files += [k for k in ls(f'tess/public/tid/{sec}/{path}/')[0] if k.endswith('_lc.fits')]
    t_all, f_all, used = [], [], []
    for k in files:
        with fits.open(io.BytesIO(get(S3 + k))) as h:
            d = h[1].data; t = d['TIME']; f = d['PDCSAP_FLUX']; q = d['QUALITY']
            ok = np.isfinite(t) & np.isfinite(f) & (q == 0)
            if ok.sum() < 1000: continue
            t_all.append(t[ok]); f_all.append(f[ok] / np.nanmedian(f[ok]) - 1); used.append(k.split('/')[3])
    e = dict(hip=s['hip'], name=s.get('designation'), tic=tid, claimed_days=s['rotation_period_days'], method=s.get('rotation_method'), sectors=used)
    if used:
        t = np.concatenate(t_all); f = np.concatenate(f_all); P0 = s['rotation_period_days']
        fmin, fmax = 1 / 30, 1 / 0.1
        freq = np.linspace(fmin, fmax, 200000); pw = LombScargle(t, f).power(freq)
        top = np.argsort(pw)[::-1]; peaks = []
        for i in top:                                   # strongest distinct peaks
            if all(abs(freq[i] - p) > 0.02 for p in peaks): peaks.append(freq[i])
            if len(peaks) == 5: break
        def near(P):                                    # strongest peak within 3% of a period, and how it ranks
            m = abs(1 / freq - P) / P < 0.03; j = np.argmax(np.where(m, pw, -1))
            return dict(period=round(float(1 / freq[j]), 4), power=round(float(pw[j]), 4), power_rank=int((pw > pw[j]).sum()))
        e.update(strongest_periods=[round(float(1 / p), 4) for p in peaks], strongest_power=round(float(pw[top[0]]), 4),
                 at_claimed=near(P0), at_half=near(P0 / 2) if P0 / 2 > 0.1 else None, amplitude_ppm=round(float(np.std(f)) * 1e6))
    out.append(e); print(json.dumps({k: v for k, v in e.items() if k != 'method'}))
json.dump(dict(source='TESS SPOC 2-min light curves and the TESS Input Catalog, s3://stpubdata/tess (STScI)', stars=out), open(f'{RESEARCH}/tess_rotation.json', 'w'), indent=1)
