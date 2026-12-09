"""Every asteroid and comet brighter than V 13 that NASA/JPL's Small-Body Identification service places in the photographs
on 8 December 2026, 21:38 UT, seen from Iceland (64 N 22 W, rounded: a few km moves an asteroid far less than a pixel). Asks in tiles of at most 20 x 20 degrees over the 17 mm frame,
which contains the 56 mm frame; each answer is kept in out/jpl_tiles, so a stopped run resumes. Writes research/jpl_small_bodies.json.
Needs the network: run.sh jpl."""
import glob, json, math, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from paths import *
from sky import site_solution, site_to_picture
D = os.path.join(OUT, 'jpl_tiles'); os.makedirs(D, exist_ok=True)
sol = site_solution('wide')
def poly(t, u, v): return sum(c * u ** p * v ** q for p, q, c in t)
def to_sky(fx, fy):
    u = fx * sol['w'] + 0.5 - sol['crpix'][0]; v = fy * sol['h'] + 0.5 - sol['crpix'][1]
    f = u + poly(sol['a'], u, v); g = v + poly(sol['b'], u, v)
    xi = math.radians(sol['cd'][0][0] * f + sol['cd'][0][1] * g); eta = math.radians(sol['cd'][1][0] * f + sol['cd'][1][1] * g)
    ra0, de0 = map(math.radians, sol['crval']); rho = math.hypot(xi, eta); c = math.atan(rho)
    if rho < 1e-12: return tuple(sol['crval'])
    de = math.asin(math.cos(c) * math.sin(de0) + eta * math.sin(c) * math.cos(de0) / rho)
    ra = ra0 + math.atan2(xi * math.sin(c), rho * math.cos(de0) * math.cos(c) - eta * math.sin(de0) * math.sin(c))
    return math.degrees(ra) % 360, math.degrees(de)
pts = [to_sky(i / 30, j / 20) for i in range(31) for j in range(21)]
tiles = []
for dec, hd in ((20, 9.5), (38, 9.5), (56, 9.5), (72, 7.5), (84, 6.5)):   # bands; boxes up to 20 deg on the sky
    band = [p for p in pts if dec - hd <= p[1] <= dec + hd]
    if not band: continue
    cosd = math.cos(math.radians(max(dec - hd, 0)))   # the band's widest circle sets the RA step, so no gaps
    n = max(1, math.ceil(360 * cosd / 18)); step = 360 / n
    for k in range(n):
        ra = (k + 0.5) * step
        if any(abs((p[0] - ra + 180) % 360 - 180) <= step / 2 + 1 for p in band):
            tiles.append((ra, dec, min(10, step / 2 * cosd + 0.5), hd))
print(len(tiles), 'tiles', flush=True)
def q(t):
    ra, dec, hw, hd = t; out = f'{D}/{ra:06.2f}_{dec:+03d}.json'
    if os.path.exists(out): return out, 'cached'
    h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
    args = dict(lat='64', lon='-22', alt='0', **{'obs-time': '2026-12-08_21:38:00', 'fov-ra-center': f'{hh:02d}-{mm:02d}-{ss:05.2f}',
                'fov-dec-center': f'{dec:02d}-00-00', 'fov-ra-hwidth': f'{hw:.2f}', 'fov-dec-hwidth': f'{hd:.2f}', 'two-pass': 'true',
                'suppress-first-pass': 'true', 'vmag-lim': '13'})
    cmd = ['curl', '-s', '-m', '600', '-G', 'https://ssd-api.jpl.nasa.gov/sb_ident.api'] + sum([['--data-urlencode', f'{k}={v}'] for k, v in args.items()], [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    try: j = json.loads(r.stdout)
    except Exception: return out, 'bad response: ' + r.stdout[:120]
    json.dump(dict(tile=t, args=args, response=j), open(out, 'w'))
    return out, f"{len(j.get('data_second_pass', []) or [])} bodies"
with ThreadPoolExecutor(3) as ex:
    for out, msg in ex.map(q, tiles): print(os.path.basename(out), msg, flush=True)

bodies = {}
for f in glob.glob(f'{D}/*.json'):
    j = json.load(open(f))['response']
    for row in j.get('data_second_pass') or []:
        d = dict(zip(j['fields_second'], row)); bodies[d['Object name']] = d
hms = lambda t: 15 * sum(float(x) / 60 ** i for i, x in enumerate(t.split(':')))
def dms(t):
    sign = -1 if t.strip().startswith('-') else 1; parts = t.replace('+', '').replace('-', '').replace("'", ' ').replace('"', ' ').split()
    return sign * sum(float(x) / 60 ** i for i, x in enumerate(parts))
in_frame = []
for photo in ('wide', 'tele'):
    s2 = site_solution(photo)
    for name, d in bodies.items():
        ra, dec = hms(d['Astrometric RA (hh:mm:ss)']), dms(d['Astrometric Dec (dd mm\'ss")'])
        x, y = site_to_picture(s2, ra, dec)
        if 0 <= x <= s2['w'] and 0 <= y <= s2['h']:
            in_frame.append(dict(photo=photo, name=name, v=float(d['Visual magnitude (V)']), ra=round(ra, 4), dec=round(dec, 4), x=round(x), y=round(y)))
json.dump(dict(source='NASA/JPL Small-Body Identification API, two-pass, V<13, 2026-12-08 21:38 UT, seen from about 64 N 22 W', tiles=len(tiles),
               in_frame=in_frame, all_listed=sorted(bodies)), open(os.path.join(RESEARCH, 'jpl_small_bodies.json'), 'w'), indent=1)
print('in the frames:', in_frame)
