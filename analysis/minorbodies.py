"""Propagate every asteroid/comet in Stellarium's ssystem_minor.ini (two-body, heliocentric ecliptic J2000 elements)
to 2026-12-08 21:30 UTC as seen from Iceland, estimate magnitude, and test which fall in each photo."""
import sys, json, configparser, numpy as np
from paths import *
from verify2 import project, tan
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, EarthLocation, solar_system_ephemeris, SkyCoord, GCRS, HeliocentricTrueEcliptic, ICRS, CartesianRepresentation

T = Time('2026-12-08 21:30', scale='utc'); JD = T.tdb.jd
cp = configparser.ConfigParser(strict=False, interpolation=None); cp.read(CAT + '/ssystem_minor.ini')
K = 0.01720209895  # Gauss constant
eps = np.radians(23.4392911)
with solar_system_ephemeris.set('builtin'):
    sun = get_body_barycentric('sun', T).xyz.to(u.au).value
    loc = EarthLocation(lat=64 * u.deg, lon=-22 * u.deg, height=0 * u.m)   # Iceland, rounded
    obs = (get_body_barycentric('earth', T).xyz.to(u.au).value + loc.get_gcrs_posvel(T)[0].xyz.to(u.au).value)


def kepler(M, e):
    E = M if e < 0.8 else np.pi
    for _ in range(100):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= dE
        if abs(dE) < 1e-12: break
    return E


out = []
for sec in cp.sections():
    s = cp[sec]
    if s.get('type', '') not in ('asteroid', 'comet', 'dwarf planet'):
        continue
    try:
        e = float(s.get('orbit_Eccentricity')); i = np.radians(float(s.get('orbit_Inclination'))); O = np.radians(float(s.get('orbit_AscendingNode')))
        w = np.radians(float(s.get('orbit_ArgOfPericenter'))); ep = float(s.get('orbit_Epoch', s.get('orbit_TimeAtPericenter', 'nan')))
    except (TypeError, ValueError):
        continue
    if e >= 0.99:
        q = float(s.get('orbit_PericenterDistance', 'nan')); tp = float(s.get('orbit_TimeAtPericenter', 'nan'))
        if not np.isfinite(q) or not np.isfinite(tp) or e >= 1.0: continue
        a = q / (1 - e); n = K / a ** 1.5; M = n * (JD - tp)
    elif s.get('orbit_SemiMajorAxis'):
        a = float(s.get('orbit_SemiMajorAxis')); n = K / a ** 1.5
        M = np.radians(float(s.get('orbit_MeanAnomaly'))) + n * (JD - ep)
    elif s.get('orbit_PericenterDistance') and s.get('orbit_TimeAtPericenter'):
        q = float(s.get('orbit_PericenterDistance')); a = q / (1 - e); n = K / a ** 1.5; M = n * (JD - float(s.get('orbit_TimeAtPericenter')))
    else:
        continue
    M = np.mod(M, 2 * np.pi); E = kepler(M, e)
    xv, yv = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    # orbital -> ecliptic
    cO, sO, ci, si, cw, sw = np.cos(O), np.sin(O), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    X = (cO * cw - sO * sw * ci) * xv + (-cO * sw - sO * cw * ci) * yv
    Y = (sO * cw + cO * sw * ci) * xv + (-sO * sw + cO * cw * ci) * yv
    Z = (sw * si) * xv + (cw * si) * yv
    hel = np.array([X, Y * np.cos(eps) - Z * np.sin(eps), Y * np.sin(eps) + Z * np.cos(eps)])  # equatorial J2000
    bary = hel + sun
    # light-time (one iteration is plenty here)
    geo = bary - obs; dlt = np.linalg.norm(geo) / 173.1446
    geo = (hel - np.array([0, 0, 0])) + sun - obs  # ignore planetary motion during light time (<1')
    r, D = np.linalg.norm(hel), np.linalg.norm(geo)
    ra = np.degrees(np.arctan2(geo[1], geo[0])) % 360; dec = np.degrees(np.arcsin(geo[2] / D))
    # magnitude
    if s.get('type') == 'comet':
        try:
            M1 = float(s.get('absolute_magnitude')); K1 = float(s.get('slope_parameter', 4.0))
            mag = M1 + 5 * np.log10(D) + 2.5 * K1 * np.log10(r)
        except (TypeError, ValueError):
            mag = 99
    else:
        try:
            H = float(s.get('absolute_magnitude')); G = float(s.get('slope_parameter', 0.15))
        except (TypeError, ValueError):
            continue
        cosph = np.clip((r * r + D * D - 1.0 * np.linalg.norm(obs - sun) ** 2) / (2 * r * D), -1, 1); ph = np.arccos(cosph)
        P1 = np.exp(-3.33 * np.tan(ph / 2) ** 0.63); P2 = np.exp(-1.87 * np.tan(ph / 2) ** 1.22)
        mag = H + 5 * np.log10(r * D) - 2.5 * np.log10((1 - G) * P1 + G * P2)
    out.append(dict(name=s.get('name', sec), type=s.get('type'), ra=ra, dec=dec, mag=float(mag), r=r, delta=D, epoch=ep))

print(len(out), 'bodies propagated. Brightest overall:', ', '.join(f"{o['name']} {o['mag']:.1f}" for o in sorted(out, key=lambda o: o['mag'])[:8]))
res = {}
for n in ['wide', 'tele']:
    sol = json.load(open(f'{n}_final.json'))
    ra = np.array([o['ra'] for o in out]); de = np.array([o['dec'] for o in out])
    X, Y, cc = project(sol, ra, de); xi, eta, _ = tan(sol['params'][0], sol['params'][1], ra, de)
    m = (cc > 0.3) & (np.degrees(np.arctan(np.hypot(xi, eta))) <= sol['rmax_deg']) & (X > 0) & (X < sol['W']) & (Y > 0) & (Y < sol['H'])
    res[n] = [dict(out[j], x=float(X[j]), y=float(Y[j])) for j in np.nonzero(m)[0]]
    print(f'{n}: {m.sum()} catalogued minor bodies in frame')
    for o in sorted(res[n], key=lambda o: o['mag']):
        print(f"   {o['name']:28s} {o['type']:8s} V~{o['mag']:5.1f}  RA {o['ra']:7.3f} Dec {o['dec']:+7.3f}  r={o['r']:.2f} Δ={o['delta']:.2f} au  px=({o['x']:.0f},{o['y']:.0f}) epoch JD {o['epoch']}")
json.dump(res, open('minorbodies.json', 'w'), indent=1)
