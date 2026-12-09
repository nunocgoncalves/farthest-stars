import json, numpy as np
from scipy.optimize import brentq
for n in ['wide', 'tele']:
    sol = json.load(open(f'{n}_final.json')); p = sol['params']; W, H = sol['W'], sol['H']
    a, b, c, d, x0, y0, k1, k2, k3 = p[2:]
    Minv = np.linalg.inv([[a, b], [c, d]])
    fr = lambda r: r * (1 + k1 * r**2 + k2 * r**4 + k3 * r**6)
    th = np.radians(np.linspace(0, 80, 8001)); f = fr(np.tan(th)); df = np.diff(f)
    turn = np.degrees(th[np.argmax(df <= 0)]) if np.any(df <= 0) else 80
    rs = []
    for X, Y in [(0, 0), (W, 0), (0, H), (W, H)]:
        u, v = Minv @ [X - x0, Y - y0]; q = np.hypot(u, v)   # distorted radius in tangent units
        r = brentq(lambda r: fr(r) - q, 0, np.tan(np.radians(turn)) - 1e-9)
        rs.append(np.degrees(np.arctan(r)))
    sol['rmax_deg'] = float(min(max(rs) + 0.5, turn - 0.5))
    json.dump(sol, open(f'{n}_final.json', 'w'))
    print(n, 'corner radii (deg):', np.round(rs, 2), 'turnover', round(turn, 2), '-> rmax', round(sol['rmax_deg'], 2))
