"""cones.py (agent t4dep): canonical cone-simplices covering the four-contact configurations with r >= r1 (see BAND.md).
Canonical labelling: s23 = max s_ab, s02 = max of the side edges (02, 03, 12, 13). Face simplex of an ordering pi (ascending order of the
five other edges, s02 last among the side edges): f_0 = e23, f_i = (e23 + e_pi5 + ... + e_pi(6-i))/(1+i). Cone-simplex: conv{0, rho_i f_i},
rho_i >= rho_max(f_i) := sup{rho : circumradius^2(rho f_i) >= r1} (so g(rho_i f_i) <= F/4 <= r1).
Usage: cones.py r1 OUT.json"""
import sys, json, itertools, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet
r1 = float(sys.argv[1]); OUT = sys.argv[2]
IDX = {'01': 0, '02': 1, '03': 2, '12': 3, '13': 4, '23': 5}
def F4(s):
    X, r, lam = tet(1 - np.asarray(s)); return r
def rho_max(f):
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if F4(mid * f) >= r1: lo = mid
        else: hi = mid
    return hi
others = ['01', '02', '03', '12', '13']
cones = []
for perm in itertools.permutations(others):
    side = [e for e in perm if e in ('02', '03', '12', '13')]
    if side[-1] != '02': continue
    fs = [np.eye(6)[IDX['23']]]
    acc = np.eye(6)[IDX['23']].copy()
    for i, e in enumerate(reversed(perm)):
        acc = acc + np.eye(6)[IDX[e]]; fs.append(acc / (i + 2))
    verts = [np.zeros(6)]
    for f in fs:
        rho = rho_max(f) * (1 + 1e-9)
        # round outward to a dyadic grid (2^-40) so that vertices are exact binary64 and F/4 <= r1 still holds
        v = np.ceil(rho * f * 2.0 ** 40) / 2.0 ** 40
        assert F4(v) <= r1, (F4(v), r1)
        verts.append(v)
    cones.append({'perm': list(perm), 'verts': [list(map(float, v)) for v in verts], 'F4': [F4(v) for v in verts]})
print(len(cones), 'cones; example', cones[0]['perm'], np.round(cones[0]['verts'], 4).tolist())
json.dump({'r1': r1, 'cones': cones}, open(OUT, 'w'))
