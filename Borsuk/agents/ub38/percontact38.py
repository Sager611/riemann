#!/usr/bin/env python3
"""percontact38.py (agent ub38): per-contact star capture on exact adversaries.
For each contact a: P(cell of p_a contains a unit partner of p_a) and the angle range of p_a's partners; overlaps between stars.
Usage: percontact38.py NH FILE..."""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import load, haar, cells
NH = int(sys.argv[1]); rng = np.random.default_rng(7)
for fn in sys.argv[2:]:
    P, r, nc, U = load(fn); R = np.sqrt(r)
    part = {a: [] for a in range(nc)}; other = []
    for i, j in U:
        if i < nc: part[i].append(j)
        elif j < nc: part[j].append(i)
        else: other.append((i, j))
    caps = np.zeros(nc); both = np.zeros((nc, nc)); nonst = 0.0; Etot = 0.0
    for s in range(0, NH, 2000):
        Qs = haar(min(2000, NH - s), rng); CL = cells(P, Qs)
        ev = []
        for a in range(nc):
            js = np.array(part[a], int)
            e = (CL[:, js] == CL[:, [a]]).any(1) if len(js) else np.zeros(len(Qs), bool)
            ev.append(e); caps[a] += e.sum()
        for a in range(nc):
            for b in range(nc): both[a, b] += (ev[a] & ev[b] & (CL[:, a] != CL[:, b])).sum()
    caps /= NH; both /= NH
    ang = {a: [float(np.degrees(np.arccos(np.clip(P[a] @ P[j] / np.linalg.norm(P[a]) / np.linalg.norm(P[j]), -1, 1)))) for j in part[a]] for a in range(nc)}
    rad = {a: [float(np.linalg.norm(P[j]) / R) for j in part[a]] for a in range(nc)}
    print(fn.split('/')[-1], 'r=%.4f' % r, 'nc', nc)
    D = np.sqrt(((P[:nc, None] - P[None, :nc]) ** 2).sum(-1)); lam = np.linalg.lstsq(np.vstack([P[:nc].T, np.ones(nc)]), np.r_[np.zeros(4), 1], rcond=None)[0]
    print('  contact dists', np.round(D[np.triu_indices(nc, 1)], 4), 'weights', np.round(lam, 4))
    for a in range(nc):
        print('  contact %d: partners %d, star capture %.4f, partner angle %s, radius/R %s' % (a, len(part[a]), caps[a],
              (round(min(ang[a]), 2), round(max(ang[a]), 2)) if part[a] else '-', (round(min(rad[a]), 4), round(max(rad[a]), 4)) if part[a] else '-'))
    print('  sum star captures %.4f; pairwise both-captured-in-different-cells:' % caps.sum(), np.round(both[np.triu_indices(nc, 1)], 4), 'non-star pairs', len(other))

