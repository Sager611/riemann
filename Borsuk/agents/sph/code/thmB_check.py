"""Numerical check of Theorem B (notes/edgeplane.md): for q with N(q) nonempty and x != q with <q,x> >= 0 (or any x),
a := direction of x projected to q^perp, p := neighbour of q whose direction v_p is farthest from a; then the closed
quarter of azimuths around v_p pointing away from a is free of the other neighbour directions (far-point lemma), and the
edge-plane colouring with that quarter is proper.  Reports violations.  Usage: thmB_check.py THETA N SEEDS [ANYX]"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import greedy, edges, nrm
from edgeplane import frame, check

def colour_with_quarter(X, t, nb, q, p, centre_dir, tolB=1e-9):
    th = np.arccos(t); m = nrm(X[p] + X[q]); h0 = np.cos(th / 2)
    e1, e2 = frame(X[p], X[q]); n = len(X); col = -np.ones(n, int)
    col[X @ m > h0 + tolB] = 4; col[p] = 4
    pi = np.stack([X @ e1, X @ e2], 1); ang = np.degrees(np.arctan2(pi[:, 1], pi[:, 0])) % 360
    c = np.degrees(np.arctan2(centre_dir @ e2, centre_dir @ e1)) % 360
    phi0 = (c - 45) % 360
    for x in range(n):
        if col[x] >= 0 or x == q: continue
        if np.linalg.norm(pi[x]) < 1e-9: return None
        col[x] = int(((ang[x] - phi0) % 360) // 90)
    col[q] = 0
    return col

if __name__ == '__main__':
    theta, N, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); anyx = len(sys.argv) > 4
    t = np.cos(np.radians(theta)); st = {'theta': theta, 'tests': 0, 'quarter_viol': 0, 'improper': 0, 'none': 0, 'pairs_le90_missing': 0}
    for s in range(S):
        X, t = greedy(theta, N, s); E = edges(X, t); nb = {i: [] for i in range(len(X))}
        for i, j in E: nb[i].append(j); nb[j].append(i)
        for q in range(len(X)):
            if not nb[q]: continue
            xs = [x for x in range(len(X)) if x != q and (anyx or X[q] @ X[x] >= 0)]
            if not xs: st['pairs_le90_missing'] += 1
            for x in xs:
                xp = X[x] - (X[x] @ X[q]) * X[q]; a = nrm(xp)
                V = {y: nrm(X[y] - t * X[q]) for y in nb[q]}
                p = max(nb[q], key=lambda y: np.arccos(np.clip(V[y] @ a, -1, 1)))
                vp = V[p]; ta = a - (a @ vp) * vp
                if np.linalg.norm(ta) < 1e-12: continue
                away = -nrm(ta)                 # tangent direction at v_p pointing away from a (lies in Pi)
                viol = False
                for y in nb[q]:
                    if y == p: continue
                    w = V[y] - (V[y] @ vp) * vp; w = nrm(w)
                    if w @ away >= 1 / np.sqrt(2) - 1e-12: viol = True
                st['tests'] += 1; st['quarter_viol'] += viol
                col = colour_with_quarter(X, t, nb, q, p, away)
                if col is None: st['none'] += 1; continue
                if check(col, E): st['improper'] += 1
    print(json.dumps(st))
