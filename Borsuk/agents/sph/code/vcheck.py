"""Numerical check of Theorem V (virtual neighbour): for X with all <x,y> >= t, find b on C_{x0} = {<b,x0> = t} with
<b,x> > t for all x != x0 (b on the boundary of int Omega(X) with a single active constraint), add b, colour X+{b}
by the edge-plane colouring of the edge (q,p) = (b, x0) and verify the colouring of G_t(X).
Usage: vcheck.py THETA N SEEDS"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import greedy, edges, nrm, sphere_pt
from edgeplane import try_edge, check
theta, N, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
st = {'theta': theta, 'sets': 0, 'found_b': 0, 'proper': 0, 'improper': 0, 'fail': {}}
rng = np.random.default_rng(7)
for s in range(S):
    X, t = greedy(theta, N, s); E = edges(X, t)
    st['sets'] += 1; found = None
    for it in range(4000):
        i0 = int(rng.integers(len(X))); b = sphere_pt(X[i0], t, rng)
        d = X @ b; d[i0] = 1
        if np.all(d > t + 1e-7): found = (i0, b); break
    if found is None: continue
    st['found_b'] += 1; i0, b = found
    Xp = np.vstack([X, b]); nb = {i: [] for i in range(len(Xp))}
    Ep = edges(Xp, t)
    for i, j in Ep: nb[i].append(j); nb[j].append(i)
    q = len(Xp) - 1
    col, why = try_edge(Xp, t, nb, q, i0, tolB=1e-9, tolP=1e-9)
    if col is None: st['fail'][why.split()[0]] = st['fail'].get(why.split()[0], 0) + 1; continue
    if check(col[:len(X)], E): st['improper'] += 1
    else: st['proper'] += 1
print(json.dumps(st))
