"""fpn_poly.py - is the EXACT unit-distance graph of a finite subset of the crux frame body Ω₃^fr 5-colourable? (open3b; decision: is
normal4's fixed-colouring route FPN*(ε) dead for EVERY ε > 0? exact unit pairs are edges of every G*_ε).  Candidate: the 600-cell (and 24-cell)
scaled to the circumsphere radius R = 1/√3, contacts = three vertices at mutual 120° spanning W, restricted to the points within 120° of all
contacts (Ω₃ on the sphere) and to the frame {|x3| <= 1/2, x4 <= 1/2} after the best rotation of Π; unit pairs = dot −1/2 (120°).
Usage: fpn_poly.py"""
import itertools, sys
import numpy as np
from pysat.solvers import Cadical153
phi = (1 + 5 ** 0.5) / 2
def cell600():
    V = []
    for i in range(4):
        for s in (1, -1):
            v = np.zeros(4); v[i] = s; V.append(v)
    for s in itertools.product((0.5, -0.5), repeat=4): V.append(np.array(s))
    ev = [p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in ev:
        for s in itertools.product((1, -1), repeat=3):
            base = [s[0] * phi / 2, s[1] * 0.5, s[2] / (2 * phi), 0.0]
            v = np.zeros(4)
            for i in range(4): v[p[i]] = base[i]
            V.append(v)
    V = np.unique(np.round(np.array(V), 12), axis=0); return V
def cell24():
    V = []
    for i in range(4):
        for s in (1, -1):
            v = np.zeros(4); v[i] = s; V.append(v)
    for s in itertools.product((0.5, -0.5), repeat=4): V.append(np.array(s))
    return np.array(V)
def colourable(n, E, K=5):
    s = Cadical153(); var = lambda i, c: i * K + c + 1
    for i in range(n): s.add_clause([var(i, c) for c in range(K)])
    for i, j in E:
        for c in range(K): s.add_clause([-var(i, c), -var(j, c)])
    if E: 
        i0, j0 = E[0]; s.add_clause([var(i0, 0)]); s.add_clause([var(j0, 1)])
    ok = s.solve(); s.delete(); return ok
for name, V in (('600-cell', cell600()), ('24-cell', cell24())):
    n0 = len(V); G = V @ V.T
    # contacts: a, b with a.b = -1/2 and c = -a-b a vertex
    trip = None
    for a in range(n0):
        for b in range(a + 1, n0):
            if abs(G[a, b] + 0.5) < 1e-9:
                c = -(V[a] + V[b]); m = np.flatnonzero(np.abs(V - c).sum(1) < 1e-9)
                if len(m): trip = (a, b, int(m[0])); break
        if trip: break
    C = V[list(trip)]
    # orthonormal frame: W = span(contacts), Π = complement
    Wb = np.linalg.qr(C[:2].T)[0].T; P = np.linalg.svd(np.vstack([Wb, np.random.default_rng(0).normal(size=(2, 4))]))[2]
    Pi = np.linalg.qr(np.c_[Wb.T, np.eye(4)])[0].T[2:]
    inD = np.all(V @ C.T >= -0.5 - 1e-9, 1)
    R = 1 / np.sqrt(3); best = None
    for th in np.radians(np.arange(0, 360, 1.0)):
        e3 = np.cos(th) * Pi[0] + np.sin(th) * Pi[1]; e4 = -np.sin(th) * Pi[0] + np.cos(th) * Pi[1]
        fr = (np.abs(R * V @ e3) <= 0.5 + 1e-12) & (R * V @ e4 <= 0.5 + 1e-12)
        keep = np.flatnonzero(inD & fr)
        if best is None or len(keep) > len(best[1]): best = (th, keep)
    keep = best[1]; Gk = G[np.ix_(keep, keep)]; E = [(i, j) for i in range(len(keep)) for j in range(i + 1, len(keep)) if abs(Gk[i, j] + 0.5) < 1e-9]
    allE = [(i, j) for i in range(n0) for j in range(i + 1, n0) if abs(G[i, j] + 0.5) < 1e-9]
    print(f'{name}: {n0} vertices; 120°-graph on ALL vertices 5-colourable: {colourable(n0, allE)} ({len(allE)} edges); within 120° of the contacts: '
          f'{int(inD.sum())}; + best frame rotation: {len(keep)} points, {len(E)} unit pairs; 5-colourable: {colourable(len(keep), E)}; '
          f'4-colourable: {colourable(len(keep), E, 4)}', flush=True)
