"""Vertex-method feasibility for power cells powd:BETA on a weight box (agent p7cert).  Configurations with sorted weights
lam_0 <= ... <= lam_4, lam_0 in [A0, B0], lam_1 in [A1, B1], r in [R0, R1], outside the T4h cover (lam_a |p_a - p_b| >= 13/256),
lie in the polytope P = {s >= 0, sum s <= D5(R0), for all a: sum_b lo_b s_ab <= 1 - 2 R0 - lo_a, sum_b hi_b s_ab >= 1 - 2 R1 - hi_a,
s_ab <= 1 - (c/min(hi_a, hi_b))^2} (identity lam_a = 1 - 2r - sum_b lam_b s_ab).  Enumerate its vertices (cddlib) and run the shared-multiplier
minimax of powvert.py over them for the power cell of contact CELL.  Numerical.
Usage: pbox.py R0 R1 A0 B0 A1 B1 BETA CELL NSAMP SEED"""
import sys, json, itertools, numpy as np, cdd
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Vtx, vmm, unit, Emat
a = sys.argv; R0, R1, A0, B0, A1, B1, BETA = map(float, a[1:8]); CELL, NS, SEED = int(a[8]), int(a[9]), int(a[10])
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]; K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
lmax = 1 - 2 * R0
lo = np.array([A0, A1, A1, A1, A1]); hi = np.array([B0, B1, lmax, lmax, lmax])
cs = 13 / 256; D5 = (2 - 5 * R0) / (3 * R0 - 1)
rows = []   # cdd H-representation rows [b, -A] meaning b - A s >= 0
def ge(coef, rhs):   # coef . s >= rhs
    rows.append([-rhs] + list(coef))
for k in range(10):
    e = np.zeros(10); e[k] = 1; ge(e, 0)
    i, j = PR[k]; ub = 1 - (cs / min(hi[i], hi[j])) ** 2; ge(-e, -ub)
ge(-np.ones(10), -D5)
for i in range(5):
    cl = np.zeros(10); ch = np.zeros(10)
    for j in range(5):
        if j != i: cl[kk(i, j)] = lo[j]; ch[kk(i, j)] = hi[j]
    ge(-cl, -(1 - 2 * R0 - lo[i])); ge(ch, 1 - 2 * R1 - hi[i])
mat = cdd.matrix_from_array(rows, rep_type=cdd.RepType.INEQUALITY)
poly = cdd.polyhedron_from_matrix(mat); gen = cdd.copy_generators(poly)
V = [np.array(g[1:], float) for g in gen.array if g[0] == 1]
# relabel so that contact CELL becomes label 0
perm = [CELL] + [i for i in range(5) if i != CELL]; inv = {p: q for q, p in enumerate(perm)}
def relabel(s):
    t = np.zeros(10)
    for k, (i, j) in enumerate(PR): t[kk(inv[i], inv[j])] = s[k]
    return t
SV = [relabel(s) for s in V]
Vs = [Vtx(s, BETA, False) for s in SV]
E0 = Emat(np.zeros(10)); rng = np.random.default_rng(SEED); samp = []
for t in range(NS):
    d = unit(np.sort(rng.normal(size=4))[::-1] if False else rng.normal(size=4), E0); v, z = vmm(Vs, d); samp.append((v, d))
samp.sort(key=lambda u: -u[0])
per = [vmm([V_], samp[0][1])[0] for V_ in Vs]
print(json.dumps({'r0': R0, 'r1': R1, 'box': [A0, B0, A1, B1], 'beta': BETA, 'cell': CELL, 'nvert': len(SV), 'maxV': round(samp[0][0], 5),
                  'top3': [round(u[0], 5) for u in samp[:3]], 'perVtxMax_at_worst': round(max(per), 5)}))
