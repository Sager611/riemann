r"""abs_poly.py - (abstract) structured search: clusters at the vertices of a regular k-gon on the b-circle (angles 360 j/k + jitter),
each cluster = a set of labels (one point per label in the set); edges = full threshold graph (same label: angle > TS, cross: > TC).
Exhaustive over label subsets per cluster (2^3 - 1 = 7 options each, up to symmetry), random jitter; reports configurations whose
HALF 2-SAT is UNSAT for every alpha.  usage: abs_poly.py TS TC k JIT TRIALS SEED"""
import sys, itertools, numpy as np
from pysat.solvers import Minisat22, Cadical153
TS, TC, K, JIT, TR, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(SEED)
def angd(a, b): d = np.abs(a - b) % 360; return np.minimum(d, 360 - d)
def half_all(phi, cell):
    D = angd(phi[:, None], phi[None, :]); same = cell[:, None] == cell[None, :]
    E = (same & (D > TS)) | (~same & (D > TC)); np.fill_diagonal(E, False)
    Qm = (E & same).any(1); idx = np.flatnonzero(Qm)
    if len(idx) == 0: return 0, None
    k = {int(i): j + 1 for j, i in enumerate(idx)}
    I, J = np.nonzero(np.triu(E[np.ix_(idx, idx)], 1)); I, J = idx[I], idx[J]
    bad = 0
    for al in np.arange(0, 180, 1.0):
        hf = ((phi - al) % 360) < 180; s = Minisat22()
        for i, j in zip(I, J):
            if hf[i] == hf[j]: s.add_clause([k[int(i)], k[int(j)]])
            if same[i, j]: s.add_clause([-k[int(i)], -k[int(j)]])
        bad += int(not s.solve()); s.delete()
    return bad, E
def v2q(E, cell):
    n = len(cell); same = cell[:, None] == cell[None, :]; s = Cadical153()
    o = lambda i: int(i) + 1; sd = lambda i: int(n + i + 1)
    I, J = np.nonzero(np.triu(E, 1))
    for i, j in zip(I, J):
        if same[i, j]: s.add_clause([-o(i), -o(j)])
        s.add_clause([o(i), o(j), sd(i), sd(j)]); s.add_clause([o(i), o(j), -sd(i), -sd(j)])
    ok = s.solve(); s.delete(); return ok
subsets = [s for r in (1, 2, 3) for s in itertools.combinations(range(3), r)]
best = -1; found = 0
for t in range(TR):
    choice = [subsets[rng.integers(len(subsets))] for _ in range(K)]
    phi = []; cell = []
    for j, sub in enumerate(choice):
        for c in sub: phi.append(360 * j / K + rng.uniform(-JIT, JIT)); cell.append(c)
    phi = np.array(phi) % 360; cell = np.array(cell)
    bad, E = half_all(phi, cell)
    if bad > best: best = bad
    if bad == 180:
        found += 1
        if found <= 3: print(f'  HALF-UNSAT for all alpha: clusters {choice} phi {np.round(phi,1).tolist()}  V2_Q {"SAT" if v2q(E, cell) else "UNSAT"}', flush=True)
print(f'TS {TS} TC {TC} k {K} jitter {JIT}: {TR} trials, best #UNSAT alpha {best}/180, all-alpha counterexamples {found}', flush=True)
