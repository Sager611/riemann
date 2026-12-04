r"""abs_anneal.py - (abstract) simulated annealing for cell-labelled point configurations on the b-circle that make the HALF 2-SAT
UNSAT for as many alpha as possible.  Edges: any subset of the threshold graph (same cell: angle > TS; cross: angle > TC); all
points with a same-cell edge are conflicted.  Objective = #alpha (of 180, 1 deg) with UNSAT.  A configuration with 180 = an abstract
counterexample to H* (then needs a geometric realisation).  usage: abs_anneal.py TS TC N ITERS SEED"""
import sys, math, os, numpy as np
from pysat.solvers import Minisat22
TS, TC, N, IT, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(SEED)
def angd(a, b): d = np.abs(a - b) % 360; return np.minimum(d, 360 - d)
def allowed(phi, cell):
    D = angd(phi[:, None], phi[None, :]); same = cell[:, None] == cell[None, :]
    A = (same & (D > TS)) | (~same & (D > TC)); np.fill_diagonal(A, False); return A, same
GRID = np.arange(0, 180, 1.0)
def score(phi, cell, M):
    A, same = allowed(phi, cell); E = A & M
    Qm = (E & same).any(1); idx = np.flatnonzero(Qm)
    if len(idx) == 0: return 0
    k = {int(i): j + 1 for j, i in enumerate(idx)}
    I, J = np.nonzero(np.triu(E[np.ix_(idx, idx)], 1)); I, J = idx[I], idx[J]
    bad = 0
    for al in GRID:
        hf = ((phi - al) % 360) < 180; s = Minisat22()
        for i, j in zip(I, J):
            if hf[i] == hf[j]: s.add_clause([k[int(i)], k[int(j)]])
            if same[i, j]: s.add_clause([-k[int(i)], -k[int(j)]])
        bad += int(not s.solve()); s.delete()
    return bad
phi = rng.uniform(0, 360, N); cell = rng.integers(0, 3, N)
M = np.ones((N, N), bool)
cur = score(phi, cell, M); best = (cur, phi.copy(), cell.copy(), M.copy()); T0 = 6.0
for it in range(IT):
    temp = T0 * (1 - it / IT) + 0.05
    p2, c2, M2 = phi.copy(), cell.copy(), M.copy(); mv = rng.random()
    i = rng.integers(N)
    if mv < 0.6: p2[i] = (p2[i] + rng.normal(scale=15)) % 360
    elif mv < 0.8: c2[i] = rng.integers(0, 3)
    else:
        j = rng.integers(N)
        if i != j: M2[i, j] = M2[j, i] = not M2[i, j]
    s2 = score(p2, c2, M2)
    if s2 >= cur or rng.random() < math.exp((s2 - cur) / temp):
        phi, cell, M, cur = p2, c2, M2, s2
        if cur > best[0]: best = (cur, phi.copy(), cell.copy(), M.copy())
    if best[0] == 180: break
print(f'TS {TS} TC {TC} N {N} iters {IT} seed {SEED}: best #UNSAT alpha {best[0]}/180', flush=True)
if best[0] > 0:
    o = np.argsort(best[1]); print('  config (phi, cell):', [(round(float(best[1][i]), 1), int(best[2][i])) for i in o])
    os.makedirs('Borsuk/agents/ple3/aws/abs', exist_ok=True); np.savez(f'Borsuk/agents/ple3/aws/abs/abs_anneal_{TS}_{TC}_{N}_s{SEED}.npz', phi=best[1], cell=best[2], M=best[3])
    # V2_Q check: exists O (no same-label edge inside) with G - O bipartite  (SAT: vars o_i, side_i)
    phi_, cell_, M_ = best[1], best[2], best[3]
    A, same = allowed(phi_, cell_); E = A & M_; n = len(phi_)
    from pysat.solvers import Cadical153
    s = Cadical153(); o = lambda i: int(i) + 1; sd = lambda i: int(n + i + 1)
    I, J = np.nonzero(np.triu(E, 1))
    for i, j in zip(I, J):
        if same[i, j]: s.add_clause([-o(i), -o(j)])
        # if neither in O, sides differ
        s.add_clause([o(i), o(j), sd(i), sd(j)]); s.add_clause([o(i), o(j), -sd(i), -sd(j)])
    print('  V2_Q (any bipartition):', 'SAT' if s.solve() else 'UNSAT'); s.delete()
