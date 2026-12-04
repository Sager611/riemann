r"""abs2sat.py - (abstract, no geometry) random cell-labelled point sets on the b-circle; edges: every same-cell pair with angle > TS
and every cross-cell pair with angle > TC is an edge (complete threshold graph, the worst case for the clauses), all points conflicted
(each has a same-cell edge, else dropped).  Test HALF(alpha) 2-SAT for every alpha (1 deg).  Reports how often HALF fails for some alpha /
for all alpha.  usage: abs2sat.py TS TC NPTS TRIALS SEED"""
import sys, numpy as np
from pysat.solvers import Minisat22
TS, TC, N, TR, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(SEED)
def angd(a, b): d = np.abs(a - b) % 360; return np.minimum(d, 360 - d)
some = allf = 0; ex = None
for t in range(TR):
    phi = rng.uniform(0, 360, N); cell = rng.integers(0, 3, N)
    D = angd(phi[:, None], phi[None, :]); same = cell[:, None] == cell[None, :]
    E = (same & (D > TS)) | (~same & (D > TC)); np.fill_diagonal(E, False)
    # random edge subsampling to vary structure
    keep = rng.random(E.shape) < rng.uniform(0.3, 1.0); keep = np.triu(keep, 1); keep = keep | keep.T; E = E & keep
    Qm = (E & same).any(1); idx = np.flatnonzero(Qm)
    if len(idx) == 0: continue
    k = {int(i): j + 1 for j, i in enumerate(idx)}
    I, J = np.nonzero(np.triu(E[np.ix_(idx, idx)], 1)); I, J = idx[I], idx[J]
    nf = 0
    for al in np.arange(0, 180, 1.0):
        hf = ((phi - al) % 360) < 180; s = Minisat22()
        for i, j in zip(I, J):
            if hf[i] == hf[j]: s.add_clause([k[int(i)], k[int(j)]])
            if same[i, j]: s.add_clause([-k[int(i)], -k[int(j)]])
        nf += int(not s.solve()); s.delete()
    if nf: some += 1
    if nf == 180: allf += 1; ex = (phi, cell)
print(f'TS {TS} TC {TC} N {N}: {TR} trials: HALF fails for some alpha in {some}, for every alpha in {allf}')
