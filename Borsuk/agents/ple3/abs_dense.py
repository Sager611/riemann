import numpy as np, sys
from pysat.solvers import Minisat22, Cadical153
def angd(a, b): d = np.abs(a - b) % 360; return np.minimum(d, 360 - d)
for TC in (77, 90, 100, 110):
    for N in (18, 24, 36):
        phi = np.arange(N) * 360.0 / N + 0.37; cell = np.arange(N) % 3
        D = angd(phi[:, None], phi[None, :]); same = cell[:, None] == cell[None, :]
        E = (same & (D > 120)) | (~same & (D > TC)); np.fill_diagonal(E, False)
        I, J = np.nonzero(np.triu(E, 1)); n = N
        s = Cadical153(); o = lambda i: int(i) + 1; sd = lambda i: int(n + i + 1)
        for i, j in zip(I, J):
            if same[i, j]: s.add_clause([-o(i), -o(j)])
            s.add_clause([o(i), o(j), sd(i), sd(j)]); s.add_clause([o(i), o(j), -sd(i), -sd(j)])
        v2 = s.solve(); s.delete()
        bad = 0
        for al in np.arange(0, 180, 1.0):
            hf = ((phi - al) % 360) < 180; t = Minisat22()
            for i, j in zip(I, J):
                if hf[i] == hf[j]: t.add_clause([o(i), o(j)])
                if same[i, j]: t.add_clause([-o(i), -o(j)])
            bad += int(not t.solve()); t.delete()
        print(f'TC {TC} N {N} (evenly spaced, labels cycling): V2_Q {"SAT" if v2 else "UNSAT"}, HALF UNSAT for {bad}/180 alpha')
