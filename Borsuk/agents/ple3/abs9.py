import numpy as np
from pysat.solvers import Minisat22
pts = {'x': (0, 0), 'a': (0, 150), 'd': (0, 200), 'b': (1, 55), 'c': (1, 291), 'e': (1, 100), 'f': (1, 250), 'g': (2, 350), 'h': (2, 170)}
names = list(pts); cell = np.array([pts[n][0] for n in names]); phi = np.array([pts[n][1] for n in names], float)
def angd(a, b): d = abs(a - b) % 360; return min(d, 360 - d)
spec = [('x','a'),('x','d'),('a','b'),('c','d'),('b','c'),('x','e'),('x','h'),('e','f'),('f','g'),('g','h')]
def test(edges, al=0.0, verbose=False):
    k = {n: i + 1 for i, n in enumerate(names)}
    s = Minisat22()
    for u, v in edges:
        i, j = names.index(u), names.index(v)
        hi = ((phi[i] - al) % 360) < 180; hj = ((phi[j] - al) % 360) < 180
        if hi == hj: s.add_clause([k[u], k[v]])
        if cell[i] == cell[j]: s.add_clause([-k[u], -k[v]])
    ok = s.solve(); s.delete(); return ok
print('spec edges only, alpha 0:', 'SAT' if test(spec) else 'UNSAT')
for TC in (90, 100):
    full = [(names[i], names[j]) for i in range(9) for j in range(i + 1, 9) if (cell[i] == cell[j] and angd(phi[i], phi[j]) > 120) or (cell[i] != cell[j] and angd(phi[i], phi[j]) > TC)]
    print(f'full threshold graph TS 120 TC {TC}: {len(full)} edges; alpha 0:', 'SAT' if test(full) else 'UNSAT', '; #alpha (0..179) UNSAT:', sum(not test(full, a) for a in range(180)))
print('spec only: #alpha UNSAT', sum(not test(spec, a) for a in range(180)))
