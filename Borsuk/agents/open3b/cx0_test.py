r"""cx0_test.py - Claim CX0(T): the canonical colouring of the forced patch (contacts p_k -> k, Z2_k(T) -> k, where Z2_k(T) = points
T-far from both other contacts) extends to a 5-colouring of G_T(X).  Reports per set: colourable with contacts fixed (SAT1), canonical
extension (SAT2), and if SAT1 but not SAT2 the minimum number of deviating Z2 points (RC2, n <= 600).  Usage: cx0_test.py T files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T = float(sys.argv[1])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[2:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    E = xlib.far_edges(X, T); Pc = X[ci]
    dc2 = ((X[:, None, :] - Pc[None]) ** 2).sum(-1); far = dc2 >= T * T - 1e-12
    z2 = [(i, k) for i in range(n) if i not in ci and far[i].sum() == 2 for k in range(3) if not far[i, k]]
    s = Cadical153()
    for i in range(n):
        s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    for k in range(3): s.add_clause([var(ci[k], k)])
    ok1 = s.solve(); ok2 = s.solve(assumptions=[var(i, k) for i, k in z2]) if ok1 else False
    msg = ''
    if ok1 and not ok2 and n <= 600:
        from pysat.formula import WCNF
        from pysat.examples.rc2 import RC2
        w = WCNF()
        for i in range(n): w.append([var(i, c) for c in range(5)])
        for i, j in E:
            for c in range(5): w.append([-var(i, c), -var(j, c)])
        for k in range(3): w.append([var(ci[k], k)])
        for i, k in z2: w.append([var(i, k)], weight=1)
        with RC2(w) as rc:
            m = rc.compute(); msg = f'; min deviations {rc.cost}'
    s.delete()
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T}: |E| {len(E):7d}, |Z2| {len(z2):4d}, 5-colourable {ok1}, canonical Z2 extends {ok2}{msg}', flush=True)
