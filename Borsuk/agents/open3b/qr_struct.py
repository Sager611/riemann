r"""qr_struct.py - structure of QR solutions (PATCH.md §3, relaxed rule): far points keep quarter or go to colour 4 (= fifth colour);
near points free.  For one rotation, find a solution minimising (#near points not in their own quarter class) + (#far points moved)
via a greedy MaxSAT surrogate (RC2 if small, else assumptions + phases).  Reports how near points are coloured.
Usage: qr_struct.py T beta phi files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T, BETA, PHI = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X); Pc, Wb, Pb = xlib.frame(X, ci)
    b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    far = bn >= BETA; near = ~far; q = (((ba - PHI) % 360) // 90).astype(int)
    A = np.vstack([Pc.T, np.ones(3)]); mu = np.linalg.lstsq(A, np.vstack([(X @ Wb @ Wb.T).T, np.ones(n)]), rcond=None)[0].T
    part = np.argmax(mu, 1); part[ci] = [0, 1, 2]
    E = xlib.far_edges(X, T)
    s = Cadical153()
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    for i in np.flatnonzero(far):
        for c in range(4):
            if c != q[i]: s.add_clause([-var(i, c)])
    # prefer: everyone (non-contact) in its own quarter colour
    s.set_phases([var(i, q[i]) for i in range(n) if i not in ci])
    ok = s.solve(); m = s.get_model(); s.delete()
    col = np.array([[c for c in range(5) if m[var(i, c) - 1] > 0][0] for i in range(n)])
    nn = near.copy(); nn[ci] = False
    print(f'{f.split("/")[-1]}: SAT {ok}; far {far.sum()}: moved to 4: {(far & (col == 4)).sum()}; near non-contacts {nn.sum()}: own quarter {(nn & (col == q)).sum()}, '
          f'colour 4: {(nn & (col == 4)).sum()}, other quarter {(nn & (col != q) & (col != 4)).sum()}; contacts -> {col[ci].tolist()} (their quarters undefined)')
    for k in range(3):
        sel = nn & (part == k)
        if sel.sum(): print(f'   near part {k}: {sel.sum()} pts; |b| range {bn[sel].min():.3f}-{bn[sel].max():.3f}; colour = contact {k} colour: {(col[sel] == col[ci[k]]).sum()}, own quarter: {(col[sel] == q[sel]).sum()}')
