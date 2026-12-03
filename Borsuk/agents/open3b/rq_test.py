r"""rq_test.py - 'Theorem R with margin' patch-extension test (open3b, PATCH.md).  Far points F = {|b| >= beta} are coloured by the
closed quarter of b (rotation phi) — robust Lemma Q makes each quarter T-independent — and may only be MOVED to the fifth colour;
the patch N = {|b| < beta} (contains the contacts) takes any colour.  For each phi on a grid: SAT of G_T(X) with these lists.
Usage: rq_test.py T beta STEP files...   (STEP in degrees; quarters [phi + 90i, phi + 90(i+1)), colour 4 = fifth)"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
import xlib
T, BETA, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
import os; NOMOVE = os.environ.get('NOMOVE') == '1'          # QR0: far points keep their quarter colour exactly (no move to colour 5)
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: print(f'{f}: no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci)
    # orient W so that the contacts sit at the standard angles is irrelevant here; only the b-plane frame matters (rotation scanned)
    b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    far = bn >= BETA; E = xlib.far_edges(X, T)
    s = Cadical153()
    for i in range(n): s.add_clause([var(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-var(i, c), -var(j, c)])
    ok_any = s.solve()
    good = []
    for phi in np.arange(0, 90, STEP):
        q = (((ba - phi) % 360) // 90).astype(int)
        ass = []
        for i in np.flatnonzero(far):
            ass += [-var(i, c) for c in range(5 if NOMOVE else 4) if c != q[i]]
        if s.solve(assumptions=ass): good.append(phi)
    s.delete()
    print(f'{f.split("/")[-1]:40s} n {n:5d} T {T} beta {BETA}{" NOMOVE" if NOMOVE else ""}: far {far.sum():4d}, near {n - far.sum():4d}; 5-colourable {ok_any}; '
          f'quarter-extension works for {len(good)}/{len(np.arange(0, 90, STEP))} rotations' + (f' (e.g. phi = {good[0]:.1f})' if good else ''), flush=True)
