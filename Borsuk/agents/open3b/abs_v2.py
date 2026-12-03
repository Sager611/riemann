r"""abs_v2.py - abstract V2 obstructions ("chromatic excess first", review 0413): points = (b-angle phi on a grid, cell in {0,1,2});
G = ALL edges allowed by the certified/numerical angle facts at r = 1/3: cross-cell iff b-angle distance > 90 deg (U2), same-cell iff
>= SAME deg (G1: 119.7).  Lists {cell, 3, 4}.  Random search for small non-colourable instances, then greedy vertex deletion to a
minimal obstruction.  Usage: abs_v2.py N STEP SAME TRIALS SEED"""
import sys, itertools
import numpy as np
from pysat.solvers import Cadical153
N, STEP, SAME, TRIALS, SEED = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(SEED)
def edges(pts):
    E = []
    for i, j in itertools.combinations(range(len(pts)), 2):
        d = abs(pts[i][0] - pts[j][0]) % 360; d = min(d, 360 - d)
        if (pts[i][1] != pts[j][1] and d > 90) or (pts[i][1] == pts[j][1] and d >= SAME): E.append((i, j))
    return E
def colourable(pts):
    s = Cadical153(); V = lambda i, c: 5 * i + c + 1
    for i, (ph, k) in enumerate(pts):
        al = [k, 3, 4]; s.add_clause([V(i, c) for c in al])
        for c in range(5):
            if c not in al: s.add_clause([-V(i, c)])
    for i, j in edges(pts):
        for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    ok = s.solve(); s.delete(); return ok
found = 0
for t in range(TRIALS):
    pts = [(float(rng.integers(0, int(360 / STEP)) * STEP), int(rng.integers(0, 3))) for _ in range(N)]
    pts = list(dict.fromkeys(pts))
    if colourable(pts): continue
    core = list(pts)
    for p in list(core):
        q = [x for x in core if x != p]
        if not colourable(q): core = q
    found += 1
    print(f'obstruction ({len(core)} points): {sorted(core)}; edges {len(edges(core))}', flush=True)
    if found >= 5: break
print('trials', t + 1, 'obstructions found', found)
