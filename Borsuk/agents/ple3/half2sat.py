r"""half2sat.py - (NUMERICAL) test of the half-plane rule HALF(alpha): unconflicted patch points (no same-closed-cell T-far patch
partner) take their own colour; conflicted points Q are split: O (own colour) and Q \ O coloured 3 / 4 by the b-half-plane
[alpha, alpha+180) / rest.  O must cover every Q-edge inside a half-plane (F_alpha) and contain no same-cell edge: a 2-SAT per alpha.
Reports the fraction of valid alpha on a 0.5 deg grid, plus PLE / V2 SAT.  usage: half2sat.py files..."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
from pysat.solvers import Minisat22
def two_sat(S, alpha):
    Q = S.Q; k = {int(q): t + 1 for t, q in enumerate(Q)}
    half = ((S.phi - alpha) % 360) < 180
    s = Minisat22()
    sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1))
    for a, b in zip(I, J):
        x, y = int(Q[a]), int(Q[b])
        if half[x] == half[y]: s.add_clause([k[x], k[y]])
        if S.same[x, y]: s.add_clause([-k[x], -k[y]])
    ok = s.solve(); s.delete(); return ok
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z)
    ple = plelib.ple_sat(S) is not None
    nq = len(S.Q)
    if nq == 0:
        print(f'{os.path.basename(f):40s} r {S.r:.4f} n {S.n} patch {len(S.pidx)} Q 0: HALF valid 360/360 (no conflicts); PLE {ple}', flush=True); continue
    grid = np.arange(0, 180, 0.5); val = [two_sat(S, a) for a in grid]
    sub = S.far[np.ix_(S.Q, S.Q)]
    print(f'{os.path.basename(f):40s} r {S.r:.4f} n {S.n} patch {len(S.pidx)} Q {nq} Q-edges {int(np.triu(sub,1).sum())} same {int(np.triu(sub & S.same[np.ix_(S.Q,S.Q)],1).sum())}: '
          f'HALF valid {sum(val)}/{len(grid)}; PLE {ple}; ext_bad {S.ext_bad}', flush=True)
