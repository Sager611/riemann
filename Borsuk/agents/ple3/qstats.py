r"""qstats.py - (NUMERICAL) statistics of Q-edges (Q = conflicted patch points) by type and b-angle; checks the canonical arc rule
ARC(alpha): O = Q-points with b-angle in [alpha-60, alpha+60) (own colour), [alpha+60, alpha+180) -> 3, [alpha+180, alpha+300) -> 4.
usage: qstats.py files..."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q
    if len(Q) == 0: print(f'{os.path.basename(f):36s} Q empty'); continue
    sub = np.triu(S.far[np.ix_(Q, Q)], 1); I, J = np.nonzero(sub)
    d = np.abs(S.phi[Q[I]] - S.phi[Q[J]]) % 360; d = np.minimum(d, 360 - d)
    same = S.same[Q[I], Q[J]]
    cross_small = (~same) & (d < 120)
    # ARC rule validity over alpha grid
    val = 0
    for a in np.arange(0, 360, 1.0):
        rel = (S.phi[Q] - a + 60) % 360   # 0..120 -> O, 120..240 -> 3, 240..360 -> 4
        cls = np.where(rel < 120, 0, np.where(rel < 240, 3, 4))
        ci, cj = cls[I], cls[J]
        bad = ((ci == cj) & (ci > 0)) | ((ci == 0) & (cj == 0) & same)
        val += int(not bad.any())
    print(f'{os.path.basename(f):36s} r {S.r:.4f} Q {len(Q):4d} Q-edges {len(I):5d}: same {int(same.sum()):5d} (min d {d[same].min() if same.any() else 0:6.2f}) '
          f'cross {int((~same).sum()):4d} (min d {d[~same].min() if (~same).any() else 0:6.2f}, <120: {int(cross_small.sum())}); ARC valid {val}/360', flush=True)
