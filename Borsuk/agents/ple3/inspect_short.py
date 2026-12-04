r"""inspect_short.py - (NUMERICAL) list the short Q-edges (conflicted cross pairs with b-angle < 120) of a set with their partners
(same-closed-cell T-far patch partners), positions and lists.  usage: inspect_short.py file"""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
f = sys.argv[1]; Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z); Q = S.Q
print(f'{os.path.basename(f)}: r {S.r:.4f} n {S.n} patch {len(S.pidx)} |Q| {len(Q)} contacts u {np.round(S.P, 3).tolist()}')
def desc(i):
    u = S.u[i]; return (f'#{i} cells {np.flatnonzero(S.closed[i]).tolist()} thick {np.flatnonzero(S.thick[i]).tolist()} u=({u[0]:+.3f},{u[1]:+.3f}) |u|={np.hypot(*u):.3f} '
                        f'|b|={S.bn[i]:.3f} phi={S.phi[i]:6.1f} |x|^2={S.Z[i]@S.Z[i]:.4f} L={sorted(S.L.get(int(i), []))}')
sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1))
for a, b in zip(I, J):
    x, y = Q[a], Q[b]
    d = abs(S.phi[x] - S.phi[y]) % 360; d = min(d, 360 - d)
    if S.same[x, y] or d >= 120: continue
    print(f'SHORT d={d:.1f}  dist={math.sqrt(S.D2[x, y]):.5f}')
    for v in (x, y):
        print('   ', desc(v))
        parts = [int(w) for w in S.pidx if S.far[v, w] and S.same[v, w]]
        for w in parts: print('       partner', desc(w))
