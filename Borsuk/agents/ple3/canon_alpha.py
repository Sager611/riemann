r"""canon_alpha.py - (NUMERICAL) is ARC(alpha) valid for canonical alphas derived from the set: alpha = phi_m + off where m = the patch
point (or Q-point) with maximal |b|, off in {0, 60, 120, 180, 240, 300}?  Also HALF.  usage: canon_alpha.py files..."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import plelib
def arc_ok(S, al):
    Q = S.Q; sub = S.far[np.ix_(Q, Q)]; I, J = np.nonzero(np.triu(sub, 1)); I, J = Q[I], Q[J]
    rel = lambda i: (S.phi[i] - al + 60) % 360
    ci = np.where(rel(I) < 120, 0, np.where(rel(I) < 240, 3, 4)); cj = np.where(rel(J) < 120, 0, np.where(rel(J) < 240, 3, 4))
    bad = ((ci == cj) & (ci > 0)) | ((ci == 0) & (cj == 0) & S.same[I, J])
    return not bad.any()
for f in sys.argv[1:]:
    Z = plelib.frame(plelib.load(f)); S = plelib.Setup(Z)
    if len(S.Q) == 0: continue
    m_all = S.pidx[np.argmax(S.bn[S.pidx])]; m_q = S.Q[np.argmax(S.bn[S.Q])]
    res = []
    for m in (m_all, m_q):
        res.append(''.join('1' if arc_ok(S, S.phi[m] + off) else '0' for off in (0, 60, 120, 180, 240, 300)))
    tot = sum(arc_ok(S, a) for a in np.arange(0, 360, 1.0))
    print(f'{os.path.basename(f):44s} ARC valid {tot}/360; canonical (top patch pt) offs 0..300: {res[0]}  (top Q pt): {res[1]}')
