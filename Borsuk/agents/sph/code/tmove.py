"""T-move test: for a directed edge (q,p), neighbours y of q (y != p, not special) with no neighbour in B5 = X cap open
cap(m, theta/2) can be moved to colour 5 (together with B5 and p) when they lie in q's quarter, provided they are pairwise
non-adjacent and not adjacent to p (checked).  Compare: plain edge good (all directions miss a quarter) vs T-good
(directions of the 'bad' neighbours miss a quarter).  Usage: tmove.py FILES..."""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import nrm
from edgeplane import frame
def maxgap(angs):
    if len(angs) == 0: return 360.0
    a = np.sort(np.asarray(angs) % 360); return float(np.max(np.diff(np.r_[a, a[0] + 360])))
for f in sys.argv[1:]:
    X = nrm(np.load(f)); keep = []
    for k in range(len(X)):
        if all(X[k] @ X[j] < 1 - 1e-9 for j in keep): keep.append(k)
    X = X[keep]; G = X @ X.T; np.fill_diagonal(G, 2); t = G.min(); n = len(X); th = np.arccos(t)
    A = np.abs(X @ X.T - t) < 1e-7; np.fill_diagonal(A, False); h0 = np.cos(th / 2)
    plain = tgood = tot = 0
    for q in range(n):
        for p in np.flatnonzero(A[q]):
            m = nrm(X[p] + X[q]); B5 = set(np.flatnonzero(X @ m > h0 + 1e-9)); e1, e2 = frame(X[p], X[q])
            ys = [y for y in np.flatnonzero(A[q]) if y != p and np.hypot(X[y] @ e1, X[y] @ e2) > 1e-9]
            ang = {y: np.degrees(np.arctan2(X[y] @ e2, X[y] @ e1)) for y in ys}
            tot += 1; g = maxgap([ang[y] for y in ys]) > 90 + 1e-7; plain += g
            bad = [y for y in ys if any(A[y, z] for z in B5) or A[y, p]]
            # movable set must be independent among itself: same quarter guarantees it (Lemma 2), so only bad ones matter
            tgood += (maxgap([ang[y] for y in bad]) > 90 + 1e-7)
    print(json.dumps({'f': f.split('/')[-1], 'n': n, 'theta': round(float(np.degrees(th)), 3), 'dir_edges': tot, 'plain_good': plain, 'T_good': tgood}), flush=True)
