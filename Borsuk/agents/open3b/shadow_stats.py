r"""shadow_stats.py - b-angle structure of the forbidden sets B_k = {patch x : x T-far from a near point of Voronoi colour k (contacts
included)} (PATCH.md §8).  For each k: |B_k|, the largest empty arc of A_k = b-angles(B_k); for k != k': |B_k ∩ B_k'|; triple count;
and whether A_k ∪ A_k' fits in a closed semicircle.  Usage: shadow_stats.py T BP files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BP = float(sys.argv[1]), float(sys.argv[2])
def maxgap(a):
    if len(a) == 0: return 360.0
    a = np.sort(np.asarray(a) % 360); g = np.diff(np.r_[a, a[0] + 360]); return float(g.max())
for f in sys.argv[3:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci is None or len(ci) < 3: print(f, 'no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP); N = ~P
    E = xlib.far_edges(X, T)
    F = {int(i): set() for i in np.flatnonzero(P)}
    for i, j in E:
        if P[i] and N[j]: F[int(i)].add(int(vor[j]))
        if P[j] and N[i]: F[int(j)].add(int(vor[i]))
    B = [[i for i, s in F.items() if k in s] for k in range(3)]
    gaps = [round(maxgap(ba[B[k]]), 1) for k in range(3)]
    pair = {f'{k}{l}': len(set(B[k]) & set(B[l])) for k in range(3) for l in range(k + 1, 3)}
    trip = sum(1 for s in F.values() if len(s) == 3)
    semi = {f'{k}{l}': round(maxgap(np.r_[ba[B[k]], ba[B[l]]]), 1) for k in range(3) for l in range(k + 1, 3)}
    print(f'{f.split("/")[-1]:36s} patch {int(P.sum()):4d} |B_k| {[len(x) for x in B]} max-gap(A_k) {gaps} |B_k∩B_l| {pair} triple {trip} '
          f'max-gap(A_k ∪ A_l) {semi}', flush=True)
