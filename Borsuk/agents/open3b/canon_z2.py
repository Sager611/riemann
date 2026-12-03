r"""canon_z2.py - how far is the canonical colouring 'Z2_k u {p_k} -> k' from feasible?  (open3b, patch-extension refocus)
Z2_k(T) = points T-far from both contacts other than p_k.  MaxSAT (RC2): 5-colourings of G_T(X) with contacts -> 0,1,2 maximising the
number of Z2 points with their own contact colour; prints the deviating points and the composition of the classes (b-angles).
Usage: canon_z2.py T files..."""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.formula import WCNF
from pysat.examples.rc2 import RC2
import c3b
T = float(sys.argv[1]); R = 1 / np.sqrt(3)
def load(f):
    if f.endswith('.txt'): return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts(X):
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < 1e-6)
    for a, b, c in itertools.combinations(S[:400], 3):
        if all(abs(np.linalg.norm(X[i] - X[j]) - 1) < 1e-6 for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < 1e-6:
            return [a, b, c]
def var(i, c): return int(5 * int(i) + int(c) + 1)
for f in sys.argv[2:]:
    X = load(f); n = len(X); ci = contacts(X); Pc = X[ci]
    Wb = np.linalg.qr(Pc[:2].T)[0]; Pb = np.linalg.svd(np.eye(4) - Wb @ Wb.T)[0][:, :2]
    b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    D = np.sqrt(np.maximum(c3b.dist2(X), 0)); dc = np.sqrt(np.maximum(c3b.dist2(X, Pc), 0)); far = dc >= T - 1e-12
    w = WCNF()
    for i in range(n):
        w.append([var(i, c) for c in range(5)])
        for c1, c2 in itertools.combinations(range(5), 2): w.append([-var(i, c1), -var(i, c2)])
    for i, j in np.argwhere(np.triu(D >= T - 1e-12, 1)):
        for c in range(5): w.append([-var(i, c), -var(j, c)])
    for k in range(3): w.append([var(ci[k], k)])
    z2 = {i: k for i in range(n) if i not in ci for k in range(3) if far[i].sum() == 2 and not far[i, k]}
    for i, k in z2.items(): w.append([var(i, k)], weight=1)
    with RC2(w) as rc:
        m = rc.compute()
        if m is None: print(f'{f}: not 5-colourable at T {T}'); continue
        col = np.array([[c for c in range(5) if m[var(i, c) - 1] > 0][0] for i in range(n)])
    dev = [i for i, k in z2.items() if col[i] != k]
    kind = lambda i: 'C' if i in ci else ('Z2_' + str([k for k in range(3) if not far[i, k]][0]) if far[i].sum() == 2 else ('Z1' if far[i].sum() == 1 else 'Z0'))
    print(f'== {f.split("/")[-1]} n {n} T {T}: Z2 points {len(z2)}, min deviating {len(dev)}: ' + ', '.join(f'{i}({kind(i)},|b| {bn[i]:.2f}, ang {ba[i]:.0f} -> {col[i]})' for i in dev))
    for c in range(5):
        S = np.flatnonzero(col == c); kinds = {}
        if len(S) == 0: print(f'   class {c}: empty'); continue
        for i in S: kinds[kind(i)[:2]] = kinds.get(kind(i)[:2], 0) + 1
        big = S[bn[S] > 0.3]
        print(f'   class {c}: {len(S)} pts {kinds}; diam {D[np.ix_(S, S)].max():.4f}; b-angles of |b|>0.3 points: {np.sort(np.round(ba[big])).astype(int).tolist()}')
