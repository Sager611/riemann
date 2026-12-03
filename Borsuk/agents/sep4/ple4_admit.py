"""ple4_admit.py (agent sep4): PLE4 admission on the exact Open4 sets with REGULAR contacts (weights 1/4): slab |t| <= beta0 + 1e-4
frozen by nearest contact, caps list-coloured (SAT).  Reports PLE4 at T = 0.99 / 0.97 and its value (least t at which PLE4 colours the
set, beta = beta0(t) + 1e-4) next to val_COL.  numerical (float graphs of exact sets)."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S


def ple4_test(X, T, pairs):
    m = 4; P = X[:4]; r = float((P[0] ** 2).sum()); beta = np.sqrt(max(r - T * T / 4, 0)) + 1e-4
    N = np.linalg.svd(P)[2][3]; t = X @ N
    I, J, d = pairs; sel = d >= T - 1e-12; I, J = I[sel], J[sel]
    L, cl, k = S.sep4_lists(X, m, T, 0.0)
    for u in range(m, len(X)):
        if abs(t[u]) <= beta:
            L[u] = [int(np.argmax(X[u] @ P.T))]
    keep = (I >= m) & (J >= m)
    return S.list_colour(list(range(m, len(X))), zip(I[keep], J[keep]), L) is not None


for B in S.load_open4(include_big=False):
    X = B['Xf']; lam = S.weights(X[:4])
    if not np.allclose(lam, 0.25, atol=1e-6):
        continue
    pairs = S.far_pairs(X, 0.84)
    rec = dict(name=B['name'], r=round(B['rf'], 4), n=len(X), PLE4_099=ple4_test(X, 0.99, pairs), PLE4_097=ple4_test(X, 0.97, pairs))
    rec['val_PLE4'] = round(S.value(lambda t: ple4_test(X, t, pairs), lo=0.84), 4)
    rec['val_COL'] = round(S.value(lambda t: S.col_test(X, t, pairs), lo=0.84), 4)
    print(json.dumps(rec), flush=True)
