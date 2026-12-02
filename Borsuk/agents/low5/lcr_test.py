"""lcr_test.py — lens-cap recolouring rule LCR(g, kappa), sampled evaluation (agent low5). NUMERICAL (sampling; lower bound).
Rule: x in Omega5; pair score s_ab(x) = <x, (p_a + p_b)/R>/... (normalised directions). If min_ab s_ab(x) <= -kappa, x goes to colour
g(ab*) (ab* = argmin, g(ab) in the complement of {a,b}); otherwise to its nearest contact."""
import numpy as np, sys, json, itertools
sys.path.insert(0, '.')
V = list(itertools.combinations(range(5), 2))
E = [(i, j) for i in range(10) for j in range(i + 1, 10) if not set(V[i]) & set(V[j])]
def list_colourings():
    lists = [sorted(set(range(5)) - set(v)) for v in V]
    return [c for c in itertools.product(*lists) if all(c[i] != c[j] for i, j in E)]
def boundary_samples(P, r, n, rng):
    U = rng.normal(size=(n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    # t* = min(R, min_a positive root of |t u - p_a|^2 = 1)
    R = np.sqrt(r); t = np.full(n, R)
    for p in P:
        b = U @ p; c = r - 1.0          # t^2 - 2 b t + (r - 1) = 0 -> t = b + sqrt(b^2 + 1 - r)
        t = np.minimum(t, b + np.sqrt(b * b + 1 - r))
    return U * t[:, None]
def assign(X, P, g, kappa):
    Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
    S = np.stack([X @ (Ph[a] + Ph[b]) for a, b in V], 1)       # (n, 10)
    ab = np.argmin(S, 1); mins = S[np.arange(len(X)), ab]
    vor = np.argmax(X @ P.T, 1)                                   # nearest contact (equal norms)
    col = np.where(mins <= -kappa, np.array(g)[ab], vor)
    return col
def max_same(X, col, thr=0.97):
    best = (0, None)
    for c in range(5):
        Y = X[col == c]
        for s in range(0, len(Y), 2000):
            D = ((Y[s:s + 2000, None, :] - Y[None, :, :]) ** 2).sum(2)
            i, j = np.unravel_index(np.argmax(D), D.shape)
            if D[i, j] > best[0]: best = (D[i, j], (c, Y[s + i], Y[j]))
    return np.sqrt(best[0]), best[1]
if __name__ == '__main__':
    J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = J['r']; rng = np.random.default_rng(1)
    X = boundary_samples(P, r, int(sys.argv[2]) if len(sys.argv) > 2 else 12000, rng)
    cols = list_colourings(); print('list colourings', len(cols))
    col0 = np.argmax(X @ P.T, 1); print('contact cells (sampled):', round(max_same(X, col0)[0], 4))
    res = []
    for kappa in [0.0, 0.2, 0.4, 0.6]:
        vals = []
        for gi in range(0, len(cols), 97):
            v, _ = max_same(X, assign(X, P, cols[gi], kappa)); vals.append((v, gi))
        vals.sort(); res.append((kappa, vals[0]))
        print('kappa', kappa, 'best g', vals[0], 'median', round(vals[len(vals)//2][0], 4), flush=True)
