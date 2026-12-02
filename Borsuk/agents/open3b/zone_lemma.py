"""zone_lemma.py - far pairs inside one central-fan cell C_0 ∩ B(0,R): how far (in angle) can an endpoint be from the nearest edge
of the cell's spherical tetrahedron?  (open3b; numerical exploration for a zone lemma)  Usage: zone_lemma.py T N"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
T, N = float(sys.argv[1]), int(sys.argv[2]); R = c3b.R; rng = np.random.default_rng(0)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
W = -V5[1:]                      # vertices of cell 0's spherical tetrahedron (directions -v_j, j=1..4)
edges = [(a, b) for a in range(4) for b in range(a + 1, 4)]
def edge_dist(u):
    """angle from unit u to the great-circle arc between W[a], W[b] (min over the 6 edges); returns (angle, edge index)"""
    best = (9, -1)
    for e, (a, b) in enumerate(edges):
        A, B = W[a], W[b]; n = np.linalg.norm
        # project u onto plane span(A,B); if projection direction lies within the arc, angle = angle(u, proj); else min endpoint angle
        G = np.array([[1, A @ B], [A @ B, 1]]); co = np.linalg.solve(G, np.array([u @ A, u @ B]))
        p = co[0] * A + co[1] * B
        if co[0] >= 0 and co[1] >= 0 and n(p) > 1e-12: ang = np.arccos(np.clip(u @ p / n(p), -1, 1))
        else: ang = min(np.arccos(np.clip(u @ A, -1, 1)), np.arccos(np.clip(u @ B, -1, 1)))
        if ang < best[0]: best = (ang, e)
    return best
def incell(x): s = x @ V5.T; return np.argmax(s) == 0
# sample far pairs: random points in cell∩ball near the sphere, then partner search
worst = 0; cnt = 0; pairs = []
X = rng.normal(size=(N, 4)); X /= np.linalg.norm(X, axis=1, keepdims=True); X *= (R * rng.uniform(0.88, 1.0, N))[:, None]
X = X[np.argmax(X @ V5.T, 1) == 0]
D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T, 1))
print('cell samples', len(X), 'far pairs', len(I))
ea = np.array([edge_dist(x / np.linalg.norm(x)) for x in X])
if len(I):
    mx = 0; opp = 0
    for i, j in zip(I, J):
        di, ei = ea[i]; dj, ej = ea[j]; mx = max(mx, di, dj)
        a1 = set(edges[int(ei)]); a2 = set(edges[int(ej)]); opp += (len(a1 & a2) == 0)
    print(f'T={T}: max endpoint angle to nearest edge {np.degrees(mx):.2f} deg; fraction of far pairs whose nearest edges are opposite {opp/len(I):.3f}')
    r = np.sqrt(np.sum(X[np.r_[I, J]] ** 2, 1)); print('min endpoint radius', r.min(), 'R', R)


