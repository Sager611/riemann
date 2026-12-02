"""sph_cap.py - spherical crux geometry (open3b): (1) diameter of (simplex cell) cap cap(w, rho) for w a vertex shared by 4 cells;
(2) circumradius on S^3 of direction sets; (3) can the regular 5-simplex vertices be made admissible with the contacts?"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
rng = np.random.default_rng(3)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
w = -V5[0]                      # common vertex of cells 1..4; cell 0 is centred at -w
def cellid(Y): return np.argmax(Y @ V5.T, 1)
# (1) max angle between two points of cell 1 within cap(w, rho)
N = 400000
Y = rng.normal(size=(N, 4)); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
c = cellid(Y)
for rho in (90, 95, 100, 104, 104.4):
    S = Y[(c == 1) & (Y @ w >= np.cos(np.radians(rho)))]
    if len(S) > 6000: S = S[rng.choice(len(S), 6000, replace=False)]
    G = S @ S.T; i, j = np.unravel_index(np.argmin(G), G.shape)
    # local refinement: maximise angle for the pair within constraints by projected random search
    x, y = S[i].copy(), S[j].copy(); best = G[i, j]
    for it in range(20000):
        s = 0.02 * (0.9995 ** it)
        x2 = x + s * rng.normal(size=4); x2 /= np.linalg.norm(x2); y2 = y + s * rng.normal(size=4); y2 /= np.linalg.norm(y2)
        if cellid(x2[None])[0] == 1 and cellid(y2[None])[0] == 1 and x2 @ w >= np.cos(np.radians(rho)) and y2 @ w >= np.cos(np.radians(rho)) and x2 @ y2 < best:
            x, y, best = x2, y2, x2 @ y2
    print(f'rho {rho}: max angle in cell∩cap = {np.degrees(np.arccos(best)):.2f} deg  (chord at R: {2 * c3b.R * np.sin(np.arccos(best) / 2):.4f})', flush=True)
# (3) regular simplex + contacts admissible?  maximise min_{k,j} <p_k^, Q v_j> over Q
Ph = c3b.P / c3b.R
from scipy.linalg import expm
iu = np.triu_indices(4, 1)
def mat(p):
    A = np.zeros((4, 4)); A[iu] = p; A = A - A.T; return expm(A)
best = -9
for s in range(200):
    r = minimize(lambda p: -np.min(Ph @ (V5 @ mat(p).T).T), rng.normal(size=6) * 2, method='Nelder-Mead', options={'maxiter': 3000})
    best = max(best, -r.fun)
print('simplex + contacts: max over Q of min <p^_k, Q v_j> =', round(best, 4), '(admissible iff >= -1/2)')

