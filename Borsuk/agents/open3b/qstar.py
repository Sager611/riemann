"""qstar.py - q*(theta) = probability that, for a uniform random direction d, the cell of the regular simplex fan containing d contains
a direction at angle >= theta from d (open3b; the contact-star constant of UB.md: a contact whose whole theta-sphere lies in X makes its
own cell bad with exactly this probability).  Max angle via the Euclidean projection of -d onto the cell cone (NNLS)."""
import numpy as np
from scipy.optimize import nnls
rng = np.random.default_rng(1)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
N = 600000; d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); cell = np.argmax(d @ V5.T, 1)
gens = [np.array([-V5[j] for j in range(5) if j != k]).T for k in range(5)]     # 4x4 generators of cell k (columns)
mx = np.zeros(N)
for i in range(N):
    G = gens[cell[i]]; lam, res = nnls(G, -d[i]); p = G @ lam
    if np.linalg.norm(p) < 1e-12:      # -d in the polar cone: whole cell within 90 deg of d; max at a generator
        Gn = G / np.linalg.norm(G, axis=0); mx[i] = np.max(np.arccos(np.clip(d[i] @ Gn, -1, 1)))
    else: mx[i] = np.arccos(np.clip(d[i] @ p / np.linalg.norm(p), -1, 1))
for th in (110, 115, 119.8, 120, 121, 125, 130):
    q = np.mean(mx >= np.radians(th)); print(f'q*({th}) = {q:.4f} +- {np.sqrt(q*(1-q)/N):.4f}')
print('max angle from a point to its own cell: max', np.degrees(mx.max()), 'mean', np.degrees(mx.mean()))


