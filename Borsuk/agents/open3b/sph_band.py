"""sph_band.py - is there a FIXED 5-colouring of the spherical crux S_R cap Omega_3 with margin? (open3b)
Band graph: pairs with T <= |x-y| <= 1.  Usage: sph_band.py T N SEED [frame]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
T, N, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); frame = len(sys.argv) > 4
rng = np.random.default_rng(seed)
pts = []
while sum(len(p) for p in pts) < N:
    d = rng.normal(size=(4 * N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); Z = d * c3b.R
    ok = np.all(c3b.Acoords(Z) >= 0, 1)
    if frame: ok &= (np.abs(Z[:, 2]) <= 0.5) & (Z[:, 3] <= 0.5)
    pts.append(Z[ok])
Z = np.vstack(pts)[:N]; X = np.vstack([c3b.P, Z])
D2 = c3b.dist2(X)
E = np.argwhere(np.triu((D2 >= T * T - 1e-12) & (D2 <= 1 + 1e-12), 1)); del D2
print('N', len(X), 'band edges', len(E), flush=True)
col = c3b.sat_colour(len(X), E, 5, fix={0: 0, 1: 1, 2: 2})
print('T', T, 'N', N, 'frame', frame, 'COLOURABLE' if col is not None else 'UNSAT', flush=True)
if col is not None: np.save(f'Borsuk/agents/open3b/out/sphband_{T}_{N}_s{seed}.npy', np.c_[X, col])

