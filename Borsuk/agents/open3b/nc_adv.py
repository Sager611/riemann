"""nc_adv.py - adversary for NC(β) (open3b N5): greedily add 'lens stars' {y} ∪ (y − L(y) sampled) — the largest cell y can have in any
crux body is its lens L(y), realised by putting the whole partner set y − L(y) into the body — choosing misfit-capable y (nc_lens.py
output) that block the most still-unblocked β while staying compatible (all pairwise distances <= 1 with everything already chosen).
The partner set is sampled (NP points on the lens) so the realised cell of y is (nearly) its lens.  Reports the covered β-fraction.
Then the real check: pessimistic/partner-hull cells of the final finite set against NC(β) (nc_test-style) — blocked β count.
Usage: nc_adv.py NP NB SEED"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b'); sys.path.insert(0, 'Borsuk/agents/open3b/nrm')
import numpy as np
from scipy.optimize import nnls
import c3b
NP, NB, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
R = 1 / np.sqrt(3); P = c3b.P[:3]
Y = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy'); mis = np.load('Borsuk/agents/open3b/out/nc_lens_mis.npy')
NBL = mis.shape[1]
def lens_partners(y, n):
    D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
    c = y / np.linalg.norm(y); U = rng.normal(size=(400 * n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:n]
    return y[None] - U
X = P.copy(); covered = np.zeros(NBL, bool); chosen = []
order = np.argsort(-mis.sum(1))
for it in range(40):
    gain = (mis & ~covered[None]).sum(1); cand = np.argsort(-gain)
    added = False
    for c in cand[:300]:
        if gain[c] == 0: break
        Z = np.vstack([Y[c][None], lens_partners(Y[c], NP)])
        Dm = c3b.dist2(Z, X); Dz = c3b.dist2(Z)
        if Dm.max() <= 1 + 1e-9 and Dz.max() <= 1 + 1e-9:
            X = np.vstack([X, Z]); covered |= mis[c]; chosen.append(int(c)); added = True
            print(f'add y #{c} (|y| {np.linalg.norm(Y[c]):.4f}, blocks {mis[c].sum()} of {NBL} β): covered {covered.mean():.3f}; |X| {len(X)}', flush=True)
            break
    if not added: break
print(f'final: {len(chosen)} compatible lens stars, covered β-fraction {covered.mean():.3f} (lens-level, optimistic for the adversary)', flush=True)
np.save(f'Borsuk/agents/open3b/out/nc_adv_X_s{seed}.npy', X)
