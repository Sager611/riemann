#!/usr/bin/env python3
"""Sanity check for Corollary S1 (agent n8): for random S3-invariant convex K (convex hull of the S3-orbit of random points of Pi),
W_K's diametral pairs (computed from the eigenvalue formula |lam_dec - mu_inc| = diam K on aligned frames) satisfy H_top or H_bot,
and random pairs of W_K never exceed diam K.  Prints counts."""
import numpy as np, itertools
rng = np.random.default_rng(5)
perms = list(itertools.permutations(range(3)))
def herm(U, lam): return (U * lam) @ U.conj().T
def rand_unitary():
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Q, R = np.linalg.qr(A); return Q * (np.diag(R) / np.abs(np.diag(R)))
bad = 0; both_fail = 0; trials = 0; exceed = 0
for t in range(300):
    pts = rng.normal(size=(int(rng.integers(1, 4)), 3)); pts = pts - pts.mean(1, keepdims=True) + 1 / 3
    K = np.array([p[list(s)] for p in pts for s in perms])      # S3-orbit, K = conv
    Dm = np.max(np.linalg.norm(K[:, None] - K[None], axis=2))
    # diametral pairs of K are among vertex pairs (polygon): find them
    pairs = [(a, b) for a in range(len(K)) for b in range(len(K)) if abs(np.linalg.norm(K[a] - K[b]) - Dm) < 1e-12]
    ht = hb = True
    for a, b in pairs:
        lam = K[a]; mu = K[b]
        if not (np.all(np.diff(lam) <= 1e-12) and np.all(np.diff(mu) >= -1e-12)): continue   # lam decreasing, mu increasing
        top_l = set(np.nonzero(np.abs(lam - lam.max()) < 1e-12)[0]); top_m = set(np.nonzero(np.abs(mu - mu.max()) < 1e-12)[0])
        bot_l = set(np.nonzero(np.abs(lam - lam.min()) < 1e-12)[0]); bot_m = set(np.nonzero(np.abs(mu - mu.min()) < 1e-12)[0])
        if top_l & top_m: ht = False
        if bot_l & bot_m: hb = False
    trials += 1; both_fail += (not ht and not hb)
    # random matrices with spectra in K: distance never exceeds Dm
    for r in range(20):
        w1 = rng.dirichlet(np.ones(len(K))); w2 = rng.dirichlet(np.ones(len(K)))
        z1 = herm(rand_unitary(), w1 @ K); z2 = herm(rand_unitary(), w2 @ K)
        exceed += np.linalg.norm(z1 - z2) > Dm + 1e-9
print({'K_trials': trials, 'both_H_top_and_H_bot_fail': both_fail, 'random_pairs_exceeding_diamK': int(exceed)})
