#!/usr/bin/env python3
"""cex4: E_1 of the convex admissible 'lens' sets  X_c = contacts ∪ (B(c, 1/2) ∩ Omega_3)  at r = 1/3 (R^2 = 1/3),
Omega_3 = B(0, R) ∩ B(p,1) ∩ B(q,1) ∩ B(r,1).  X_c ⊂ B(c, 1/2) ∪ contacts has diameter 1; its diametral pairs are the antipodal pairs
(x, 2c - x) of S(c, 1/2) with both ends in Omega_3 (a 3-parameter family when |c|^2 < 1/12) and contact pairs (p_k, y), |y - p_k| = 1.
c = -sqrt(1/12) p^ gives the contact star's cap (plus the lens interior).  Pairs are sampled exactly (distance 1 by construction);
E_1 = expected number of cells holding a sampled pair (a lower estimate of the continuum value).
Usage: lens_family.py H DIR NPAIR NFAN SEED      DIR in {-p, pi, mid, rand} (direction of c), H = |c|"""
import sys, numpy as np
H, DIR, NP_, NF, SEED = float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); rng = np.random.default_rng(SEED)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
d = {'-p': -CT[0] / R, 'pi': np.array([0, 0, 1.0, 0]), 'mid': (-CT[0] / R + np.array([0, 0, 1.0, 0])) / np.sqrt(2)}.get(DIR)
if d is None: d = rng.normal(size=4); d /= np.linalg.norm(d)
c = H * d
def inO(P, tol=1e-12): return ((P * P).sum(1) <= R * R + tol) & (((P[:, None] - CT[None]) ** 2).sum(2) <= 1 + tol).all(1)
# antipodal pairs through c
pairs = []; need = NP_; tries = 0
while need > 0 and tries < 400:
    tries += 1; U = rng.normal(size=(20000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); X = c + 0.5 * U; Y = c - 0.5 * U
    ok = inO(X) & inO(Y); pairs.append(np.stack([X[ok], Y[ok]], 1)); need -= ok.sum()
AP = np.vstack(pairs)[:NP_] if pairs else np.zeros((0, 2, 4))
# contact pairs: y in B(c,1/2) ∩ Omega_3 with |y - p_k| = 1
CP = []
for k in range(3):
    got = 0; tries = 0
    while got < NP_ // 3 and tries < 400:
        tries += 1; U = rng.normal(size=(20000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Yk = CT[k] + U
        ok = inO(Yk) & (((Yk - c) ** 2).sum(1) <= 0.25 + 1e-12)
        if ok.any(): CP.append(np.stack([np.repeat(CT[k][None], ok.sum(), 0), Yk[ok]], 1)); got += ok.sum()
CP = np.vstack(CP) if CP else np.zeros((0, 2, 4))
PR = np.vstack([AP, CP, np.array([[CT[i], CT[j]] for i in range(3) for j in range(i + 1, 3)])])
def haar():
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))
tot = 0; totA = 0; totC = 0
for f in range(NF):
    U = V5 @ haar().T; a = np.argmax(PR[:, 0] @ U.T, 1); b = np.argmax(PR[:, 1] @ U.T, 1); m = a == b
    tot += len(np.unique(a[m]))
    mA = m[:len(AP)]; totA += len(np.unique(a[:len(AP)][mA])); mC = m[len(AP):]; totC += len(np.unique(a[len(AP):][mC]))
rad = np.linalg.norm(AP.reshape(-1, 4), axis=1) if len(AP) else np.zeros(1)
print('H %.4f dir %s  antipodal pairs %d (radii %.3f-%.3f)  contact pairs %d  E_1 %.4f (antipodal-only %.4f, contact-only %.4f)  +- %.4f' % (H, DIR, len(AP), rad.min(), rad.max(), len(CP), tot / NF, totA / NF, totC / NF, np.sqrt(tot / NF / NF)))
