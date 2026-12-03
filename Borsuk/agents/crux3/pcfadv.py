#!/usr/bin/env python3
"""pcfadv.py (agent crux3): falsification attack on PCF — drive P_good(1) (fraction of rotations of the central fan with no closed cell
holding a unit pair) towards 0.  Floats.  Start: a set (JSON points/points_float, contacts first).  Greedy moves: single (z = x + u,
|u| = 1) and pair (z1 random in Ω, z2 = z1 + u) candidates inside the ball, all distances ≤ 1 + 1e-12; score = number of currently GOOD
rotations that become bad.  Usage: pcfadv.py START.json R2 NROT STEPS SEED OUT.json   (env TRIALS)"""
import sys, os, json, math, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); R2 = float(Fr(sys.argv[2])); NROT, STEPS, seed, OUT = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
TRIALS = int(os.environ.get('TRIALS', '40')); rng = np.random.default_rng(seed)
F = np.array(J['points_float']) if 'points_float' in J else np.array([[float(Fr(c)) for c in p] for p in J['points']])
P = F[:4]
if os.environ.get('TRIM'):            # LNS-style restart: drop a random fraction of the non-contact points
    keep = np.r_[np.arange(4), 4 + np.flatnonzero(rng.uniform(size=len(F) - 4) > float(os.environ['TRIM']))]; F = F[keep]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
def cellsY(Y): return np.argmax(np.einsum('cd,nkd->cnk', Y, DIRS), 2)
C = cellsY(F); D = np.sqrt(((F[:, None] - F[None]) ** 2).sum(-1)); I, Jj = np.nonzero(np.triu(np.abs(D - 1) <= 1e-9, 1))
good = np.ones(NROT, bool)
for i, j in zip(I, Jj): good &= ~(C[i] == C[j])
print(json.dumps({'start_n': len(F), 'unit_pairs': len(I), 'P_good': float(good.mean())}), flush=True)
def capsample(x, k=400):
    nx = np.linalg.norm(x); c = (R2 - nx * nx - 1) / (2 * nx)
    if c <= -1: return None
    xh = x / nx; W = rng.normal(size=(k, 4)); W -= np.outer(W @ xh, xh); W /= np.linalg.norm(W, axis=1, keepdims=True)
    amax = math.acos(max(-1.0, min(1.0, -c))); al = amax * rng.uniform(0, 1, k) ** (1 / 3) * 0.999
    return x + (-np.outer(np.cos(al), xh) + W * np.sin(al)[:, None])
for step in range(STEPS):
    G = np.flatnonzero(good)
    if len(G) == 0: print(json.dumps({'event': 'P_good = 0 on the sample', 'n': len(F)}), flush=True); break
    best = None
    for t in range(TRIALS):
        if t % 2 == 0:
            a = rng.integers(len(F)); Z = capsample(F[a]); partners = [a]; z1 = None
        else:
            dd = rng.normal(size=4); dd /= np.linalg.norm(dd); z1 = dd * math.sqrt(R2) * rng.uniform(0.9, 1.0) ** 0.25
            if np.sqrt(((F - z1) ** 2).sum(1)).max() > 1 + 1e-12 or z1 @ z1 >= R2: continue
            Z = capsample(z1); partners = None
        if Z is None: continue
        ok = (Z * Z).sum(1) < R2 * (1 - 1e-12); ok &= np.sqrt(((Z[:, None, :] - F[None]) ** 2).sum(-1)).max(1) <= 1 + 1e-12
        if not ok.any(): continue
        Zk = Z[ok]; CZ = cellsY(Zk)
        if partners is not None: hit = (CZ[:, G] == C[partners[0]][G][None]).sum(1)
        else: c1 = cellsY(z1[None])[0]; hit = (CZ[:, G] == c1[G][None]).sum(1)
        zi = int(np.argmax(hit))
        if hit[zi] > 0 and (best is None or hit[zi] > best[0]): best = (int(hit[zi]), Zk[zi], z1)
    if best is None: print(json.dumps({'event': 'stall', 'step': step, 'n': len(F), 'P_good': float(good.mean())}), flush=True); break
    _, z, z1 = best
    for zz in ([z1, z] if z1 is not None else [z]):
        F = np.vstack([F, zz]); C = np.vstack([C, cellsY(zz[None])]); d = np.sqrt(((F[:-1] - zz) ** 2).sum(1))
        for p in np.flatnonzero(np.abs(d - 1) <= 1e-9): good &= ~(C[p] == C[-1])
    if step % 20 == 0: print(json.dumps({'step': step, 'n': len(F), 'P_good': round(float(good.mean()), 4)}), flush=True)
json.dump({'R2': sys.argv[2], 'points_float': F.tolist()}, open(OUT, 'w'))
print(json.dumps({'final_n': len(F), 'P_good_search': round(float(good.mean()), 4)}), flush=True)
