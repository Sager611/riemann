#!/usr/bin/env python3
"""tri4.py (agent crux3): greedy UB(1) adversary maximising E1 = E_Q #bad cells, with SINGLE moves z = x + u (|u| = 1) and TRIANGLE
moves z on S(a,1) ∩ S(b,1) for a unit pair (a, b) (creates two unit pairs at once: unit equilateral triangles such as contact + two
star points).  Candidates sampled inside the ball (cap sampling), kept if all distances <= 1 + 1e-12; score = newly bad (rotation,
cell) pairs.  Floats (numerical); unit pair = |d − 1| <= 1e-9.  Start: first KEEP points of an exact adversary JSON (contacts first).
Usage: tri4.py START.json NROT STEPS SEED OUT.json   env KEEP (default 4), MODE=both|single|tri|pair|all, ALIGN (deg), TRIALS (default 30), MAXSTALL (3)"""
import sys, os, json, math, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); NROT, STEPS, seed, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
KEEP = int(os.environ.get('KEEP', '4')); MODE = os.environ.get('MODE', 'both'); TRIALS = int(os.environ.get('TRIALS', '30'))
MAXSTALL = int(os.environ.get('MAXSTALL', '3')); rng = np.random.default_rng(seed)
F = np.array([[float(Fr(c)) for c in p] for p in J['points']])[:KEEP]; R2 = float(Fr(J['R2']))
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
if os.environ.get('ALIGN'):     # contact-aligned rotation measure: Procrustes fit of 4 simplex directions to the 4 contacts, then a
    from itertools import permutations          # uniform perturbation exp(S), S in so(4) with |S| <= ALIGN degrees (Frobenius/√2)
    from scipy.linalg import expm
    Ph = F[:4] / np.linalg.norm(F[:4], axis=1, keepdims=True); bc, bQ = 1e9, None
    for omit in range(5):
        for perm in permutations([k for k in range(5) if k != omit]):
            A_ = V5[list(perm)]; U_, _, Vt_ = np.linalg.svd(Ph.T @ A_); Qc = U_ @ Vt_; cc = np.sum((A_ @ Qc.T - Ph) ** 2)
            if cc < bc: bc, bQ = cc, Qc
    al = np.radians(float(os.environ['ALIGN'])); iu = np.triu_indices(4, 1); Hs = []
    for _ in range(NROT):
        w = rng.normal(size=6); w *= al * rng.uniform(0, 1) ** (1 / 6) / np.linalg.norm(w); S_ = np.zeros((4, 4)); S_[iu] = w
        Hs.append(expm(S_ - S_.T) @ bQ)
    H = np.array(Hs); print(json.dumps({'align_deg': float(os.environ['ALIGN']), 'procrustes': float(bc)}), flush=True)
DIRS = np.einsum('kd,ned->nke', V5, H)
def cellsY(Y): return np.argmax(np.einsum('cd,nkd->cnk', Y, DIRS), 2)
C = cellsY(F); D = np.sqrt(((F[:, None] - F[None]) ** 2).sum(-1)); I, Jj = np.nonzero(np.triu(np.abs(D - 1) <= 1e-9, 1))
units = list(zip(I.tolist(), Jj.tolist())); BC = np.zeros((NROT, 5), bool)
def addbad(i, j):
    same = C[i] == C[j]; BC[np.flatnonzero(same), C[i][same]] = True
for i, j in units: addbad(i, j)
def capsample(center, axis_vec, radius, c, extra_perp=None, k=300):
    # points center + radius*w, w unit, w ⊥ extra_perp (if given), <axis^, w> < c (axis = component of axis_vec ⊥ extra_perp)
    a = axis_vec.copy()
    if extra_perp is not None: a -= (a @ extra_perp) * extra_perp
    na = np.linalg.norm(a)
    if na < 1e-12 or c <= -1: return None
    ah = a / na; W = rng.normal(size=(k, 4)); W -= np.outer(W @ ah, ah)
    if extra_perp is not None: W -= np.outer(W @ extra_perp, extra_perp)
    W /= np.linalg.norm(W, axis=1, keepdims=True); amax = math.acos(max(-1.0, min(1.0, -c)))
    al = amax * rng.uniform(0, 1, k) ** (1 / 3 if extra_perp is None else 1 / 2) * 0.999
    return center + radius * (-np.outer(np.cos(al), ah) + W * np.sin(al)[:, None])
log = []; stall = 0
for step in range(STEPS):
    best = None
    for t in range(TRIALS):
        tri = (MODE == 'tri' or (MODE == 'both' and t % 2 == 1)) and len(units) > 0
        if MODE == 'pair' or (MODE == 'all' and t % 3 == 2):          # two new points at exact distance 1 (seed for non-contact pairs)
            dd = rng.normal(size=4); dd /= np.linalg.norm(dd); z1 = dd * math.sqrt(R2) * rng.uniform(0.9, 1.0) ** 0.25
            if np.sqrt(((F - z1) ** 2).sum(1)).max() > 1 + 1e-12: continue
            nz = np.linalg.norm(z1); c = (R2 - nz * nz - 1) / (2 * nz); Z = capsample(z1, z1, 1.0, c)
            if Z is None: continue
            ok = (Z * Z).sum(1) < R2 * (1 - 1e-12); ok &= np.sqrt(((Z[:, None, :] - F[None]) ** 2).sum(-1)).max(1) <= 1 + 1e-12
            if not ok.any(): continue
            Zk = Z[ok]; CZ = cellsY(Zk); c1 = cellsY(z1[None])[0]
            gain = np.array([int(((CZ[zi] == c1)[:, None] & (np.arange(5)[None] == c1[:, None]) & ~BC).sum()) for zi in range(len(Zk))])
            zi = int(np.argmax(gain))
            if gain[zi] > 0 and (best is None or gain[zi] > best[0]): best = (int(gain[zi]), (z1, Zk[zi]), 'pair', None)
            continue
        if tri:
            a, b = units[rng.integers(len(units))]; m = (F[a] + F[b]) / 2; nh = F[b] - F[a]; nh /= np.linalg.norm(nh)
            mp = m - (m @ nh) * nh; mu = np.linalg.norm(mp)
            if mu < 1e-12: continue
            c = (R2 - m @ m - 0.75) / (math.sqrt(3) * mu); Z = capsample(m, m, math.sqrt(3) / 2, c, extra_perp=nh); partners = [a, b]
        else:
            a = rng.integers(len(F)); x = F[a]; nx = np.linalg.norm(x)
            if nx < 1e-9: continue
            c = (R2 - nx * nx - 1) / (2 * nx); Z = capsample(x, x, 1.0, c); partners = [a]
        if Z is None: continue
        ok = (Z * Z).sum(1) < R2 * (1 - 1e-12); D2 = np.sqrt(((Z[:, None, :] - F[None]) ** 2).sum(-1))
        for p in partners: D2[:, p] = 0
        ok &= D2.max(1) <= 1 + 1e-12
        if not ok.any(): continue
        Zk = Z[ok]; CZ = cellsY(Zk); gain = np.zeros(len(Zk), int); NB = []
        for zi in range(len(Zk)):
            nb = np.zeros((NROT, 5), bool)
            for p in partners:
                same = CZ[zi] == C[p]; nb[np.flatnonzero(same), CZ[zi][same]] = True
            gain[zi] = int((nb & ~BC).sum())
        zi = int(np.argmax(gain))
        if gain[zi] > 0 and (best is None or gain[zi] > best[0]): best = (int(gain[zi]), Zk[zi], partners, CZ[zi])
    if best is None:
        stall += 1
        if stall >= MAXSTALL: print(json.dumps({'event': 'stall', 'step': step, 'n': len(F)}), flush=True); break
        continue
    stall = 0; g, z, partners, cz = best
    for zz in (z if partners == 'pair' else (z,)):
        F = np.vstack([F, zz]); C = np.vstack([C, cellsY(zz[None])]); n = len(F) - 1
        d = np.sqrt(((F[:-1] - zz) ** 2).sum(1))
        for p in np.flatnonzero(np.abs(d - 1) <= 1e-9): units.append((int(p), n)); addbad(int(p), n)
    if step % 20 == 0: log.append({'step': step, 'n': len(F), 'pairs': len(units), 'E1': float(BC.sum(1).mean()), 'P_good': float((~BC.any(1)).mean())}); print(json.dumps(log[-1]), flush=True)
json.dump({'R2': J['R2'], 'points_float': F.tolist(), 'unit_pairs': units, 'log': log, 'source': sys.argv[1], 'mode': MODE}, open(OUT, 'w'))
print(json.dumps({'final_n': len(F), 'pairs': len(units), 'E1_search': float(BC.sum(1).mean()), 'mode': MODE}), flush=True)
