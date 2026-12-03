#!/usr/bin/env python3
"""capstar.py (agent crux3): structured UB(1) adversary — four spherical CAP STARS.  For each contact q_k the star sphere
Σ_k = S(0,R) ∩ S(q_k,1) is sampled (M points); a candidate set picks the cap {y ∈ Σ_k : <y^, c_k> >= cos ρ_k} on each Σ_k; feasible iff
all chosen points are pairwise <= 1 and within 1 of every contact.  E1 counts the star pairs (q_k, y) (numerical, Haar sample).
Hill-climbing over (c_k, ρ_k) with a fresh-sample re-evaluation of the best.  Floats.  Usage: capstar.py BODY.json NROT M ITERS SEED"""
import sys, json, numpy as np
B = json.load(open(sys.argv[1])); NROT, M, ITERS, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); P = np.array(B['P'], float); R2 = float(np.mean((P ** 2).sum(1))); R = np.sqrt(R2)
th = 2 * np.arcsin(1 / (2 * R))
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n, rg):
    Mx = rg.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(Mx); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
def star(k):
    qh = P[k] / np.linalg.norm(P[k]); V = rng.normal(size=(M, 4)); V -= np.outer(V @ qh, qh); V /= np.linalg.norm(V, axis=1, keepdims=True)
    Y = R * (np.cos(th) * qh + np.sin(th) * V); Y *= (1 - 1e-12); return Y, V
STARS = [star(k) for k in range(4)]
ALL = np.vstack([Y for Y, _ in STARS]); off = np.cumsum([0] + [M] * 4)
okc = np.ones(len(ALL), bool)
for q in P: okc &= ((ALL - q) ** 2).sum(1) <= 1 + 1e-12
for k in range(4): okc[off[k]:off[k + 1]] &= np.abs(np.sqrt(((ALL[off[k]:off[k + 1]] - P[k]) ** 2).sum(1)) - 1) < 1e-9
def evaluator(nrot, rg):
    D = np.einsum('kd,ned->nke', V5, haar(nrot, rg)); CQ = np.argmax(np.einsum('qd,nkd->qnk', P, D), 2)
    CY = np.argmax(np.einsum('yd,nkd->ynk', ALL, D), 2)
    SAME = [(CY[off[k]:off[k + 1]] == CQ[k][None]) for k in range(4)]
    def E1(sel):
        bad = np.zeros((nrot, 5), bool)
        for k in range(4):
            idx = sel[k]
            if len(idx) == 0: continue
            hit = SAME[k][idx].any(0); bad[np.flatnonzero(hit), CQ[k][hit]] = True
        return float(bad.sum(1).mean())
    return E1
E1s = evaluator(NROT, rng)
def select(par):
    sel = []
    for k in range(4):
        c, rho = par[k]; Vk = STARS[k][1]; idx = np.flatnonzero((Vk @ c >= np.cos(rho)) & okc[off[k]:off[k + 1]]); sel.append(idx)
    return sel
def feasible(sel):
    Ys = np.vstack([STARS[k][0][sel[k]] for k in range(4)] + [np.zeros((0, 4))])
    if len(Ys) < 2: return True
    return float(np.max(((Ys[:, None] - Ys[None]) ** 2).sum(-1))) <= 1 + 1e-12
def rand_c(k):
    qh = P[k] / np.linalg.norm(P[k]); c = rng.normal(size=4); c -= (c @ qh) * qh; return c / np.linalg.norm(c)
best, bestE = None, -1
for it in range(ITERS):
    if best is None or rng.uniform() < 0.2:
        par = [(rand_c(k), rng.uniform(0.05, 1.2)) for k in range(4)]
    else:
        par = []
        for k in range(4):
            c, rho = best[k]; qh = P[k] / np.linalg.norm(P[k]); c2 = c + 0.15 * rng.normal(size=4); c2 -= (c2 @ qh) * qh
            par.append((c2 / np.linalg.norm(c2), max(0.0, rho + 0.1 * rng.normal())))
    sel = select(par)
    while not feasible(sel):                     # shrink the largest cap until feasible
        k = int(np.argmax([p[1] for p in par])); par[k] = (par[k][0], par[k][1] * 0.9); sel = select(par)
    e = E1s(sel)
    if e > bestE: bestE, best = e, par
sel = select(best); fresh = evaluator(20000, np.random.default_rng(12345))(sel)
print(json.dumps({'body': sys.argv[1].split('/')[-1], 'R2': round(R2, 5), 'theta_deg': round(np.degrees(th), 2), 'search_E1': round(bestE, 4), 'fresh_E1': round(fresh, 4),
                  'cap_radii_deg': [round(np.degrees(p[1]), 1) for p in best], 'cap_sizes': [len(s) for s in sel]}), flush=True)
