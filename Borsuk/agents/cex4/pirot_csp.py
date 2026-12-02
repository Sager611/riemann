#!/usr/bin/env python3
"""cex4: discrete adversary for the CONTINUUM Pi-rotation family of open3b's symmetric fans (alpha = 0): find an admissible set whose
far pairs (|x - y| >= T) put two points into one closed cell of frame(0, beta) for EVERY beta.  Grid CEGAR over beta: per grid beta,
NC sampled bad pairs per cell (shell, Omega_3); a pair covers every beta where it is in one closed cell (affine-trig arcs); SAT picks
pairs covering all grid betas with LAZY pairwise-compatibility clauses (cross distances <= 1); a conflict-free choice is checked on a
72,000-point beta grid; uncovered betas join the grid.  Usage: pirot_csp.py T K0 NS NC ROUNDS SEED OUT"""
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
T, K0, NS, NC, ROUNDS, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
import os; DBG = os.environ.get('DBG') == '1'
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
def frame(al, be):
    th = np.deg2rad(90 + al + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V = np.zeros((5, 4)); V[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(th), np.sin(th)]; V[:3, 2:] = c
    V[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V
F0, F1, F2 = frame(0, 0.0), frame(0, np.pi / 2), frame(0, np.pi); A = (F0 + F2) / 2; B = (F0 - F2) / 2; C = F1 - A
def d2(P, Q): return np.maximum((P * P).sum(1)[:, None] + (Q * Q).sum(1)[None] - 2 * P @ Q.T, 0)
rho = np.sqrt(max(T * T - 5 * R2 / 9, 0)) - 2 * R / 3
def cover_pairs(Xp, Yp, beta):
    """Xp, Yp (n, 4): bool (n, len(beta)) pair in one closed cell of frame(0, beta)."""
    cb, sb = np.cos(beta), np.sin(beta); out = np.zeros((len(Xp), len(beta)), bool)
    for s in range(0, len(Xp), 256):
        x, y = Xp[s:s + 256], Yp[s:s + 256]
        for k in range(5):
            m = np.full((len(x), len(beta)), np.inf)
            for P in (x, y):
                for j in range(5):
                    if j == k: continue
                    a = P @ (A[k] - A[j]); b = P @ (B[k] - B[j]); c = P @ (C[k] - C[j])
                    m = np.minimum(m, a[:, None] + b[:, None] * cb[None] + c[:, None] * sb[None])
            out[s:s + 256] |= m >= -1e-12
    return out
def sample_pairs_exact(be, n_out):
    """pairs at distance exactly 1 (float) in one closed cell: x near an edge midpoint of the cell, y = x + unit vector aimed at the
    opposite edge midpoint region."""
    V = frame(0, be); out = []
    for k in range(5):
        oth = [j for j in range(5) if j != k]; got = []; tries = 0
        while sum(len(g) for g in got) < n_out and tries < 40:
            tries += 1; m = 4000
            dg = rng.integers(0, 3, m); i0 = np.array(oth)[[0, 0, 0]][dg]
            pairs_ = [((oth[0], oth[1]), (oth[2], oth[3])), ((oth[0], oth[2]), (oth[1], oth[3])), ((oth[0], oth[3]), (oth[1], oth[2]))]
            swap = rng.uniform(size=m) < 0.5
            A1 = np.array([-(V[a] + V[b]) for (a, b), _ in pairs_]); A2 = np.array([-(V[a] + V[b]) for _, (a, b) in pairs_])
            mx = np.where(swap[:, None], A2[dg], A1[dg]); my = np.where(swap[:, None], A1[dg], A2[dg])
            sx = rng.uniform(0.05, 0.35, m)[:, None]; sy = rng.uniform(0.05, 0.35, m)[:, None]
            xd = mx / np.linalg.norm(mx, axis=1, keepdims=True) + sx * rng.normal(size=(m, 4)); xd /= np.linalg.norm(xd, axis=1, keepdims=True)
            yd = my / np.linalg.norm(my, axis=1, keepdims=True) + sy * rng.normal(size=(m, 4)); yd /= np.linalg.norm(yd, axis=1, keepdims=True)
            rx = np.clip(R - np.abs(rng.normal(scale=0.025, size=m)), rho, R); ry = np.clip(R - np.abs(rng.normal(scale=0.025, size=m)), rho, R)
            x = xd * rx[:, None]; y0 = yd * ry[:, None]; u = y0 - x; u /= np.linalg.norm(u, axis=1, keepdims=True); y = x + u
            ok = (np.einsum('ij,ij->i', y, y) <= R2 + 1e-12)
            for P in (x, y):
                S = P @ V.T; ok &= S[:, k] >= S.max(1) - 1e-12; ok &= (d2(P, CT) <= 1 + 1e-12).all(1)
            if ok.any(): got.append(np.stack([x[ok], y[ok]], 1))
        if got: G = np.vstack(got); out.append(G[rng.choice(len(G), min(len(G), n_out), replace=False)])
    return np.vstack(out) if out else np.zeros((0, 2, 4))
def sample_pairs(be):
    if T >= 0.9999: return sample_pairs_exact(be, NC)
    return np.vstack([sample_pairs_old(be), sample_pairs_exact(be, NC // 2)])
def sample_pairs_old(be):
    V = frame(0, be); out = []
    for k in range(5):
        pts = []; n = 0
        while n < NS:
            d = V[k] + rng.normal(scale=0.9, size=(4 * NS, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
            d = d[np.argmax(d @ V.T, 1) == k]; r = rho + (R - rho) * np.sqrt(rng.uniform(size=len(d)))
            P = d * r[:, None]; P = P[(d2(P, CT) <= 1).all(1)]; pts.append(P); n += len(P)
        P = np.vstack(pts)[:NS]; II, JJ = [], []
        for s0 in range(0, len(P), 500):
            Dm = d2(P[s0:s0 + 500], P); a, b = np.nonzero((Dm >= T * T) & (Dm <= 1 + 1e-12)); a = a + s0; kp = a < b; II.append(a[kp]); JJ.append(b[kp])
        I = np.concatenate(II); J = np.concatenate(JJ)
        if len(I): sel = rng.choice(len(I), min(len(I), NC), replace=False); out.append(np.stack([P[I[sel]], P[J[sel]]], 1))
    return np.vstack(out) if out else np.zeros((0, 2, 4))
grid = list(np.linspace(0, 2 * np.pi, K0, endpoint=False)); cands = np.vstack([sample_pairs(b) for b in grid])
log(start=True, T=T, K0=K0, cands=len(cands))
fine = np.linspace(0, 2 * np.pi, 72000, endpoint=False)
for rnd in range(ROUNDS):
    G = np.array(grid); cov = cover_pairs(cands[:, 0], cands[:, 1], G)
    S = Cadical153(); n = len(cands); lazy = 0
    try: S.set_phases(literals=[-(i + 1) for i in range(n)])
    except Exception: pass
    for g in range(len(G)):
        lits = [int(i + 1) for i in np.flatnonzero(cov[:, g])]
        if not lits: log(rnd=rnd, no_candidate_for_beta=float(G[g])); sys.exit()
        S.add_clause(lits)
    while True:
        if not S.solve(): log(rnd=rnd, grid=len(G), cands=n, lazy=lazy, result='UNSAT among candidates'); sys.exit()
        mod = np.array(S.get_model()[:n]); ch0 = np.flatnonzero(mod > 0)
        # greedy covering subset of the model (any covering subset of a model is a model): check compatibility only inside it
        unc = np.ones(len(G), bool); ch = []
        while unc.any():
            gain = cov[ch0][:, unc].sum(1); b = int(np.argmax(gain)); ch.append(int(ch0[b])); unc &= ~cov[ch0[b]]
        ch = np.array(sorted(ch))
        P = cands[ch].reshape(-1, 4); owner = np.repeat(ch, 2); new = 0
        for s0 in range(0, len(P), 500):
            a, b = np.nonzero(d2(P[s0:s0 + 500], P) > 1 + 1e-12); a = a + s0; kp = a < b
            ia, ib = owner[a[kp]], owner[b[kp]]; kp2 = ia != ib
            if not kp2.any(): continue
            pr = np.unique(np.stack([np.minimum(ia, ib)[kp2], np.maximum(ia, ib)[kp2]], 1), axis=0)
            for x_, y_ in pr: S.add_clause([-int(x_ + 1), -int(y_ + 1)])
            new += len(pr)
        lazy += new
        if DBG: print('lazy iter chosen', len(ch), 'new', new, flush=True)
        if new == 0: break
    S.delete()
    X = np.vstack([CT, cands[ch].reshape(-1, 4)]); np.save(OUT + '_X.npy', X)
    Dx = d2(X, X); ii, jj = np.nonzero(np.triu(Dx >= T * T - 1e-12, 1))
    cv = np.zeros(len(fine), bool)
    for s0 in range(0, len(fine), 6000): cv[s0:s0 + 6000] = cover_pairs(X[ii], X[jj], fine[s0:s0 + 6000]).any(0)
    unc = np.flatnonzero(~cv)
    log(rnd=rnd, grid=len(G), chosen_pairs=len(ch), points=len(X), lazy=lazy, maxdist=float(np.sqrt(Dx.max())), uncovered=round(float(len(unc) / len(fine)), 6))
    if len(unc) == 0: log(rnd=rnd, CONTINUUM_COVERED_FINE_GRID=True); break
    newb = fine[unc[rng.choice(len(unc), min(12, len(unc)), replace=False)]]
    grid += list(newb); cands = np.vstack([cands] + [sample_pairs(b) for b in newb])
log(end=True)
