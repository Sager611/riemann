#!/usr/bin/env python3
"""cex4 (exact adversary of open3b's Conjecture NC): search for a crux configuration at r = 1/3 that blocks EVERY β of the contact-anchored
normal cover NC(β) (open3b NORMAL.md; normal4 Prop. NC).  O_k(β) = N°_ε*(T_k) ∪ cap°(p̂_k, 65.9°) (k = 0, 1, 2), N°_ε*(T_k) (k = 3, 4),
T_k = argmax cell of row k of the contact-symmetric frame sym_fan.frame(0, β), ε* = arccos sqrt(5/6).
Unit = a circumsphere point y of Ω₃ (≥ MINANG from every contact) with m partners z = y − u at distance exactly 1 (u in the lens
{u ∈ cap(ŷ, 30°) : y − u ∈ Ω₃}).  In ANY constant-width body K ⊂ B(0, R) containing the unit, the normal cone N(y) contains ŷ and every
u, hence their spherical hull D.  The unit blocks β if D ⊄ O_k(β) for all k (witness = a sampled point of D outside O_k; sound).
CSP over a β grid (SAT; lazy pairwise compatibility of all points, contacts fixed); a solution is checked on a fine β grid and the
uncovered β join the grid (CEGAR).  Usage: nc_block.py NCAND M NGRID0 ROUNDS SEED OUT [MINANG]"""
import sys, json, time, itertools, numpy as np
from pysat.solvers import Cadical153
NCAND, MP, NG0, ROUNDS, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
MINANG = float(sys.argv[7]) if len(sys.argv) > 7 else 36.0
import os
SHRINKS = tuple(float(x) for x in os.environ.get('SHRINKS', '1.0,0.8,0.6,0.4').split(','))
rng = np.random.default_rng(SEED); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
R = 1 / np.sqrt(3); th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
CE = np.sqrt(5 / 6); CB = np.cos(np.radians(65.9)); MRG = 1e-7
def frame(be):
    t3 = np.deg2rad(90 + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V = np.zeros((5, 4)); V[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(t3), np.sin(t3)]; V[:3, 2:] = c
    V[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def pnorms(V, P):
    """|projection of unit rows P onto cone(-V_m, m != k)| for k = 0..4 -> (n, 5)."""
    out = np.zeros((len(P), 5))
    for k in range(5):
        G = -np.delete(V, k, 0); best = np.zeros(len(P)); done = (P @ G.T <= 1e-14).all(1)
        for S in SUBS:
            GS = G[list(S)]; M = np.linalg.solve(GS @ GS.T, GS); lam = P @ M.T; Pr = lam @ GS; Rr = P - Pr
            oth = [j for j in range(4) if j not in S]
            ok = (lam >= -1e-12).all(1) & ~done
            if oth: ok &= (Rr @ G[oth].T <= 1e-10).all(1)
            best[ok] = np.linalg.norm(Pr[ok], axis=1); done |= ok
        out[:, k] = best
    return out
def outside(V, P):
    """bool (n, 5): sample point outside O_k (with margin)."""
    pn = pnorms(V, P); o = pn <= CE - MRG
    o[:, :3] &= (P @ PH.T <= CB - MRG)
    return o
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def rand_y(n):
    out = []
    while sum(len(o) for o in out) < n:
        U = rng.normal(size=(20 * n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        cosang = U @ PH.T
        ok = (cosang >= -0.5).all(1) & (cosang <= np.cos(np.radians(MINANG))).all(1)
        out.append(R * U[ok])
    return np.vstack(out)[:n]
def lens_dirs(y, n=4000):
    yh = y / R; U = yh + 0.35 * rng.normal(size=(n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ yh >= np.sqrt(3) / 2]; Z = y - U; ok = (d2(Z, CT) <= 1 + 1e-12).all(1) & ((Z * Z).sum(1) <= 1 / 3 + 1e-12)
    return U[ok]
def hull_samples(D, ns=48):
    W = rng.dirichlet(np.full(len(D), 0.35), size=ns); S = W @ D; S = np.vstack([D, S, (D[:, None] + D[None]).reshape(-1, 4)])
    S = S[np.linalg.norm(S, axis=1) > 1e-9]; return S / np.linalg.norm(S, axis=1, keepdims=True)
FR = {}
def blocked(D, betas):
    S = hull_samples(D); res = np.zeros(len(betas), bool)
    for i, b in enumerate(betas):
        key = round(float(b), 12)
        if key not in FR: FR[key] = frame(b)
        res[i] = outside(FR[key], S).any(0).all()
    return res
def make_units(n):
    """unit = (y, partner points of the WHOLE hull (y - s for hull samples s), hull vertex set D).  The hull must lie in the lens:
    in a crux body the normal cone N(y) is convex and contains D, so every hull direction s gives a body point y - s ∈ Ω₃."""
    units = []
    for y in rand_y(n):
        L = lens_dirs(y)
        if len(L) < 10: continue
        yh = y / R
        for _ in range(3):
            m = MP; dirs = rng.normal(size=(m, 4)); dirs -= (dirs @ yh)[:, None] * yh
            pick = [int(np.argmax(L @ dv)) for dv in dirs]
            for shrink in SHRINKS:
                U = yh + shrink * (L[pick] - yh); U /= np.linalg.norm(U, axis=1, keepdims=True); D = np.vstack([yh[None], U])
                S = hull_samples(D, 40); Z = y - S
                if (d2(Z, CT) <= 1 + 1e-12).all() and ((Z * Z).sum(1) <= 1 / 3 + 1e-12).all(): break
            else: continue
            units.append((y, Z, D))
    return units
grid = list(np.linspace(0, 2 * np.pi, NG0, endpoint=False)); fine = np.linspace(0, 2 * np.pi, 1440, endpoint=False)
units = make_units(NCAND); cov = np.array([blocked(D, np.array(grid)) for (_, _, D) in units])
keep = cov.any(1); units = [u for u, k in zip(units, keep) if k]; cov = cov[keep]
log(start=True, units=len(units), grid=len(grid), frac_blocking=float(keep.mean()), max_single=float(cov.mean(1).max()) if len(cov) else 0)
for rnd in range(ROUNDS):
    n = len(units); S_ = Cadical153(); lazy = 0
    for g in range(len(grid)):
        lits = [int(i + 1) for i in np.flatnonzero(cov[:, g])]
        if not lits: log(rnd=rnd, uncoverable_beta=float(grid[g])); S_ = None; break
        S_.add_clause(lits)
    if S_ is None:
        newu = make_units(NCAND); nc = np.array([blocked(D, np.array(grid)) for (_, _, D) in newu])
        k2 = nc.any(1); units += [u for u, k in zip(newu, k2) if k]; cov = np.vstack([cov, nc[k2]]) if k2.any() else cov; continue
    while True:
        if not S_.solve(): log(rnd=rnd, grid=len(grid), units=n, lazy=lazy, result='UNSAT among candidates'); sys.exit()
        mod = np.array(S_.get_model()[:n]); ch0 = np.flatnonzero(mod > 0)
        unc = np.ones(len(grid), bool); ch = []
        while unc.any():
            g = cov[ch0][:, unc].sum(1); b = int(np.argmax(g)); ch.append(int(ch0[b])); unc &= ~cov[ch0[b]]
        P = np.vstack([np.vstack([units[i][0][None], units[i][1]]) for i in ch]); own = np.concatenate([[i] * (1 + len(units[i][1])) for i in ch])
        a, b_ = np.nonzero(np.triu(d2(P, P) > 1 + 1e-12, 1)); pr = set()
        for x_, y_ in zip(own[a], own[b_]):
            if x_ != y_: pr.add((min(x_, y_), max(x_, y_)))
        for x_, y_ in pr: S_.add_clause([-int(x_ + 1), -int(y_ + 1)])
        lazy += len(pr)
        if not pr: break
    S_.delete()
    fb = np.zeros(len(fine), bool)
    for i in ch: fb |= blocked(units[i][2], fine)
    uncov = np.flatnonzero(~fb)
    log(rnd=rnd, grid=len(grid), units=n, chosen=len(ch), points=int(len(P)), lazy=lazy, uncovered=round(float(len(uncov) / len(fine)), 5))
    np.save(OUT + '_conf.npy', P)
    if len(uncov) == 0: log(rnd=rnd, ALL_BETA_BLOCKED_FINE_GRID=True); break
    newb = fine[uncov[rng.choice(len(uncov), min(8, len(uncov)), replace=False)]]
    grid += list(newb)
    cov = np.hstack([cov, np.array([blocked(D, newb) for (_, _, D) in units])])
    newu = make_units(NCAND // 4); nc = np.array([blocked(D, np.array(grid)) for (_, _, D) in newu]); k2 = nc.any(1)
    if k2.any(): units += [u for u, k in zip(newu, k2) if k]; cov = np.vstack([cov, nc[k2]])
log(end=True)
