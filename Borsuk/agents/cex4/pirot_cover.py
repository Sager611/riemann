#!/usr/bin/env python3
"""cex4: can an ADMISSIBLE set block the CONTINUUM Pi-rotation family of open3b's symmetric fans (alpha = 0, beta in [0, 2pi))?
(falsifier of 'Lemma SYM').  Fan frame(0, beta) from open3b/sym_fan.py: v_i = (sqrt(5/6) a_i, c(beta)), i <= 2, a_i on the contacts;
v3, v4 in Pi.  A far pair (x, y), |x - y| >= T, blocks beta if x, y lie in one CLOSED cell of frame(0, beta); <x, v_j(beta)> is affine in
(cos beta, sin beta), so each condition is an arc.  Pool of admissible points -> far pairs -> coverage on a beta grid -> SAT: choose
an admissible subset (contacts forced, no pair > 1) covering every grid beta; then exact-style re-check on a 72,000-point grid; any
uncovered beta joins the grid (CEGAR over beta).  Usage: pirot_cover.py T NPOOL K0 ROUNDS SEED OUT"""
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
T, NPOOL, K0, ROUNDS, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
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
d = rng.normal(size=(NPOOL * 6, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
r = np.where(rng.uniform(size=len(d)) < 0.6, R, rho + (R - rho) * np.sqrt(rng.uniform(size=len(d))))
P = d * r[:, None]; P = P[(d2(P, CT) <= 1 + 1e-12).all(1)][:NPOOL]; X = np.vstack([CT, P]); n = len(X)
D = d2(X, X); I, J = np.nonzero(np.triu(D >= T * T - 1e-12, 1)); over = np.argwhere(np.triu(D > 1 + 1e-12, 1))
SA, SB, SC = X @ A.T, X @ B.T, X @ C.T
def cover(beta, ii, jj, chunk=256):
    """bool (len(ii), len(beta)): pair in one closed cell at beta (chunked over pairs)."""
    cb, sb = np.cos(beta), np.sin(beta); out = np.zeros((len(ii), len(beta)), bool)
    for s in range(0, len(ii), chunk):
        i2, j2 = ii[s:s + chunk], jj[s:s + chunk]
        for k in range(5):
            m = np.full((len(i2), len(beta)), np.inf, dtype=np.float32)
            for p_ in (i2, j2):
                for j in range(5):
                    if j == k: continue
                    a = SA[p_, k] - SA[p_, j]; b = SB[p_, k] - SB[p_, j]; c_ = SC[p_, k] - SC[p_, j]
                    m = np.minimum(m, (a[:, None] + b[:, None] * cb[None] + c_[:, None] * sb[None]).astype(np.float32))
            out[s:s + chunk] |= m >= -1e-7
    return out
grid = list(np.linspace(0, 2 * np.pi, K0, endpoint=False))
useful = np.zeros(len(I), bool)
useful = cover(np.linspace(0, 2 * np.pi, 720, endpoint=False), I, J).any(1)
I, J = I[useful], J[useful]
log(pool=n, far_pairs=int(useful.sum()), over=len(over), T=T)
for rnd in range(ROUNDS):
    G = np.array(grid); cov = cover(G, I, J)
    S = Cadical153(); top = n
    for v in range(3): S.add_clause([v + 1])
    for a, b in over: S.add_clause([-int(a + 1), -int(b + 1)])
    act = {}
    for pi in np.flatnonzero(cov.any(1)):
        top += 1; act[pi] = top; S.add_clause([-top, int(I[pi] + 1)]); S.add_clause([-top, int(J[pi] + 1)])
    ok_all = True
    for g in range(len(G)):
        lits = [act[pi] for pi in np.flatnonzero(cov[:, g])]
        if not lits: ok_all = False; break
        S.add_clause(lits)
    if not ok_all or not S.solve():
        log(rnd=rnd, grid=len(G), result='UNSAT (no admissible subset of the pool covers the grid)'); break
    m = np.array(S.get_model()[:n]); sel = np.flatnonzero(m > 0); S.delete()
    Y = X[sel]; np.save(OUT + '_X.npy', Y)
    # exact-style re-check on a fine grid with ALL far pairs of the chosen set
    Dy = d2(Y, Y); ii, jj = np.nonzero(np.triu(Dy >= T * T - 1e-12, 1))
    fine = np.linspace(0, 2 * np.pi, 72000, endpoint=False)
    SA, SB, SC = X @ A.T, X @ B.T, X @ C.T
    idx = {int(s): t for t, s in enumerate(sel)}
    cv = np.zeros(len(fine), bool)
    for s0 in range(0, len(fine), 6000): cv[s0:s0 + 6000] = cover(fine[s0:s0 + 6000], sel[ii], sel[jj]).any(0)
    unc = np.flatnonzero(~cv)
    log(rnd=rnd, grid=len(G), chosen=len(sel), uncovered_fraction=round(float(len(unc) / len(fine)), 5))
    if len(unc) == 0: log(rnd=rnd, CONTINUUM_COVERED_ON_FINE_GRID=True); break
    pick = unc[rng.choice(len(unc), min(40, len(unc)), replace=False)]; grid += list(fine[pick])
log(end=True)
