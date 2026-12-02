#!/usr/bin/env python3
"""cex4: minimal fan core of a candidate-UNSAT blocking CSP (open3b Lemma FF).  Family = explicit 5x4 direction matrices (U).
Candidates per fan: same-closed-cell pairs in the shell with |x - y| >= T (NS points per cell, NC pairs per fan).  SAT with a
selector per fan; lazy conflict clauses (cross distance > 1) are global.  If UNSAT with all fans: core by solver + deletion
(each check re-runs the lazy loop).  Output: sizes, the minimal UNSAT fan subset, and its directions (OUT_core.npy).
Usage: ff_core.py FAMILY_U.npy T NS NC SEED OUT"""
import sys, json, time, numpy as np
from pysat.solvers import Cadical153
FAM, T, NS, NC, SEED, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
rho = np.sqrt(T * T - 5 * R2 / 9) - 2 * R / 3
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def candidates(u):
    out = []
    for k in range(5):
        pts = []; n = 0
        while n < NS:
            d = u[k] + rng.normal(scale=0.9, size=(4 * NS, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
            d = d[np.argmax(d @ u.T, 1) == k]; r = rho + (R - rho) * np.sqrt(rng.uniform(size=len(d)))
            P = d * r[:, None]; P = P[(d2(P, CT) <= 1).all(1)]; pts.append(P); n += len(P)
        P = np.vstack(pts)[:NS]; II, JJ = [], []
        for s0 in range(0, len(P), 500):
            D = d2(P[s0:s0 + 500], P); a, b = np.nonzero((D >= T * T) & (D <= 1 + 1e-12)); a = a + s0; kp = a < b; II.append(a[kp]); JJ.append(b[kp])
        I = np.concatenate(II); J = np.concatenate(JJ)
        if len(I): sel = rng.choice(len(I), min(len(I), NC), replace=False); out.append(np.stack([P[I[sel]], P[J[sel]]], 1))
    return np.vstack(out) if out else np.zeros((0, 2, 4))
F = np.load(FAM); assert F.shape[1:] == (5, 4); M = len(F)
cands = [candidates(F[m]) for m in range(M)]; sizes = [len(c) for c in cands]
off = np.cumsum([0] + sizes); var = lambda m, i: int(off[m] + i + 1); top = int(off[-1]); sel = [top + m + 1 for m in range(M)]
S = Cadical153(); lazy = 0
for m in range(M): S.add_clause([-sel[m]] + [var(m, i) for i in range(sizes[m])])
log(start=True, M=M, T=T, cand_min=min(sizes), cand_max=max(sizes))
def check(active):
    """lazy loop: True (blocking among candidates for the active fans) / False (UNSAT, core in S.get_core())."""
    global lazy
    while True:
        if not S.solve(assumptions=[sel[m] for m in active]): return False
        mod = np.array(S.get_model()); ch = {}
        for m in active: ch[m] = int(np.flatnonzero(mod[off[m]:off[m + 1]] > 0)[0])
        act = list(active); P = np.vstack([cands[m][ch[m]] for m in act]); D = d2(P, P) > 1 + 1e-12
        viol = np.argwhere(np.triu(D, 1)); new = 0
        for a, b in viol:
            ma, mb = act[a // 2], act[b // 2]
            if ma == mb: continue
            Cb = cands[mb].reshape(-1, 4); bad = (d2(cands[ma][ch[ma]], Cb) > 1 + 1e-12).reshape(2, sizes[mb], 2).any(axis=(0, 2))
            for j in np.flatnonzero(bad): S.add_clause([-var(ma, ch[ma]), -var(mb, int(j))])
            lazy += int(bad.sum()); new += 1
            if new > 64: break
        if new == 0: return True
full = check(list(range(M))); log(all_fans_blocking_among_candidates=full, lazy=lazy)
if not full:
    core = sorted({sel.index(l) for l in S.get_core() if l in sel}); log(solver_core=len(core))
    i = 0
    while i < len(core):
        trial = core[:i] + core[i + 1:]
        if not check(trial):
            c2 = {sel.index(l) for l in S.get_core() if l in sel}; core = [m for m in trial if m in c2]; log(core=len(core), lazy=lazy)
        else: i += 1
    np.save(OUT + '_core.npy', F[core]); log(minimal_core=core, size=len(core), lazy=lazy)
