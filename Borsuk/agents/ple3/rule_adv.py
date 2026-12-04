r"""rule_adv.py - (NUMERICAL) adversary against the conflict-only rules on one row configuration.
Q = patch points with a T-far patch partner sharing a closed W-Voronoi cell (conflicted); unconflicted patch points keep their own colour.
ARC(alpha): Q by b-angle arcs [a-60,a+60) own / [a+60,a+180) colour 3 / [a+180,a+300) colour 4.
HALF(alpha): Q = O (own colour) + rest coloured 3/4 by the half-plane [a, a+180); O from a 2-SAT (cover same-half Q-edges, no
same-closed-cell Q-edge inside O).  Score = #valid alpha (ARC on 1 deg, HALF on 3 deg).  Each step adds the move (1 point from a biased
pool, or SLSQP gadgets: partner for an endpoint of a short far pair, short-far point for a Q-point, short conflicted quad) minimising
(HALF score, ARC score, -potential).  Stops at HALF score 0 (then PLE SAT check + save) or after STALL failed steps.
usage: rule_adv.py r A B STEPS SEED OUTDIR [START.npy|none] [STALL]"""
import sys, os, math, time
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Minisat22, Cadical153
r_, A_, B_ = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); STEPS, SEED = int(sys.argv[4]), int(sys.argv[5])
OUTD = sys.argv[6]; START = sys.argv[7] if len(sys.argv) > 7 else 'none'; STALL = int(sys.argv[8]) if len(sys.argv) > 8 else 6
os.makedirs(OUTD, exist_ok=True)
rng = np.random.default_rng(SEED); R = math.sqrt(r_); T2 = 0.998001; beta = 0.25
ang = np.radians([90, 90 + A_, 90 + A_ + B_]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
TAG = f'r{r_}_{A_:.0f}_{B_:.0f}_s{SEED}'
def smax2(U):
    v = r_ - (U ** 2).sum(1)
    for p in P: v = np.minimum(v, 1 - ((U - p) ** 2).sum(1))
    return v
def analyse(X):
    U = X[:, :2]; bn2 = (X[:, 2:] ** 2).sum(1); patch = bn2 > beta ** 2; patch[:3] = False
    d = ((U[:, None, :] - P[None]) ** 2).sum(2); C = d <= d.min(1, keepdims=True) + 1e-9; C[:3] = np.eye(3, dtype=bool)
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = D2 >= T2 - 1e-12; np.fill_diagonal(far, False)
    same = (C[:, None, :] & C[None, :, :]).any(2); pp = patch[:, None] & patch[None, :]
    Qm = (far & same & pp).any(1)
    phi = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    I, J = np.nonzero(np.triu(far & (Qm[:, None] & Qm[None, :]), 1))
    dd = np.abs(phi[I] - phi[J]) % 360; dd = np.minimum(dd, 360 - dd)
    return dict(far=far, same=same, Qm=Qm, phi=phi, I=I, J=J, dd=dd, patch=patch, C=C, D2=D2)
GA = np.arange(0, 360, 1.0); GH = np.arange(0, 360, 3.0)
def arc_score(a):
    I, J, dd, phi, same = a['I'], a['J'], a['dd'], a['phi'], a['same']
    k = dd < 120.5; I, J = I[k], J[k]
    if len(I) == 0: return len(GA)
    rel_i = (phi[I][None, :] - GA[:, None] + 60) % 360; rel_j = (phi[J][None, :] - GA[:, None] + 60) % 360
    ci = np.where(rel_i < 120, 0, np.where(rel_i < 240, 3, 4)); cj = np.where(rel_j < 120, 0, np.where(rel_j < 240, 3, 4))
    bad = ((ci == cj) & (ci > 0)) | ((ci == 0) & (cj == 0) & same[I, J][None, :])
    return int((~bad.any(1)).sum())
def half_score(a, grid=GH):
    I, J, phi, same, Qm = a['I'], a['J'], a['phi'], a['same'], a['Qm']
    if len(I) == 0: return len(grid)
    idx = {int(q): t + 1 for t, q in enumerate(np.flatnonzero(Qm))}
    sI = [idx[int(i)] for i in I]; sJ = [idx[int(j)] for j in J]; sm = same[I, J]
    val = 0
    for al in grid:
        hf = ((phi - al) % 360) < 180; s = Minisat22()
        for i, j, x, y, m in zip(I, J, sI, sJ, sm):
            if hf[i] == hf[j]: s.add_clause([x, y])
            if m: s.add_clause([-x, -y])
        val += int(s.solve()); s.delete()
    return val
def potential(a):
    I2, J2 = np.nonzero(np.triu(a['far'] & a['patch'][:, None] & a['patch'][None, :], 1)); phi, Qm = a['phi'], a['Qm']
    dd = np.abs(phi[I2] - phi[J2]) % 360; dd = np.minimum(dd, 360 - dd); k = dd < 120
    w = np.where(Qm[I2] & Qm[J2], 1.0, np.where(Qm[I2] | Qm[J2], 0.3, 0.1))
    return float(((120 - dd[k]) * w[k]).sum()) + 0.5 * Qm.sum() + 0.05 * len(I2)
def ple_sat(X):
    a = analyse(X); patch = a['patch']; U = X[:, :2]
    vor = np.argmin(((U[:, None, :] - P[None]) ** 2).sum(2), 1); vor[:3] = [0, 1, 2]
    s = Cadical153(); V = lambda i, c: int(5 * i + c + 1)
    for i in np.flatnonzero(patch):
        al = set(range(5)) - set(vor[a['far'][i] & ~patch].tolist())
        s.add_clause([V(i, c) for c in sorted(al)])
    I, J = np.nonzero(np.triu(a['far'] & patch[:, None] & patch[None, :], 1))
    for i, j in zip(I, J):
        for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    ok = s.solve(); s.delete(); return ok
def in_omega(Z): return ((Z ** 2).sum(1) <= r_) & (((Z[:, None] - P4[None]) ** 2).sum(-1) <= 1).all(1)
def pool(X, n):
    out = []
    for _ in range(40):
        m = 2 * n; kind = rng.integers(0, 4, m)
        U = np.where(kind[:, None] == 0, rng.normal(scale=0.06, size=(m, 2)),
            np.where(kind[:, None] == 1, P[rng.integers(0, 3, m)] * rng.uniform(0.55, 1.0, (m, 1)) + rng.normal(scale=0.07, size=(m, 2)),
                     rng.uniform(-R, R, (m, 2))))
        s2 = smax2(U); ok = s2 > beta ** 2; U, s2, kind = U[ok], s2[ok], kind[ok]
        frac = np.where(kind == 0, rng.uniform(0.85, 1.0, len(U)), rng.uniform(0.0, 1.0, len(U)))
        s = np.sqrt(beta ** 2 + frac * (s2 - beta ** 2)); th = rng.uniform(0, 2 * np.pi, len(U))
        Z = np.c_[U, s * np.cos(th), s * np.sin(th)]
        Z = Z[in_omega(Z)]
        keep = np.zeros(len(Z), bool); sq = (X ** 2).sum(1)
        for c0 in range(0, len(Z), 200):
            Zc = Z[c0:c0 + 200]; D = (Zc ** 2).sum(1)[:, None] + sq[None, :] - 2 * Zc @ X.T
            keep[c0:c0 + 200] = (D <= 1).all(1)
        out.append(Z[keep])
        if sum(len(o) for o in out) >= n: break
    return np.vstack(out)[:n] if out else np.zeros((0, 4))
def slsqp_point(X, obj, extra, z0):
    def cons(z): return np.r_[r_ - z @ z, 1 - ((z[None] - P4) ** 2).sum(1), z[2:] @ z[2:] - beta ** 2 - 1e-7, 1 - ((X - z) ** 2).sum(1), extra(z)]
    o = minimize(obj, z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
    if cons(o.x).min() >= -1e-11 and np.sqrt(((X - o.x) ** 2).sum(1)).min() > 1e-3: return o.x
    return None
def cellof(z): return int(np.argmin(((z[:2] - P) ** 2).sum(1)))
def gadget_partner(X, i):
    x = X[i]; k = cellof(x)
    def extra(z):
        u = z[:2]; dk = ((u - P[k]) ** 2).sum()
        return np.r_[[((u - P[j]) ** 2).sum() - dk for j in range(3) if j != k], ((z - x) ** 2).sum() - T2 - 1e-10]
    bx = -x[2:] / max(1e-9, np.linalg.norm(x[2:]))
    th = rng.normal(scale=0.5); c, s = math.cos(th), math.sin(th); b = np.array([c * bx[0] - s * bx[1], s * bx[0] + c * bx[1]])
    z0 = np.r_[P[k] * rng.uniform(0.0, 0.6), b * rng.uniform(0.35, R)]
    return slsqp_point(X, lambda z: -((z - x) ** 2).sum(), extra, z0)
def gadget_short(X, i):
    x = X[i]; bx = x[2:] / max(1e-9, np.linalg.norm(x[2:])); k = cellof(x); kk = int(rng.choice([j for j in range(3) if j != k]))
    def extra(z):
        u = z[:2]; dk = ((u - P[kk]) ** 2).sum()
        return np.r_[[((u - P[j]) ** 2).sum() - dk for j in range(3) if j != kk], ((z - x) ** 2).sum() - T2 - 1e-10]
    th = rng.uniform(-2.0, 2.0); c, s = math.cos(th), math.sin(th); b = np.array([c * bx[0] - s * bx[1], s * bx[0] + c * bx[1]])
    z0 = np.r_[P[kk] * rng.uniform(0.3, 0.9), b * rng.uniform(0.25, 0.5)]
    return slsqp_point(X, lambda z: -(z[2:] @ bx) / math.sqrt(z[2:] @ z[2:] + 1e-12), extra, z0)
def main():
    global P, P4, R, r_
    if START != 'none':
        X = np.load(START)[:, :4]
        P = X[:3, :2].copy(); P4 = np.c_[P, np.zeros((3, 2))]; r_ = float((X[:3] ** 2).sum(1).max()); R = math.sqrt(r_)
    else:
        X = P4.copy()
        while len(X) < 3 + 25:
            Z = pool(X, 60)
            if len(Z) == 0: break
            X = np.vstack([X, Z[rng.integers(len(Z))]])
    a = analyse(X); hs, as_, pot = half_score(a), arc_score(a), potential(a); t0 = time.time(); fails = 0
    print(f'{TAG}: start n {len(X)} HALF {hs}/{len(GH)} ARC {as_}/{len(GA)} pot {pot:.1f}', flush=True)
    for step in range(STEPS):
        moves = [z[None] for z in pool(X, 150)]
        a = analyse(X); phi = a['phi']; patch = a['patch']; Qm = a['Qm']
        I2, J2 = np.nonzero(np.triu(a['far'] & patch[:, None] & patch[None, :], 1))
        dd = np.abs(phi[I2] - phi[J2]) % 360; dd = np.minimum(dd, 360 - dd)
        ends = [int(v) for i, j, d in zip(I2, J2, dd) if d < 120 for v in (i, j) if not Qm[v]]
        for i in rng.permutation(ends)[:8] if ends else []:
            z = gadget_partner(X, int(i))
            if z is not None: moves.append(z[None])
        qs = np.flatnonzero(Qm & patch)
        for i in (rng.choice(qs, size=min(6, len(qs)), replace=False) if len(qs) else []):
            z = gadget_short(X, int(i))
            if z is not None: moves.append(z[None])
        pidx = np.flatnonzero(patch)
        for i in (rng.choice(pidx, size=min(6, len(pidx)), replace=False) if len(pidx) else []):
            x = X[int(i)]; bx = -x[2:] / max(1e-9, np.linalg.norm(x[2:]))
            z0 = np.r_[-x[:2] * rng.uniform(0.3, 1.0), bx * rng.uniform(0.3, R)]
            z = slsqp_point(X, lambda z, x=x: -((z - x) ** 2).sum(), lambda z, x=x: np.r_[((z - x) ** 2).sum() - T2 - 1e-10], z0)
            if z is not None: moves.append(z[None])
        best = (hs, as_, -pot, None); cand = []
        for Mv in moves:
            Y = np.vstack([X, Mv]); b2 = analyse(Y)
            cand.append((arc_score(b2), -potential(b2), len(cand), Mv)); del b2
        cand.sort(key=lambda t: (t[0], t[1], t[2]))
        for as2, mp, _, Mv in cand[:8]:
            hs2 = half_score(analyse(np.vstack([X, Mv]))) if as2 < len(GA) else len(GH)
            key = (hs2, as2, mp)
            if key < best[:3]: best = (*key, Mv)
        if best[3] is None:
            fails += 1
            if fails >= STALL: print(f'{TAG} step {step}: STALL n {len(X)} HALF {hs} ARC {as_}', flush=True); break
            continue
        fails = 0; X = np.vstack([X, best[3]]); hs, as_, pot = best[0], best[1], -best[2]
        np.save(os.path.join(OUTD, f'ruleadv_{TAG}.npy'), X)
        if step % 5 == 0: print(f'{TAG} step {step}: n {len(X)} HALF {hs}/{len(GH)} ARC {as_}/{len(GA)} pot {pot:.1f} |Q| {int(analyse(X)["Qm"].sum())} ({time.time()-t0:.0f}s)', flush=True)
        if hs == 0:
            ok = ple_sat(X); print(f'{TAG}: HALF blocked for every alpha at n {len(X)}; PLE {"SAT" if ok else "UNSAT !!!"}', flush=True); break
    a = analyse(X)
    print(f'{TAG} FINAL n {len(X)} HALF {half_score(a, np.arange(0, 360, 1.0))}/360 ARC {arc_score(a)}/360 |Q| {int(a["Qm"].sum())} PLE {"SAT" if ple_sat(X) else "UNSAT"}', flush=True)
main()
