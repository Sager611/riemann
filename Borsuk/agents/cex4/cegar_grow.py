#!/usr/bin/env python3
"""cex4 CEGAR growth (Route 1, numerical exploration).

State: X (N x 4), designated unit edges E (kept at distance exactly 1), all other pairs <= 1.
Loop: SAT 5-colouring c of the diameter graph -> kill candidates p (points at distance 1 from 4 points of 4 distinct
colours = intersection of 4 unit spheres) scored by defect = 1 - max |p - q| over q of the missing colour -> add p with
5 designated edges and re-solve the realisation with ALL points movable (penalty L-BFGS + Gauss-Newton polish on the
active set) -> accept if every designated pair is at distance 1 (|d^2-1| < 1e-11) and every other pair <= 1 + 1e-11.
Tracks N, |E|, rigidity slack (4N - 10 - rank), circumradius^2 r, max clique hint, number of colourings tried.
Usage: cegar_grow.py START.npy OUT_PREFIX MAXSTEP SEED [NCAND]
START.npy: N x 4 array of a diameter-1 set (designated edges = pairs with |d^2 - 1| < 1e-9)."""
import sys, json, itertools, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153

K = 5


def d2m(X):
    n = (X * X).sum(1)
    return n[:, None] + n[None, :] - 2 * X @ X.T


def edges_of(X, tol=1e-9):
    D = d2m(X); iu = np.triu_indices(len(X), 1)
    m = np.abs(D[iu] - 1) < tol
    return [(int(i), int(j)) for i, j in zip(iu[0][m], iu[1][m])]


def colour(N, E, forbid=()):
    """K-colouring by SAT; forbid = list of colourings (as tuples) to exclude (up to nothing)."""
    s = Cadical153(); v = lambda i, c: i * K + c + 1
    for i in range(N):
        s.add_clause([v(i, c) for c in range(K)])
    for (i, j) in E:
        for c in range(K):
            s.add_clause([-v(i, c), -v(j, c)])
    for col in forbid:
        s.add_clause([-v(i, col[i]) for i in range(N)])
    if not s.solve():
        s.delete(); return None
    m = set(l for l in s.get_model() if l > 0); s.delete()
    return [next(c for c in range(K) if v(i, c) in m) for i in range(N)]


def circumr2(X):
    c0 = X.mean(0)
    f = lambda z: z[4]
    cons = [{'type': 'ineq', 'fun': lambda z: z[4] - ((X - z[:4]) ** 2).sum(1)}]
    z0 = np.r_[c0, ((X - c0) ** 2).sum(1).max()]
    r = minimize(f, z0, constraints=cons, method='SLSQP', options={'ftol': 1e-14, 'maxiter': 500})
    return float(r.x[4]), r.x[:4]


def rig_slack(X, E):
    N = len(X)
    if not E: return 4 * N - 10
    R = np.zeros((len(E), 4 * N))
    for k, (i, j) in enumerate(E):
        d = X[i] - X[j]; R[k, 4 * i:4 * i + 4] = d; R[k, 4 * j:4 * j + 4] = -d
    rk = np.linalg.matrix_rank(R, tol=1e-8)
    return int(4 * N - 10 - rk), int(len(E) - rk)   # internal dof, number of independent stresses


def null4(M):
    """unit normals to the 3 rows of M (batch B x 3 x 4) via cofactors."""
    B = M.shape[0]; n = np.zeros((B, 4))
    for k in range(4):
        cols = [c for c in range(4) if c != k]
        n[:, k] = (-1) ** k * np.linalg.det(M[:, :, cols])
    nn = np.linalg.norm(n, axis=1); return n / np.maximum(nn, 1e-300)[:, None], nn


def kill_candidates(X, col, eps=0.05, top=60):
    N = len(X); col = np.array(col); cls = [np.flatnonzero(col == c) for c in range(K)]
    out = []
    for miss in range(K):
        others = [c for c in range(K) if c != miss]
        if any(len(cls[c]) == 0 for c in others) or len(cls[miss]) == 0: continue
        quads = np.array(list(itertools.product(*[cls[c] for c in others])))
        if len(quads) == 0: continue
        A = X[quads[:, 0]]; M = X[quads[:, 1:]] - A[:, None, :]
        G = M @ np.transpose(M, (0, 2, 1)); rhs = 0.5 * (M * M).sum(2)
        ok = np.abs(np.linalg.det(G)) > 1e-12
        quads, A, M, G, rhs = quads[ok], A[ok], M[ok], G[ok], rhs[ok]
        lam = np.linalg.solve(G, rhs[..., None])[..., 0]
        o = A + (lam[:, :, None] * M).sum(1); rho2 = ((o - A) ** 2).sum(1)
        ok = rho2 < 1; quads, o, M, rho2 = quads[ok], o[ok], M[ok], rho2[ok]
        n, _ = null4(M); h = np.sqrt(1 - rho2)
        for sg in (1, -1):
            P = o + sg * h[:, None] * n
            D = np.sqrt(np.maximum(((P[:, None, :] - X[None]) ** 2).sum(2), 0))
            viol = np.maximum(D - 1, 0).max(1)
            Dm = D[:, cls[miss]]; Dm = np.where(Dm <= 1 + eps, Dm, -1)
            qi = Dm.argmax(1); best = Dm[np.arange(len(P)), qi]
            score = (1 - best) + 5 * viol
            good = (best > 0) & (viol < eps)
            for t in np.flatnonzero(good):
                out.append((float(score[t]), P[t].copy(), [int(x) for x in quads[t]] + [int(cls[miss][qi[t]])], float(viol[t]), float(1 - best[t])))
    out.sort(key=lambda z: z[0])
    return out[:top]


RMAX = float(__import__('os').environ.get('RMAX', '0.384'))


def realise(Y0, E, mu=1e-3, tol=1e-11, iters=60, rmax=None):
    """move all points: designated pairs E at distance 1, all others <= 1, all points in B(c, sqrt(rmax)) (c free).
    Returns (Y, E_final) or (None, info)."""
    rmax = RMAX if rmax is None else rmax
    N = len(Y0); Es = set(E); iu = np.triu_indices(N, 1)
    isE = np.array([(int(i), int(j)) in Es for i, j in zip(*iu)])
    _, c0 = circumr2(Y0)
    def f(z, mu_):
        Y = z[:4 * N].reshape(N, 4); c = z[4 * N:]; D = Y[iu[0]] - Y[iu[1]]; s = (D * D).sum(1) - 1
        r = np.where(isE, s, np.maximum(s, 0)); val = (r * r).sum() + mu_ * ((z[:4 * N] - Y0.ravel()) ** 2).sum()
        G = (4 * r)[:, None] * D; g = np.zeros((N, 4)); np.add.at(g, iu[0], G); np.add.at(g, iu[1], -G)
        W = Y - c; q = np.maximum((W * W).sum(1) - rmax, 0); val += (q * q).sum()
        g += (4 * q)[:, None] * W; gc = -((4 * q)[:, None] * W).sum(0)
        return val, np.r_[g.ravel() + 2 * mu_ * (z[:4 * N] - Y0.ravel()), gc]
    z = np.r_[Y0.ravel(), c0]
    for mu_ in (mu, 1e-6, 0.0):
        res = minimize(f, z, args=(mu_,), jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-15, 'ftol': 1e-18})
        z = res.x
    Y = z[:4 * N].reshape(N, 4)
    # active set: designated + any pair that wants to exceed 1
    for it in range(iters):
        D2 = d2m(Y)
        act = [(i, j) for (i, j) in zip(*iu) if (int(i), int(j)) in Es or D2[i, j] > 1 - 1e-9]
        r = np.array([D2[i, j] - 1 for (i, j) in act])
        if np.abs(r).max() < tol:
            break
        J = np.zeros((len(act), 4 * N))
        for k, (i, j) in enumerate(act):
            d = Y[i] - Y[j]; J[k, 4 * i:4 * i + 4] = 2 * d; J[k, 4 * j:4 * j + 4] = -2 * d
        dz = -np.linalg.lstsq(J, r, rcond=None)[0]
        Y = Y + dz.reshape(N, 4)
    D2 = d2m(Y); offE = np.array([D2[i, j] for (i, j) in zip(*iu) if (int(i), int(j)) not in Es])
    eE = np.array([D2[i, j] - 1 for (i, j) in Es]) if Es else np.zeros(1)
    r2, _ = circumr2(Y)
    if np.abs(eE).max() < tol and (len(offE) == 0 or offE.max() < 1 + tol) and r2 <= rmax + 1e-7:
        return Y, edges_of(Y, 1e-9)
    return None, {'edge_err': float(np.abs(eE).max()), 'off_max': float(offE.max()) if len(offE) else 0.0}


def main():
    start, pre, MAXSTEP, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    NC = int(sys.argv[5]) if len(sys.argv) > 5 else 12
    rng = np.random.default_rng(seed)
    X = np.load(start).astype(float); E = edges_of(X)
    log = open(pre + '.jsonl', 'a'); t0 = time.time()
    for step in range(MAXSTEP):
        N = len(X); col = colour(N, E)
        r2, _ = circumr2(X); sl, st = rig_slack(X, E)
        deg = np.bincount(np.array(E).ravel(), minlength=N) if E else np.zeros(N, int)
        rec = {'step': step, 'N': N, 'E': len(E), 'slack': int(sl), 'stress': int(st), 'r': round(r2, 5), 'mindeg': int(deg.min()), 'maxdeg': int(deg.max()), 'sec': round(time.time() - t0, 1)}
        if col is None:
            rec['result'] = 'NOT_5_COLOURABLE'; print(json.dumps(rec)); log.write(json.dumps(rec) + '\n'); np.save(pre + '_final.npy', X); return
        cands = kill_candidates(X, col)
        rec['ncand'] = len(cands); rec['best_score'] = round(cands[0][0], 6) if cands else None
        done = False
        for (sc, p, nb, viol, dfc) in cands[:NC]:
            Y0 = np.vstack([X, p]); E0 = E + [(int(q), N) for q in nb]
            Y, info = realise(Y0, E0)
            if Y is not None and all(abs(((Y[q] - Y[N]) ** 2).sum() - 1) < 1e-10 for q in nb):
                newE = info
                c2 = colour(N + 1, newE)
                rec.update({'added': True, 'score': round(sc, 6), 'nbrs': nb, 'move': round(float(np.abs(Y[:N] - X).max()), 6), 'E_after': len(newE)})
                X, E = Y, newE; done = True; break
        if not done:
            rec['added'] = False
        print(json.dumps(rec)); sys.stdout.flush(); log.write(json.dumps(rec) + '\n'); log.flush()
        if not done:
            np.save(pre + '_stuck.npy', X); return
        np.save(pre + '_cur.npy', X)


if __name__ == '__main__':
    main()
