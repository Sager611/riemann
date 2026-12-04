"""realise.py (agent geo5): numerical realisability in R^4 of a list-colour constraint system (H, F) at threshold T in the Open5 domain.
Variables: contacts p_0..p_4 in R^4, weights lam (sum 1, >= LMIN), radius r in [RLO, RHI], points x_1..x_k.  Constraints:
|p_a|^2 = r, sum lam_a p_a = 0, |p_a - p_b|^2 <= 1, SEP-1c clustering (contacts of different clusters >= 1/2 apart; a merged
cluster {3,4} has its two contacts < 1/2 apart), |x_i|^2 <= r, all point-point and point-contact squared distances <= 1, and with
slack t: edges |x_i - x_j|^2 >= T^2 + t, far relations |x_i - p|^2 >= T^2 + t (p = the cluster's contact; for a merged cluster a
representative chosen at random per start).  Maximise t (SLSQP, multistart: half random configurations, half perturbed regular
simplices with each point started in its far region).  t > 0 = numerical realisation; t < 0 robustly = candidate non-realisable.
Module: solve(sysrec, T, starts, seed, clusters) -> (t, z, start) or None"""
import numpy as np
from scipy.optimize import minimize

RLO, RHI, LMIN = 0.3, 0.375, 1e-3
E5 = np.eye(5) - 0.2; _U, _S, _ = np.linalg.svd(E5); REG = _U[:, :4] * _S[:4]; REG /= np.linalg.norm(REG, axis=1, keepdims=True)


def unpack(z, k):
    P = z[:20].reshape(5, 4); lam = z[20:25]; r = z[25]; X = z[26:26 + 4 * k].reshape(k, 4); t = z[26 + 4 * k]
    return P, lam, r, X, t


def solve(sysrec, T, starts=20, seed=0, clusters=None, rrange=(RLO, RHI), maxiter=500, lmin=LMIN):
    k = sysrec['k']; E = sysrec['edges']; F = sysrec['F']; T2 = T * T
    if clusters is None: clusters = [[a] for a in range(5)]
    rng = np.random.default_rng(seed)
    iu = [(a, b) for a in range(5) for b in range(a + 1, 5)]
    cl_of = {a: i for i, c in enumerate(clusters) for a in c}
    def make(rep):
        def cons_ineq(z):
            P, lam, r, X, t = unpack(z, k)
            out = []
            for a, b in iu:
                d = ((P[a] - P[b]) ** 2).sum(); out.append(1 - d)
                out.append(d - 0.25 if cl_of[a] != cl_of[b] else 0.25 - d)
            out.extend(r - (X ** 2).sum(1))
            D = ((X[:, None] - X[None]) ** 2).sum(2)
            for i in range(k):
                for j in range(i + 1, k): out.append(1 - D[i, j])
            DP = ((X[:, None] - P[None]) ** 2).sum(2)
            out.extend((1 - DP).ravel())
            for i, j in E: out.append(D[i, j] - T2 - t)
            for i in range(k):
                for a in F[i]: out.append(DP[i, rep[(i, a)]] - T2 - t)
            out.extend(lam - lmin); out.append(r - rrange[0]); out.append(rrange[1] - r)
            return np.array(out)
        return cons_ineq
    def cons_eq(z):
        P, lam, r, X, t = unpack(z, k)
        return np.concatenate([(P ** 2).sum(1) - r, lam @ P, [lam.sum() - 1]])
    best = None
    for s in range(starts):
        rep = {(i, a): int(rng.choice(clusters[a])) for i in range(k) for a in F[i]}
        cons_ineq = make(rep)
        r0 = rng.uniform(*rrange)
        if s % 2 == 0:
            while True:
                U = rng.normal(size=(5, 4)); U /= np.linalg.norm(U, axis=1)[:, None]
                A = np.vstack([U.T, np.ones(5)]); lam0 = np.linalg.lstsq(A, np.r_[0, 0, 0, 0, 1], rcond=None)[0]
                if (lam0 > 0.02).all(): break
            X0 = rng.normal(size=(k, 4)); X0 *= (np.sqrt(r0) * rng.uniform(0.5, 1, size=k) / np.linalg.norm(X0, axis=1))[:, None]
        else:
            Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
            U = REG @ Q + rng.normal(scale=0.15, size=(5, 4)); U /= np.linalg.norm(U, axis=1)[:, None]
            A = np.vstack([U.T, np.ones(5)]); lam0 = np.linalg.lstsq(A, np.r_[0, 0, 0, 0, 1], rcond=None)[0]
            lam0 = np.clip(lam0, 0.02, None); lam0 /= lam0.sum()
            X0 = np.zeros((k, 4))
            for i in range(k):
                v = -U[[rep[(i, a)] for a in F[i]]].sum(0) if F[i] else rng.normal(size=4)
                v = v / (np.linalg.norm(v) + 1e-12) + rng.normal(scale=0.4, size=4); X0[i] = np.sqrt(r0) * 0.97 * v / np.linalg.norm(v)
        P0 = U * np.sqrt(r0)
        z0 = np.concatenate([P0.ravel(), lam0, [r0], X0.ravel(), [-1.0]])
        try:
            res = minimize(lambda z: -z[-1], z0, jac=lambda z: np.r_[np.zeros(len(z) - 1), -1.0], method='SLSQP',
                           constraints=[{'type': 'ineq', 'fun': cons_ineq}, {'type': 'eq', 'fun': cons_eq}], options={'maxiter': maxiter, 'ftol': 1e-12})
        except Exception:
            continue
        z = res.x
        zt = z.copy(); zt[-1] = -10; feas = min(cons_ineq(zt).min(), -np.abs(cons_eq(z)).max())
        t = z[-1]
        if feas > -1e-7 and (best is None or t > best[0]): best = (t, z, s, rep)
    return best

