#!/usr/bin/env python3
"""fanblock.py (agent crux3): can ONE diameter-1 set block M simplex fans with free apex + rotation?

Setting: contacts P (3 points on a great circle of S(0,R), r = R^2), K inside Omega = B(0,R) cap_k B(P_k,1), no frame.
Fan i: apex c_i, cone directions W_i (5x4 regular simplex rotated); cone k = {x : <x - c_i, W_ik - W_il> >= 0 all l}.
Greedy adversary (as crux_mfan GREEDY, but analytic Jacobians, no frame): fans are added one by one; for each new fan
and each cone k a far sampled pair inside the cone starts SLSQP maximising s = min_i |x_i - y_i|^2 subject to: all points
in Omega, pairwise distances <= 1 except the designated pairs, designated pair i inside its cone of fan i.
s >= 1 for all M fans => a diameter-1 set (K = contacts + points) on which every one of the M fans fails.
Usage: fanblock.py r M NSTART SEED APEXSCALE [ANG=0,120,240]
Output: JSON lines per greedy step; final line {'r','M','apex','best_fans_blocked','s_at_best'}.
"""
import sys, json, numpy as np
from scipy.optimize import minimize

r = float(sys.argv[1]); M = int(sys.argv[2]); NS = int(sys.argv[3]); seed = int(sys.argv[4]); AS = float(sys.argv[5])
ANG = [float(v) for v in sys.argv[6].split(',')] if len(sys.argv) > 6 else [0.0, 120.0, 240.0]
R = np.sqrt(r); rng = np.random.default_rng(seed)
th = np.radians(ANG); P = np.c_[R * np.cos(th), R * np.sin(th), np.zeros(3), np.zeros(3)]
assert np.max(np.linalg.norm(P[:, None] - P[None], axis=2)) <= 1 + 1e-12
E5 = np.eye(5) - 1 / 5; U_, s_, _ = np.linalg.svd(E5); V5 = U_[:, :4] * s_[:4]; V5 /= np.linalg.norm(V5, axis=1)[:, None]

def rand_fan():
    Q, Rq = np.linalg.qr(rng.normal(size=(4, 4))); Q = Q * np.sign(np.diag(Rq))
    a = rng.normal(size=4); a *= AS * rng.uniform() ** 0.25 / np.linalg.norm(a)
    return V5 @ Q.T, a

def sample_omega(n):
    out = []
    while len(out) < n:
        V = rng.normal(size=(20000, 4)); V /= np.linalg.norm(V, axis=1)[:, None]; V *= R * (1.0 if SPH else rng.uniform(size=(20000, 1)) ** 0.25)
        ok = np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1)
        out.extend(V[ok][:n - len(out)])
    return np.array(out)

SPH = __import__('os').environ.get('SPH') == '1'
def make_cons(m, ks, Ws, Cs):
    npnt = 2 * m; nv = 4 * npnt + 1
    iu = np.triu_indices(npnt, 1); keep = ~((iu[0] < m) & (iu[1] == iu[0] + m)); ia, ib = iu[0][keep], iu[1][keep]
    A_cone = []; b_cone = []
    for i in range(m):
        W, c, k = Ws[i], Cs[i], ks[i]
        G = np.array([W[k] - W[l] for l in range(5) if l != k])
        for pidx in (i, i + m):
            A_cone.append((pidx, G)); b_cone.append(G @ c)
    def fun(z):
        Z = z[:-1].reshape(npnt, 4); s = z[-1]
        o1 = r - np.sum(Z ** 2, 1)
        o2 = (1 - np.sum((Z[:, None] - P[None]) ** 2, 2)).ravel()
        D = Z[ia] - Z[ib]; o3 = 1 - np.sum(D ** 2, 1)
        X, Y = Z[:m], Z[m:]; o4 = np.sum((X - Y) ** 2, 1) - s
        o5 = np.concatenate([G @ Z[pidx] - bb for (pidx, G), bb in zip(A_cone, b_cone)])
        if SPH: return np.concatenate([o1, o2, o3, o4, o5, -o1])
        return np.concatenate([o1, o2, o3, o4, o5])
    def jac(z):
        Z = z[:-1].reshape(npnt, 4)
        rows = []
        J1 = np.zeros((npnt, nv));
        for p in range(npnt): J1[p, 4 * p:4 * p + 4] = -2 * Z[p]
        J2 = np.zeros((npnt * 3, nv))
        for p in range(npnt):
            for k in range(3): J2[3 * p + k, 4 * p:4 * p + 4] = -2 * (Z[p] - P[k])
        J3 = np.zeros((len(ia), nv)); D = Z[ia] - Z[ib]
        for t in range(len(ia)):
            J3[t, 4 * ia[t]:4 * ia[t] + 4] = -2 * D[t]; J3[t, 4 * ib[t]:4 * ib[t] + 4] = 2 * D[t]
        J4 = np.zeros((m, nv)); X, Y = Z[:m], Z[m:]
        for i in range(m):
            J4[i, 4 * i:4 * i + 4] = 2 * (X[i] - Y[i]); J4[i, 4 * (i + m):4 * (i + m) + 4] = -2 * (X[i] - Y[i]); J4[i, -1] = -1
        J5 = []
        for (pidx, G) in A_cone:
            Jb = np.zeros((4, nv)); Jb[:, 4 * pidx:4 * pidx + 4] = G; J5.append(Jb)
        if SPH: return np.vstack([J1, J2, J3, J4] + J5 + [-J1])
        return np.vstack([J1, J2, J3, J4] + J5)
    return fun, jac, nv

def solve(X, Y, ks, Ws, Cs, s0):
    m = len(ks); fun, jac, nv = make_cons(m, ks, Ws, Cs)
    z0 = np.r_[np.vstack([X, Y]).ravel(), s0]
    obj = lambda z: -z[-1]; gobj = lambda z: np.r_[np.zeros(nv - 1), -1.0]
    res = minimize(obj, z0, jac=gobj, constraints=[{'type': 'ineq', 'fun': fun, 'jac': jac}], method='SLSQP',
                   options={'maxiter': 400, 'ftol': 1e-11})
    z = res.x; viol = max(0.0, -float(np.min(fun(z))))
    Z = z[:-1].reshape(2 * m, 4)
    return Z[:m], Z[m:], z[-1], viol

fans = [rand_fan() for _ in range(M)]
Wall = np.array([f[0] for f in fans]); Call = np.array([f[1] for f in fans])
best = (0, 0.0, None)
OUTF = __import__('os').environ.get('SAVE')
for st in range(NS):
    S = sample_omega(4000)
    X = np.zeros((0, 4)); Y = np.zeros((0, 4)); ks = []; order = rng.permutation(M); sv = 2.0
    nblk = 0
    for step, i in enumerate(order):
        Ws, Cs = Wall[order[:step + 1]], Call[order[:step + 1]]
        cand = []
        lab = np.argmax((S - Call[i]) @ Wall[i].T, 1)
        for k in range(5):
            idx = np.flatnonzero(lab == k)
            if len(idx) < 2: continue
            sub = rng.choice(idx, min(300, len(idx)), replace=False); Ss = S[sub]
            G = Ss @ Ss.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
            if len(X):
                pen = np.maximum(0, np.sum((Ss[:, None] - np.vstack([X, Y])[None]) ** 2, 2) - 1).sum(1)
                D2 = D2 - 3 * (pen[:, None] + pen[None])
            a, b = np.unravel_index(np.argmax(D2), D2.shape)
            Xn = np.vstack([X, Ss[a]]); Yn = np.vstack([Y, Ss[b]])
            s0 = min(sv, float(np.sum((Ss[a] - Ss[b]) ** 2)))
            Xs, Ys, s, viol = solve(Xn, Yn, ks + [k], Ws, Cs, s0)
            if viol < 1e-8: cand.append((s, k, Xs, Ys))
        if not cand: break
        s, k, Xs, Ys = max(cand, key=lambda c: c[0])
        ks.append(k); X, Y, sv = Xs, Ys, s
        print(json.dumps({'start': st, 'fans': step + 1, 'min_pair': round(float(np.sqrt(max(s, 0))), 5)}), flush=True)
        if s >= 1 - 1e-9: nblk = step + 1
        else: break
        if OUTF and nblk == step + 1:
            np.savez(OUTF, X=X, Y=Y, ks=np.array(ks), order=order[:step + 1], W=Wall, C=Call, P=P, r=r)
    if nblk > best[0]: best = (nblk, float(np.sqrt(max(sv, 0))), None)
print(json.dumps({'r': r, 'M': M, 'apex': AS, 'seed': seed, 'best_fans_blocked': best[0], 'note': 'greedy; blocked = min pair >= 1'}), flush=True)
