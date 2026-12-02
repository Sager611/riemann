#!/usr/bin/env python3
"""crux_mfan.py - can one diameter-1 set block m fixed fans at the type-3 crux?  (agent crux)

Body: K inside Omega = B(0, R) cap_j B(P_j, 1) cap {|x3| <= 1/2} cap {t-1 <= x4 <= t}, contacts P_j = R(cos, sin, 0, 0) at
angles 0, 120, 240 (r = 1/3 unless R2 given), frame witnesses p+ = (ap, 1/2, zp), p- = p+ - e3, q+ = (aq, yq, t), q- = q+ - e4
(they pin h(+-e3) = 1/2, h(e4) = t <= 1/2 for every completion).  Fan i: regular-simplex cones about apex c_i with rotation
Q_i (cone k = {x : <x - c_i, w_ik - w_il> >= 0 for all l}).  The adversary picks, for every fan, a cone k_i and two points x_i, y_i
in that cone, and maximises s = min_i |x_i - y_i|^2 subject to: all points (x_i, y_i, witnesses) in Omega and pairwise
distances <= 1 except the pairs (x_i, y_i).  s >= 1 gives a diameter-1 set on which every one of the m fans fails.
Fans that put two contacts in one cone are rejected (T itself blocks them).
Usage: crux_mfan.py M NSTART SEED [FANFILE.npy] [R2]   (FANFILE: array (M, 5, 4) cone directions + (M, 4) apexes, npz)"""
import sys, os, json, numpy as np
from scipy.optimize import minimize
M, NS, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
FANF = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != '-' else None
r = float(sys.argv[5]) if len(sys.argv) > 5 else 1 / 3
ANG = [float(v) for v in sys.argv[6].split(',')] if len(sys.argv) > 6 else [0, 120, 240]
R = np.sqrt(r); rng = np.random.default_rng(seed)
th = np.radians(ANG); P = np.c_[R * np.cos(th), R * np.sin(th), np.zeros(3), np.zeros(3)]
assert np.max(np.linalg.norm(P[:, None] - P[None], axis=2)) <= 1 + 1e-9, 'contact edge > 1'
E5 = np.eye(5) - 1 / 5; U_, s_, _ = np.linalg.svd(E5); V5 = U_[:, :4] * s_[:4]; V5 /= np.linalg.norm(V5, axis=1)[:, None]

def cone_of(z, W, c):
    return int(np.argmax(W @ (z - c)))

def valid(W, c):
    ks = [cone_of(p, W, c) for p in P]
    return len(set(ks)) == 3

if FANF:
    D = np.load(FANF); Ws, Cs = D['W'][:M], D['C'][:M]
else:
    Ws, Cs = [], []
    while len(Ws) < M:
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4))); W = V5 @ Q.T; c = np.zeros(4)
        if valid(W, c): Ws.append(W); Cs.append(c)
    Ws, Cs = np.array(Ws), np.array(Cs)

# variables: X (M,4), Y (M,4), ap (2), zp, aq (2), yq, t, [r, th2, th3], s
FREE = os.environ.get('FREECONF'); RLO = float(FREE) if FREE else None
NV = 8 * M + 8 + (3 if FREE else 0)
def contacts(z):
    if not FREE: return P, r
    rr, t2, t3 = z[-4], z[-3], z[-2]; RR = np.sqrt(max(rr, 1e-9))
    th_ = np.array([0.0, t2, t3]); return np.c_[RR * np.cos(th_), RR * np.sin(th_), np.zeros(3), np.zeros(3)], rr
def unpack(z):
    X = z[:4 * M].reshape(M, 4); Y = z[4 * M:8 * M].reshape(M, 4); w = z[8 * M:]
    ap, zp, aq, yq, t, s = w[0:2], w[2], w[3:5], w[5], w[6], w[-1]
    pp = np.r_[ap, 0.5, zp]; pm = pp - np.array([0, 0, 1.0, 0]); qp = np.r_[aq, yq, t]; qm = qp - np.array([0, 0, 0, 1.0])
    return X, Y, np.vstack([pp, pm, qp, qm]), t, s

iu_cache = {}
def ineq(z, ks):
    X, Y, Wt, t, s = unpack(z)
    PP, rr = contacts(z)
    Z = np.vstack([X, Y, Wt])                       # all points
    n = len(Z)
    out = [rr - np.sum(Z ** 2, 1)]
    for p in PP: out.append(1 - np.sum((Z - p) ** 2, 1))
    out += [0.5 - Z[:, 2], 0.5 + Z[:, 2], t - Z[:, 3], Z[:, 3] - t + 1, [0.5 - t, t - (1 - np.sqrt(max(rr, 1e-9)))]]
    if FREE:
        t2, t3 = z[-3], z[-2]
        D = np.sum((PP[:, None] - PP[None]) ** 2, 2)
        out += [[1 - D[0, 1], 1 - D[1, 2], 1 - D[0, 2], rr - RLO, 1 / 3 - rr, t2, t3 - t2, np.pi - t2, np.pi - (t3 - t2), np.pi - (2 * np.pi - t3)]]
    G = Z @ Z.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    if n not in iu_cache:
        iu = np.triu_indices(n, 1); keep = ~((iu[0] < M) & (iu[1] == iu[0] + M)); iu_cache[n] = (iu[0][keep], iu[1][keep])
    a, b = iu_cache[n]
    out.append(1 - D2[a, b])
    out.append(np.sum((X - Y) ** 2, 1) - s)
    for i in range(M):
        W, c, k = Ws[i], Cs[i], ks[i]
        for v in (X[i], Y[i]):
            out.append(np.array([(W[k] - W[l]) @ (v - c) for l in range(5) if l != k]))
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])

def sample_omega(n, t):
    out = []
    while len(out) < n:
        V = rng.uniform(-R, R, (4000, 4)); V[:, 3] = rng.uniform(t - 1, t, 4000)
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1) & (np.abs(V[:, 2]) <= 0.5)
        out.extend(V[ok][:n - len(out)])
    return np.array(out)

def solve(z0, ks, Mk):
    global M
    Msave = M; M = Mk
    try:
        nv = 8 * Mk + 8
        res = minimize(lambda z: -z[-1], z0, jac=lambda z: np.r_[np.zeros(nv - 1), -1.0],
                       constraints=[{'type': 'ineq', 'fun': lambda z: ineq(z, ks)}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-10})
        z = res.x; viol = max(0, -np.min(ineq(z, ks)))
    finally:
        M = Msave
    return z, viol

def pack(X, Y, w): return np.r_[X.ravel(), Y.ravel(), w]

if os.environ.get('GREEDY') == '1':
    Wall, Call = Ws.copy(), Cs.copy(); Mall = M
    best = (-1, None, None)
    for st in range(NS):
        t = rng.uniform(1 - R, 0.5); S = sample_omega(4000, t)
        X = np.zeros((0, 4)); Y = np.zeros((0, 4)); ks = []
        w = np.r_[0.1 * rng.normal(size=2), 0.1 * rng.normal(), 0.1 * rng.normal(size=2), 0.1 * rng.normal(), t, 1.0]
        order = rng.permutation(Mall)
        for step, i in enumerate(order):
            Ws, Cs = Wall[order[:step + 1]], Call[order[:step + 1]]
            cand = []
            for k in range(5):
                lab = np.argmax((S - Call[i]) @ Wall[i].T, 1); idx = np.flatnonzero(lab == k)
                if len(idx) < 2: continue
                sub = rng.choice(idx, min(250, len(idx)), replace=False); Ssub = S[sub]
                G = Ssub @ Ssub.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
                if len(X):   # prefer pairs compatible with the current points
                    pen = np.maximum(0, np.sum((Ssub[:, None] - np.vstack([X, Y])[None]) ** 2, 2) - 1).sum(1)
                    D2 = D2 - 3 * (pen[:, None] + pen[None])
                a, b = np.unravel_index(np.argmax(D2), D2.shape)
                Xn = np.vstack([X, Ssub[a]]); Yn = np.vstack([Y, Ssub[b]])
                z0 = pack(Xn, Yn, np.r_[w[:-1], min(w[-1], float(np.sum((Ssub[a] - Ssub[b]) ** 2)))])
                z, viol = solve(z0, ks + [k], step + 1)
                if viol < 1e-7: cand.append((z[-1], k, z))
            if not cand: break
            sv, k, z = max(cand, key=lambda c: c[0]); ks.append(k)
            Xc = z[:4 * (step + 1)].reshape(step + 1, 4); Yc = z[4 * (step + 1):8 * (step + 1)].reshape(step + 1, 4)
            X, Y, w = Xc, Yc, z[8 * (step + 1):]
            print(json.dumps({'start': st, 'fans': step + 1, 's': round(float(np.sqrt(max(sv, 0))), 5)}), flush=True)
            if sv < 0.9 ** 2: break
        if len(ks) == Mall and w[-1] > best[0]:
            best = (w[-1], np.r_[X.ravel(), Y.ravel(), w], [int(order[j]) for j in range(Mall)], list(ks))
    Ws, Cs = Wall, Call
    sv = best[0]
    print(json.dumps({'M': Mall, 'seed': seed, 'r': r, 'mode': 'greedy', 'best_min_pair_dist': round(float(np.sqrt(max(sv, 0))), 6) if sv > 0 else None}))
    OUT = os.environ.get('OUTDIR', 'Borsuk/agents/crux/out'); os.makedirs(OUT, exist_ok=True)
    np.savez('%s/mfang_M%d_s%d.npz' % (OUT, Mall, seed), W=Ws, C=Cs, z=best[1] if best[1] is not None else np.zeros(1),
             order=np.array(best[2] if best[2] else []), ks=np.array(best[3] if best[3] else []))
    sys.exit()

best = (-1, None, None)
for st in range(NS):
    t = rng.uniform(1 - R, 0.5)
    S = sample_omega(3000, t)
    X0 = np.zeros((M, 4)); Y0 = np.zeros((M, 4)); ks = []
    for i in range(M):
        # start: the farthest sampled pair inside a random cone of fan i (among a random subset)
        lab = np.argmax((S - Cs[i]) @ Ws[i].T, 1); k = int(rng.integers(5)); idx = np.flatnonzero(lab == k)
        if len(idx) < 2: k = int(np.bincount(lab).argmax()); idx = np.flatnonzero(lab == k)
        sub = rng.choice(idx, min(300, len(idx)), replace=False); Ssub = S[sub]
        G = Ssub @ Ssub.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
        a, b = np.unravel_index(np.argmax(D2 + rng.uniform(0, 0.05, D2.shape)), D2.shape)
        X0[i], Y0[i] = Ssub[a], Ssub[b]; ks.append(k)
    w0 = np.r_[0.1 * rng.normal(size=2), 0.1 * rng.normal(), 0.1 * rng.normal(size=2), 0.1 * rng.normal(), t, 0.5]
    if FREE: w0 = np.r_[w0[:-1], r, np.radians(120), np.radians(240), w0[-1]]
    z0 = np.r_[X0.ravel(), Y0.ravel(), w0]
    res = minimize(lambda z: -z[-1], z0, jac=lambda z: np.r_[np.zeros(NV - 1), -1.0],
                   constraints=[{'type': 'ineq', 'fun': lambda z: ineq(z, ks)}], method='SLSQP', options={'maxiter': 600, 'ftol': 1e-10})
    z = res.x; viol = max(0, -np.min(ineq(z, ks)))
    sval = z[-1]
    if viol < 1e-7 and sval > best[0]: best = (sval, z.copy(), list(ks))
    print(json.dumps({'start': st, 's': round(float(np.sqrt(max(sval, 0))), 5), 'viol': float(viol)}), flush=True)
sv, z, ks = best
out = {'M': M, 'seed': seed, 'r': r, 'best_min_pair_dist': round(float(np.sqrt(max(sv, 0))), 6) if z is not None else None, 'cones': ks}
print(json.dumps(out))
OUT = os.environ.get('OUTDIR', 'Borsuk/agents/crux/out'); os.makedirs(OUT, exist_ok=True)
np.savez('%s/mfan_M%d_s%d.npz' % (OUT, M, seed), W=Ws, C=Cs, z=z if z is not None else np.zeros(1), ks=np.array(ks if ks else []))
