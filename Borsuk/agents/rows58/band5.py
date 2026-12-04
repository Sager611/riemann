#!/usr/bin/env python3
"""rows58 port of cex4/band_cegar.py to R^D with K colours (env D, K; default D = 5, K = 6).
cex4 BAND version: conflicts are pairs at distance in [t, HI] (HI = 1 - 1e-9 by default; contact pairs at distance 1 count).
A diameter-1 set never contains pairs > 1, so classes may contain them (crux PAIR.md F3, Lemma B).
UNSAT => no 5-partition of the body avoids the band [t, 1] inside classes (exact-able: rational points, exact distances).
Original description (far version):
cex4: CEGAR with continuous kill points inside a convex outer body
    Omega = B(0, sqrt r) cap_i B(p_i, 1) cap_j {<n_j, x> <= c_j}.
UNSAT: a finite S in Omega whose far graph at threshold t (pairs at distance >= t) is not 5-colourable => beta_5(Omega) >= t.
STALL: a 5-colouring of S that extends greedily to all candidates: heuristic evidence beta_5 < t; the colouring is saved.
Kill point for a colouring c: x in Omega maximising g(x) = min_k max_{y in class k} |x - y| (boundary candidates + SLSQP);
if g < t, the colouring is extended greedily over the candidates (most constrained first) and the first candidate that fits
no class is the kill point (single-point kills miss absorbing classes, e.g. a class {contact} when t > 1).
Incremental CaDiCaL (one vertex + its far edges per step). Contact pairs at distance 1 (up to float noise) count as far for t <= 1.
BODY: EQ:r       equilateral triangle on the circle of radius sqrt r in the x1x2-plane (side sqrt(3r); r = 1/3: unit side)
      TRI:r:A:B  triangle at angles 0, A, A + B degrees on that circle
      suffix +F  adds the one-sided frame x_j <= 1/2 on all Pi coordinates (WLOG by sign choices: width <= 1)
      suffix +F2 two-sided |x_j| <= 1/2 on all Pi coordinates but the last, one-sided on the last (WLOG: a Pi-rotation
                 chosen by the intermediate value theorem balances the support function in D - 3 orthogonal directions)
      suffix +S  restricts to the circumsphere part Omega cap S(0, sqrt r) (candidates and kill points on the sphere)
      JSON path  {"r": r, "P": [[...4], ...], "cuts": [[n1, n2, n3, n4, c], ...]}
r may be a fraction (1/3).
Usage: band_cegar.py BODY t MAXPTS SEED OUTPREFIX [NCAND] [NSEED] [HI]"""
import sys, json, time, os, numpy as np
D = int(os.environ.get('BAND_D', '5')); K = int(os.environ.get('BAND_K', str(D + 1)))
from fractions import Fraction
from scipy.optimize import minimize
from pysat.solvers import Cadical153

def body(spec):
    spec = spec.replace('+S', ''); frame2 = spec.endswith('+F2'); spec = spec[:-3] if frame2 else spec
    frame = spec.endswith('+F'); spec = spec[:-2] if frame else spec
    if spec.startswith('EQ:') or spec.startswith('TRI:'):
        f = spec.split(':'); r = float(Fraction(f[1])); R = np.sqrt(r)
        ang = [0.0, 120.0, 240.0] if f[0] == 'EQ' else [0.0, float(f[2]), float(f[2]) + float(f[3])]
        P = np.array([[R * np.cos(np.radians(a)), R * np.sin(np.radians(a))] + [0.0] * (D - 2) for a in ang]); cuts = []
    else:
        J = json.load(open(spec)); r = float(J['r']); P = np.array(J['P'], float); cuts = [list(map(float, c)) for c in J.get('cuts', [])]
    if frame: cuts += [[0.0] * (2 + j) + [1.0] + [0.0] * (D - 3 - j) + [0.5] for j in range(D - 2)]
    if frame2:   # two-sided |x_j| <= 1/2 for all Pi coordinates but the last (IVT choice of the frame), last one-sided
        cuts += [[0.0] * (2 + j) + [1.0] + [0.0] * (D - 3 - j) + [0.5] for j in range(D - 2)]
        cuts += [[0.0] * (2 + j) + [-1.0] + [0.0] * (D - 3 - j) + [0.5] for j in range(D - 3)]
    return r, P, np.array(cuts, float).reshape(-1, D + 1)

if __name__ == '__main__':
    spec, t = sys.argv[1], float(sys.argv[2]); MAXPTS, seed, outp = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    NC = int(sys.argv[6]) if len(sys.argv) > 6 else 20000; NSEED = int(sys.argv[7]) if len(sys.argv) > 7 else 300
    HI = float(sys.argv[8]) if len(sys.argv) > 8 else 1 - 1e-9
    rng = np.random.default_rng(seed); r, P, CU = body(spec); R = np.sqrt(r); SPH = '+S' in spec
    assert max(np.linalg.norm(P[i] - P[j]) for i in range(len(P)) for j in range(i)) <= 1 + 1e-12
    def feas(x): return np.r_[r - x @ x, 1 - ((P - x) ** 2).sum(1), CU[:, D] - CU[:, :D] @ x]
    def inside(x): return feas(x).min() >= -1e-12
    def ray(d):                                     # boundary point of Omega in the unit directions d (rows)
        s = np.full(len(d), R)
        for p in P:
            dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
        for c in CU:
            dn = d @ c[:D]; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c[D] / dn[pos])
        return d * s[:, None] * (1 - 1e-12)
    if SPH:                                         # sphere part: directions whose sphere point is feasible
        L = []
        while sum(len(x) for x in L) < NC:
            d = rng.normal(size=(20 * NC, D)); d /= np.linalg.norm(d, axis=1, keepdims=True); y = R * d
            ok = (((y[:, None, :] - P[None]) ** 2).sum(-1) <= 1).all(1) & (y @ CU[:, :D].T <= CU[:, D]).all(1)
            L.append(y[ok])
        CAND = np.vstack(L)[:NC]; ray = lambda dd: R * dd
    else:
        d = rng.normal(size=(NC, D)); d /= np.linalg.norm(d, axis=1, keepdims=True); CAND = ray(d)
    poles = ray(np.vstack([s_ * np.eye(D)[j] for j in range(2, D) for s_ in (1.0, -1.0)]))
    if SPH: poles = poles[[inside(p) for p in poles]]
    S = np.vstack([P, poles, CAND[rng.choice(NC, NSEED, replace=False)]])
    DC = np.zeros((NC, MAXPTS + 1), np.float32)       # candidate-to-S distances (columns appended)
    sol = Cadical153(); V = lambda i, c: K * i + c + 1; sym = [False]
    def add_vertex(i):
        x = S[i]; sol.add_clause([V(i, c) for c in range(K)])
        DC[:, i] = np.sqrt(((CAND - x) ** 2).sum(1))
        if i == 0: return 0
        dd = np.sqrt(((S[:i] - x) ** 2).sum(1)); far = (dd >= t) & (dd <= HI)
        if i < len(P): far |= np.abs(dd - 1) <= 1e-9          # exact unit contact pairs are band edges
        nb = np.flatnonzero(far)
        for j in nb.tolist():
            for c in range(K): sol.add_clause([-V(i, c), -V(j, c)])
        if len(nb) and not sym[0]: sol.add_clause([V(int(nb[0]), 0)]); sol.add_clause([V(i, 1)]); sym[0] = True
        return len(nb)
    nE = sum(add_vertex(i) for i in range(len(S)))
    def model(N):
        if not sol.solve(): return None
        mm = set(l for l in sol.get_model() if l > 0); col = np.array([next(c for c in range(K) if V(i, c) in mm) for i in range(N)])
        for c in range(K):                          # every class non-empty (recolour a vertex of a class of size >= 2)
            if not (col == c).any():
                k = np.bincount(col, minlength=K).argmax(); col[np.flatnonzero(col == k)[0]] = c
        return col
    def bmax(Dm):                                   # max distance <= HI (else -1)
        return np.where(Dm <= HI, Dm, -1.0).max(1) if Dm.shape[1] else np.full(Dm.shape[0], -1.0)
    def gval_cand(N, col):
        G = np.full(NC, np.inf, np.float32)
        for k in range(K): G = np.minimum(G, bmax(DC[:, :N][:, col == k]))
        return G
    def gval(x, N, col):
        dd = np.sqrt(((S[:N] - x) ** 2).sum(1)); return min(np.where(dd[col == k] <= HI, dd[col == k], -1.0).max() for k in range(K))
    def kill(N, col):
        G = gval_cand(N, col); order = np.argsort(-G)[:15]; best = (float(G[order[0]]), CAND[order[0]].copy())
        for o in order:
            x = CAND[o].copy(); gx = float(G[o])
            for it in range(2):
                dd = np.sqrt(((x - S[:N]) ** 2).sum(1)); db = np.where(dd <= HI, dd, -1.0)
                wit = [np.flatnonzero(col == k)[np.argmax(db[col == k])] for k in range(K)]
                cons = [{'type': 'ineq', 'fun': lambda z: feas(z[:D])}] + ([{'type': 'eq', 'fun': lambda z: z[:D] @ z[:D] - r}] if SPH else []) + [
                        {'type': 'ineq', 'fun': lambda z, wit=wit: ((z[:D] - S[wit]) ** 2).sum(1) - z[D] ** 2},
                        {'type': 'ineq', 'fun': lambda z, wit=wit: HI * HI - ((z[:D] - S[wit]) ** 2).sum(1)}]
                res = minimize(lambda z: -z[D], np.r_[x, gx], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-13})
                y = res.x[:D]
                if SPH: y = y * (R / np.linalg.norm(y)) * (1 - 1e-13)
                if inside(y):
                    gy = gval(y, N, col)
                    if gy > best[0]: best = (gy, y.copy())
                    x, gx = y, gy
        return best
    def greedy(N, col):
        M = np.stack([bmax(DC[:, :N][:, col == k]) for k in range(K)], 1).astype(np.float32)
        G = M.min(1); order = np.argsort(-G)
        for o in order.tolist():
            ok = np.flatnonzero(M[o] < t)
            if len(ok) == 0: return CAND[o].copy()
            k = ok[np.argmin(M[o, ok])]
            dn = np.sqrt(((CAND - CAND[o]) ** 2).sum(1)); M[:, k] = np.maximum(M[:, k], np.where(dn <= HI, dn, -1.0).astype(np.float32))
        return None
    t0 = time.time(); res = 'MAXPTS'; N = len(S); S = np.vstack([S, np.zeros((MAXPTS + 1 - N, D))]); col = None
    while N < MAXPTS:
        col = model(N)
        if col is None: res = 'UNSAT'; break
        g, x = kill(N, col)
        if g < t:
            x = greedy(N, col)
            if x is None: res = 'STALL'; print(json.dumps({'event': 'stall', 'N': N, 'best_g': round(g, 5)}), flush=True); break
            g = -1.0
        S[N] = x; nE += add_vertex(N); N += 1
        if N % 50 == 0:
            print(json.dumps({'N': N, 'farE': nE, 'g': round(g, 4), 'sec': round(time.time() - t0, 1)}), flush=True)
        if N % 500 == 0: np.save(outp + '_S.npy', S[:N])
    out = {'band': [t, HI], 'body': spec, 'r': r, 't': t, 'result': res, 'N': N, 'farE': nE, 'sec': round(time.time() - t0, 1)}
    print(json.dumps(out), flush=True); np.save(outp + '_S.npy', S[:N])
    if res in ('STALL', 'MAXPTS') and col is not None: np.save(outp + '_col.npy', col)
