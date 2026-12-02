#!/usr/bin/env python3
"""beta5sym.py (agent crux3): beta5 of a four-contact outer body restricted to T_d-EQUIVARIANT colourings.
The symmetry group G = S_4 acts on R^4 by the orthogonal maps g_pi (g_pi q_i = q_pi(i), g_pi e4 = e4) of a regular contact
tetrahedron; a colouring c of the orbit-closed sample must satisfy c(g x) = sigma_g(c(x)) for a homomorphism sigma: S_4 -> S_5.
ACTION=14: sigma fixes colour 0 and permutes colours 1..4 like the contacts (one invariant class + 4 contact classes).
ACTION=23: colours {0,1} swapped by odd permutations, colours {2,3,4} permuted via S_4 -> S_3 (the 3 pairs of opposite edges).
Variables: colours of orbit representatives; far pairs (x_a, g x_b) with |x_a - g x_b| >= thr give c_a != sigma_g(c_b).
CEGAR with CaDiCaL as in beta5.py. UNSAT = no equivariant 5-colouring of the sample at thr (lower bound for equivariant rules).
Usage: beta5sym.py INST.json NRAY NSUP SEED THR1,... ACTION [OUTPREFIX]"""
import sys, json, time, itertools, threading, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
inst = json.load(open(sys.argv[1])); r = inst['r']
NRAY, NSUP, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); thrs = [float(t) for t in sys.argv[5].split(',')]
ACTION = sys.argv[6]; OUTP = sys.argv[7] if len(sys.argv) > 7 else None
R = np.sqrt(r); rng = np.random.default_rng(seed)
P = np.array(inst['centers'], float); cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
Qm = P[:, :3].T                                   # 3 x 4 contact matrix
import os
perms = list(itertools.permutations(range(4)))
def _sign(pi):
    s = 1
    for i in range(4):
        for j in range(i + 1, 4):
            if pi[i] > pi[j]: s = -s
    return s
GROUP = os.environ.get('GROUP', 'full')       # full = S_4 (T_d), even = A_4 (rotations only), c3 = stabiliser of contact 0 rotations, v4 = Klein
if GROUP == 'even': perms = [p for p in perms if _sign(p) > 0]
elif GROUP == 'c3': perms = [p for p in perms if p[0] == 0 and _sign(p) > 0]
elif GROUP == 'v4': perms = [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]
G = []
for pi in perms:
    A = Qm[:, list(pi)] @ np.linalg.pinv(Qm)      # A q_i = q_pi(i)
    g = np.eye(4); g[:3, :3] = A
    assert np.allclose(g @ g.T, np.eye(4), atol=1e-9) and np.allclose(A @ Qm, Qm[:, list(pi)], atol=1e-9)
    G.append(g)
def sign(pi):
    s = 1; p = list(pi)
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]: s = -s
    return s
pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
def pairing_index(pr):
    key = sorted([tuple(sorted(pr[0])), tuple(sorted(pr[1]))])
    return [sorted([tuple(sorted(a)), tuple(sorted(b))]) for a, b in pairings].index(key)
SIG = []
for pi in perms:
    if ACTION == '14':
        s = [0] + [1 + pi[i] for i in range(4)]
    else:
        sg = sign(pi); s = [0, 1] if sg > 0 else [1, 0]
        for k, (a, b) in enumerate(pairings):
            img = ((pi[a[0]], pi[a[1]]), (pi[b[0]], pi[b[1]])); s.append(2 + pairing_index(img))
    SIG.append(s)
SIGINV = [[s.index(c) for c in range(5)] for s in SIG]
def boundary(N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return d * s[:, None] * (1 - 1e-12)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1), [c - n @ x for n, c in cuts]]
S = [boundary(NRAY)]; sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10: sup.append(res.x)
if sup: S.append(np.array(sup))
S = np.vstack(S); M = len(S); info = {'inst': sys.argv[1], 'action': ACTION, 'group': GROUP, 'band': BAND, 'nsamples': M}
BAND = os.environ.get('BAND', '0') == '1'     # BAND=1: thr is eps and edges are pairs with 1 - eps <= d <= 1 (crux's band principle)
def is_edge(D2, thr):
    return ((D2 >= (1 - thr) ** 2) & (D2 <= 1.0)) if BAND else (D2 >= thr * thr)
def far_pairs(X, Y, thr):
    """list of (a, b, gi): |X_a - g Y_b| >= thr  (or in the band [1 - thr, 1])"""
    out = []
    nx = np.sum(X * X, 1); ny = np.sum(Y * Y, 1)
    for gi, g in enumerate(G):
        GY = Y @ g.T; D2 = nx[:, None] + ny[None] - 2 * X @ GY.T
        a, b = np.nonzero(is_edge(D2, thr)); out.append((a, b, np.full(len(a), gi)))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out]), np.concatenate([o[2] for o in out])
def colour(X, thr, tl):
    n = len(X); s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    A, B, Gi = far_pairs(X, X, thr)
    for a, b, gi in zip(A.tolist(), B.tolist(), Gi.tolist()):
        if a > b: continue
        for c in range(5):
            cb = SIGINV[gi][c]
            s.add_clause([-var(a, c), -var(b, cb)] if (a != b or c != cb) else [-var(a, c)])
    timer = threading.Timer(tl, lambda: s.interrupt()); timer.start()
    ok = s.solve_limited(expect_interrupt=True); timer.cancel()
    if ok is None: return 'TIME', None
    if not ok: return 'UNSAT', None
    m = set(l for l in s.get_model() if l > 0)
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in m) for a in range(n)])
def allowed(x, Z, zc, thr):
    """colours allowed for a new representative x given coloured reps (Z, zc)"""
    ok = np.ones(5, bool)
    for gi, g in enumerate(G):
        gx = g @ x
        # pairs (x, g' z) are covered by (x, z) under all g; here use |x - g z| >= thr  ->  c(x) != SIG[g][c(z)]
        d2 = np.sum((Z @ g.T - x) ** 2, 1)
        for c in set(zc[is_edge(d2, thr)].tolist()): ok[SIG[gi][c]] = False
        if is_edge(np.array([np.sum((gx - x) ** 2)]), thr)[0]:
            for c in range(5):
                if SIG[gi][c] == c: ok[c] = False
    return ok
def cegar(thr, TL=2400, Bn=120):
    t0 = time.time(); Y = list(rng.choice(M, min(250, M), replace=False))
    while time.time() - t0 < TL:
        X = S[Y]; st, col = colour(X, thr, max(60, TL - (time.time() - t0)))
        if st == 'UNSAT' and OUTP: np.save('%s_unsat_%s.npy' % (OUTP, thr), X)
        if st != 'SAT': return st, len(X)
        fail = []; Yset = set(int(q) for q in Y); Zarr = np.array(X); zarr = np.array(col)
        for i in rng.permutation(M):
            if int(i) in Yset: continue
            ok = allowed(S[i], Zarr, zarr, thr)
            if ok.any(): Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, int(np.argmax(ok))]
            else: fail.append(i)
            if len(fail) >= Bn: break
        if not fail:
            if OUTP: np.save('%s_col_%s.npy' % (OUTP, thr), np.c_[Zarr, zarr])
            return 'COL', len(X)
        Y.extend(fail[:Bn])
    return 'TIME', len(Y)
for thr in thrs:
    st, n = cegar(thr)
    print(json.dumps(dict(info, thr=thr, res=st, n=n, t=round(time.time(), 0))), flush=True)
    if st == 'COL': break
