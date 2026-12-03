"""pdcf.py (agent t4dep): contact-frame power-diagram rules (ENGINE.md) -- conversions, dyadic rounding, t4pd input files,
and a NUMERICAL minimax optimizer over several configurations at once (sequential LP with envelope gradients)."""
import sys, json, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts
from cpd import evaluate as cpd_evaluate
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def emat(X):
    """columns e_j = X[j+1] - X[0] (3x3)"""
    return np.stack([X[j + 1] - X[0] for j in range(3)], axis=1)
def geom_from_sites(S, X):
    """S: K x 5 contact-frame sites (c0,c1,c2,beta,b) -> geometric theta K x 5 (a_k in R^4, b_k): a_k = (-sum_j c_kj e_j, beta_k)."""
    Em = emat(X); th = np.zeros((len(S), 5))
    th[:, :3] = -(Em @ S[:, :3].T).T; th[:, 3] = S[:, 3]; th[:, 4] = S[:, 4]; return th
def sites_from_geom(th, X):
    Em = emat(X); S = np.zeros((len(th), 5)); S[:, :3] = -np.linalg.solve(Em, th[:, :3].T).T; S[:, 3] = th[:, 3]; S[:, 4] = th[:, 4]; return S
def dyadic(S, bits=30):
    return np.round(S * 2.0 ** bits) / 2.0 ** bits
def normalize(S):
    """gauge: subtract the mean site (adding a common affine function changes nothing); scale so max |c| ~ 1"""
    S = S - S.mean(0, keepdims=True); sc = np.abs(S[:, :4]).max(); return S / sc
def config_from_s(s):
    X, r, lam = tet(1 - np.asarray(s, float)); return X, r, lam
def evaluate_multi(S, col, cfgs, U):
    """max over configurations of the coloured PD rule; returns (max, per-config max, acts with gradients wrt S)."""
    vals, acts = [], []
    for (X, r, cen, r2, A0, b0) in cfgs:
        th = geom_from_sites(S, X); v, cm, a = cpd_evaluate(th, col, cen, r2, A0, b0, U)
        vals.append(v); Em = emat(X)
        for (w, k, g, u) in a:
            g = g.reshape(len(S), 5); gS = np.zeros_like(g)
            gS[:, :3] = -(g[:, :3] @ Em)        # d a_k / d c_kj = -e_j
            gS[:, 3] = g[:, 3]; gS[:, 4] = g[:, 4]; acts.append((w, gS.ravel(), u))
    return max(vals), vals, acts
def make_cfgs(svs):
    out = []
    for s in svs:
        X, r, lam = config_from_s(s); cen, r2, A0, b0 = omega_parts(X, r); out.append((X, r, cen, r2, A0, b0))
    return out
def slp_multi(S, col, cfgs, iters, nst=24, delta=0.02, log=True):
    U = starts(nst, 7); val, vals, acts = evaluate_multi(S, col, cfgs, U); K = len(S)
    for it in range(iters):
        top = sorted(acts, key=lambda a: -a[0])[:48]; Ue = np.vstack([U] + [a[2][None] for a in top])
        W = np.array([a[0] for a in acts]); G = np.array([a[1] for a in acts]); n = G.shape[1]
        sc = np.repeat(np.maximum(np.abs(S[:, :4]).max(1), 0.3), 5)
        res = linprog(np.r_[np.zeros(n), 1.0], A_ub=np.c_[G, -np.ones(len(W))], b_ub=-W,
                      bounds=[(-delta * s_, delta * s_) for s_ in sc] + [(None, None)], method='highs')
        if res.status != 0: delta *= 0.5; continue
        S2 = S + res.x[:n].reshape(K, 5); v2, vals2, acts2 = evaluate_multi(S2, col, cfgs, Ue)
        if v2 < val - 1e-9: S, val, vals, acts = S2, v2, vals2, acts2; delta = min(delta * 1.5, 0.2)
        else:
            delta *= 0.5; top2 = sorted(acts2, key=lambda a: -a[0])[:24]
            _, _, acts = evaluate_multi(S, col, cfgs, np.vstack([Ue] + [a[2][None] for a in top2]))
        if log and it % 10 == 0: print(it, round(val, 6), np.round(vals, 5).tolist(), 'delta', round(delta, 6), flush=True)
        if delta < 1e-7: break
    return S, val, vals
def write_t4pd(path, svs, S, col, ZT=0.5, minsig=1/256, maxpatch=3000000, verbose=0, pairs=None):
    with open(path, 'w') as f:
        f.write(f'{ZT!r} {minsig!r} {maxpatch} {verbose}\n{len(svs)}\n')
        for s in svs: f.write(' '.join(float(v).hex() for v in s) + '\n')
        f.write(f'sites {len(S)}\n')
        for k in range(len(S)): f.write(' '.join(float(v).hex() for v in S[k]) + f' {int(col[k])}\n')
        if pairs is None: f.write('-1\n')
        else: f.write(f'{len(pairs)}\n' + ''.join(f'{a} {b}\n' for a, b in pairs))

# ---------------- per-vertex (beta, b): rule P = (Sc: K x 3 shared c, Bv: NV x K x 2 per-vertex beta, b) ----------------
def sites_v(Sc, Bv, v): return np.c_[Sc, Bv[v]]
def evaluate_multi_v(Sc, Bv, col, cfgs, U):
    vals, acts = [], []; K = len(Sc)
    for v, (X, r, cen, r2, A0, b0) in enumerate(cfgs):
        S = sites_v(Sc, Bv, v); th = geom_from_sites(S, X); val, cm, a = cpd_evaluate(th, col, cen, r2, A0, b0, U)
        vals.append(val); Em = emat(X)
        for (w, k, g, u) in a:
            g = g.reshape(K, 5); gc = -(g[:, :3] @ Em); gb = np.zeros((len(cfgs), K, 2)); gb[v] = g[:, 3:5]
            acts.append((w, np.r_[gc.ravel(), gb.ravel()], u))
    return max(vals), vals, acts
def slp_multi_v(Sc, Bv, col, cfgs, iters, nst=24, delta=0.02, log=True):
    U = starts(nst, 7); val, vals, acts = evaluate_multi_v(Sc, Bv, col, cfgs, U); K = len(Sc); NV = len(cfgs)
    for it in range(iters):
        top = sorted(acts, key=lambda a: -a[0])[:48]; Ue = np.vstack([U] + [a[2][None] for a in top])
        W = np.array([a[0] for a in acts]); G = np.array([a[1] for a in acts]); n = G.shape[1]
        scc = np.repeat(np.maximum(np.abs(Sc).max(1), 0.3), 3); scb = np.full(NV * K * 2, max(np.abs(Sc).max(), 0.3))
        sc = np.r_[scc, scb]
        res = linprog(np.r_[np.zeros(n), 1.0], A_ub=np.c_[G, -np.ones(len(W))], b_ub=-W,
                      bounds=[(-delta * s_, delta * s_) for s_ in sc] + [(None, None)], method='highs')
        if res.status != 0: delta *= 0.5; continue
        x = res.x[:n]; Sc2 = Sc + x[:K * 3].reshape(K, 3); Bv2 = Bv + x[K * 3:].reshape(NV, K, 2)
        v2, vals2, acts2 = evaluate_multi_v(Sc2, Bv2, col, cfgs, Ue)
        if v2 < val - 1e-9: Sc, Bv, val, vals, acts = Sc2, Bv2, v2, vals2, acts2; delta = min(delta * 1.5, 0.2)
        else:
            delta *= 0.5; top2 = sorted(acts2, key=lambda a: -a[0])[:24]
            _, _, acts = evaluate_multi_v(Sc, Bv, col, cfgs, np.vstack([Ue] + [a[2][None] for a in top2]))
        if log and it % 10 == 0: print(it, round(val, 6), np.round(vals, 5).tolist(), 'delta', round(delta, 6), flush=True)
        if delta < 1e-7: break
    return Sc, Bv, val, vals
def normalize_v(Sc, Bv):
    Sc = Sc - Sc.mean(0, keepdims=True); Bv = Bv - Bv.mean(1, keepdims=True); sc = max(np.abs(Sc).max(), np.abs(Bv[:, :, 0]).max())
    return Sc / sc, Bv / sc
def write_t4pd_v(path, svs, Sc, Bv, col, ZT=0.5, minsig=1/256, maxpatch=3000000, verbose=0):
    with open(path, 'w') as f:
        f.write(f'{ZT!r} {minsig!r} {maxpatch} {verbose}\n{len(svs)}\n')
        for s in svs: f.write(' '.join(float(v).hex() for v in s) + '\n')
        f.write(f'sitesv {len(Sc)}\n')
        for k in range(len(Sc)): f.write(' '.join(float(v).hex() for v in Sc[k]) + f' {int(col[k])}\n')
        for v in range(len(svs)):
            for k in range(len(Sc)): f.write(' '.join(float(x).hex() for x in Bv[v, k]) + '\n')
        f.write('-1\n')

# ---------------- per-vertex offsets only: rule = (Sc: K x 4 shared c, beta; Bo: NV x K per-vertex b) ----------------
def evaluate_multi_b(Sc, Bo, col, cfgs, U):
    vals, acts = [], []; K = len(Sc)
    for v, (X, r, cen, r2, A0, b0) in enumerate(cfgs):
        S = np.c_[Sc, Bo[v]]; th = geom_from_sites(S, X); val, cm, a = cpd_evaluate(th, col, cen, r2, A0, b0, U)
        vals.append(val); Em = emat(X)
        for (w, k, g, u) in a:
            g = g.reshape(K, 5); gc = np.c_[-(g[:, :3] @ Em), g[:, 3]]; gb = np.zeros((len(cfgs), K)); gb[v] = g[:, 4]
            acts.append((w, np.r_[gc.ravel(), gb.ravel()], u))
    return max(vals), vals, acts
def slp_multi_b(Sc, Bo, col, cfgs, iters, nst=24, delta=0.02, log=True):
    U = starts(nst, 7); val, vals, acts = evaluate_multi_b(Sc, Bo, col, cfgs, U); K = len(Sc); NV = len(cfgs)
    for it in range(iters):
        top = sorted(acts, key=lambda a: -a[0])[:48]; Ue = np.vstack([U] + [a[2][None] for a in top])
        W = np.array([a[0] for a in acts]); G = np.array([a[1] for a in acts]); n = G.shape[1]
        sc = np.r_[np.repeat(np.maximum(np.abs(Sc).max(1), 0.3), 4), np.full(NV * K, max(np.abs(Sc).max(), 0.3))]
        res = linprog(np.r_[np.zeros(n), 1.0], A_ub=np.c_[G, -np.ones(len(W))], b_ub=-W,
                      bounds=[(-delta * s_, delta * s_) for s_ in sc] + [(None, None)], method='highs')
        if res.status != 0: delta *= 0.5; continue
        x = res.x[:n]; Sc2 = Sc + x[:K * 4].reshape(K, 4); Bo2 = Bo + x[K * 4:].reshape(NV, K)
        v2, vals2, acts2 = evaluate_multi_b(Sc2, Bo2, col, cfgs, Ue)
        if v2 < val - 1e-9: Sc, Bo, val, vals, acts = Sc2, Bo2, v2, vals2, acts2; delta = min(delta * 1.5, 0.2)
        else:
            delta *= 0.5; top2 = sorted(acts2, key=lambda a: -a[0])[:24]
            _, _, acts = evaluate_multi_b(Sc, Bo, col, cfgs, np.vstack([Ue] + [a[2][None] for a in top2]))
        if log and it % 10 == 0: print(it, round(val, 6), np.round(vals, 5).tolist(), 'delta', round(delta, 6), flush=True)
        if delta < 1e-7: break
    return Sc, Bo, val, vals
def normalize_b(Sc, Bo):
    Sc = Sc - Sc.mean(0, keepdims=True); Bo = Bo - Bo.mean(1, keepdims=True); sc = np.abs(Sc).max()
    return Sc / sc, Bo / sc
def write_t4pd_b(path, svs, Sc, Bo, col, **kw):
    Bv = np.stack([np.c_[np.repeat(Sc[None, :, 3], 1, 0)[0], Bo[v]] for v in range(len(svs))])
    write_t4pd_v(path, svs, Sc[:, :3], Bv, col, **kw)
