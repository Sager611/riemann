# COPY of Borsuk/agents/crux/crux_adv5.py (agent crux); p7cert added WREG mode TD (complement of the T4h cover). Used for the five-contact reduction scans.
"""crux_adv5.py - adversary for type-5 (five contacts) configurations near the type-4 degeneration (agent crux).

Contacts p_1..p_5 (|p_i|^2 = r, pairwise <= 1, weights lam >= LMIN, sum lam p = 0); p_5 is the light contact
(lam_5 <= LAM5MAX, lam_5 <= lam_i).  n = unit normal of aff(p_1..p_4), signed by SIDE: SIDE = +1 puts p_5 below
(<p_5, n> < <p_1, n>), SIDE = -1 above.  Frame: t = h_K(n) <= 1/2 (short side up), witnesses a+ = a, a- = a - n.
All listed points lie in B(0, sqrt r), in the slab t - 1 <= <x, n> <= t, pairwise <= 1 (except x, y).
Rules (env RULE):
  cap:C      part 5 = {<x, n> <= C}; parts i = {<x, n> >= C} cap Voronoi sector of p_i projected to n^perp (i = 1..4).
  pow:ALPHA  power cells of the 5 contacts with weights ALPHA * lam_i (P7).
Usage: crux_adv5.py R NSTART SEED PART SIDE LAM5MAX [LMIN]"""
import sys, os, json, numpy as np
from scipy.optimize import minimize
r, NS, seed, PART, SIDE, LAM5MAX = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
LMIN = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-4
RULE = os.environ.get('RULE', 'cap:-0.2'); R = np.sqrt(r); rng = np.random.default_rng(seed)
LENS = os.environ.get('LENS') == '1'   # p7cert: balls of p4, p5 replaced by the lens ball B((p4+p5)/2, sqrt(1 - |p4-p5|^2/4))
WREG = os.environ.get('WREG'); NOWIT = os.environ.get('NOWIT') == '1'; NOFRAME = os.environ.get('NOFRAME') == '1'   # p7cert: NOFRAME drops all frame constraints   # 'A:theta' or 'B:theta' (two lightest = indices 4, 5)
iu = np.triu_indices(5, 1)

def unpack(z): return z[:20].reshape(5, 4), z[20:25], z[25:29], z[29:33], z[33:37]

def normal(P):
    if RULE.startswith('mcap') or RULE.startswith('lcapo'):
        m = (P[3] + P[4]) / 2
        A = np.vstack([P[1] - P[0], P[2] - P[0], m - P[0]])
        _, _, Vt = np.linalg.svd(A); n = Vt[-1]
        s_ = (P[4] - P[3]) @ n
        return n * (-np.sign(s_) * SIDE if s_ != 0 else 1.0)
    A = P[1:4] - P[0]
    # unit normal of aff(p1..p4): null vector of the 3x4 matrix A
    _, _, Vt = np.linalg.svd(A)
    n = Vt[-1]
    s = (P[4] - P[0]) @ n
    return n * (-np.sign(s) * SIDE if s != 0 else 1.0)

def part_cons(v, P, lam, n, k):
    kind, *par = RULE.split(':'); par = [float(q) for q in par]
    if kind == 'cap':
        C = par[0] + P[0] @ n   # level relative to the hyperplane of the four heavy contacts
        if k == 5: return np.array([C - v @ n])
        Pt = P[:4] - np.outer(P[:4] @ n, n); i = k - 1
        return np.r_[v @ n - C, [(Pt[i] - Pt[j]) @ v for j in range(4) if j != i]]
    if kind == 'mcap':
        C = par[0] + P[0] @ n
        if k == 5: return np.array([C - v @ n])
        Q4 = np.vstack([P[0], P[1], P[2], (P[3] + P[4]) / 2])
        Pt = Q4 - np.outer(Q4 @ n, n); i = k - 1
        return np.r_[v @ n - C, [(Pt[i] - Pt[j]) @ v for j in range(4) if j != i]]
    if kind == 'lcapo':   # p7cert: merged-pair cap, level relative to o (o = 0)
        C = par[0]
        if k == 5: return np.array([C - v @ n])
        Q4 = np.vstack([P[0], P[1], P[2], (P[3] + P[4]) / 2])
        Pt = Q4 - np.outer(Q4 @ n, n); i = k - 1
        return np.r_[v @ n - C, [(Pt[i] - Pt[j]) @ v for j in range(4) if j != i]]
    if kind in ('powd', 'powg'):
        # power cells with weights w_a = alpha*lam_a + beta*D_a, D_a = sum_b (1 - |p_a - p_b|^2) (defect degree; affine in squared edges)
        if kind == 'powd': al_, be_ = 0.0, par[0]
        else: al_, be_ = par[0], par[1]
        Dq = np.sum((P[:, None] - P[None]) ** 2, 2); Dd = np.sum(1 - Dq, 1) - 1.0   # exclude the diagonal term (1 - 0)
        w = al_ * lam + be_ * Dd; i = k - 1
        return np.array([(P[i] - P[j]) @ v - (w[j] - w[i]) / 2 for j in range(5) if j != i])
    if kind == 'pow':
        al = par[0]; i = k - 1
        return np.array([(P[i] - P[j]) @ v - al * (lam[j] - lam[i]) / 2 for j in range(5) if j != i])
    raise ValueError(RULE)

def eqf(z):
    P, lam, a, x, y = unpack(z)
    return np.r_[np.sum(P ** 2, 1) - r, lam @ P, np.sum(lam) - 1]

from itertools import combinations
_SUBS = [list(cc) for k_ in range(1, 5) for cc in combinations(range(4), k_)]
def dist_conv(p, X):   # p7cert: distance from p to conv(rows of X), 4 points; min over faces of feasible affine projections
    best = np.inf
    for S in _SUBS:
        Y = X[S]
        if len(S) == 1: best = min(best, np.sum((p - Y[0]) ** 2)); continue
        B = (Y[1:] - Y[0]).T; cc, *_ = np.linalg.lstsq(B, p - Y[0], rcond=None)
        if np.any(cc < 0) or cc.sum() > 1: continue
        best = min(best, np.sum((p - Y[0] - B @ cc) ** 2))
    return np.sqrt(best)

T4INST = [(529 / 8192, 9 / 128, 3 / 32), (1199 / 16384, 1 / 16, 17 / 256), (675 / 8192, 3 / 64, 9 / 128), (1311 / 16384, 41 / 1024, 1 / 16)]
def t4cover_g(P, lam):   # p7cert DR*: g >= 0 for all (m, instance) <=> no certified T4h' instance (D, H-, H+) applies to any four contacts
    out = []
    for m_ in range(5):
        T_ = [b_ for b_ in range(5) if b_ != m_]; PT = P[T_]
        sT = sum(1 - np.sum((PT[i] - PT[j]) ** 2) for i in range(4) for j in range(i + 1, 4))
        n_ = np.linalg.svd(PT[1:] - PT[0])[2][-1]; dist = abs(PT[0] @ n_)
        lm = lam[m_]; neg_ok = lm / (2 * (1 - lm))   # h = -dist impossible when dist > lm/(2(1-lm)) (frame bit)
        for D_, Hm, Hp in T4INST:
            out.append(max(sT - D_, dist - Hp, min(dist - Hm, neg_ok - dist)))
    return out

def ineqf(z):
    P, lam, a, x, y = unpack(z); n = normal(P); am = a - n; t = a @ n
    D = np.sum((P[:, None] - P[None]) ** 2, 2)[iu]
    if WREG:
        wp = WREG.split(':'); wk = wp[0]; wv = [float(q) for q in wp[1:]]
        base = [lam[0] - lam[3], lam[1] - lam[3], lam[2] - lam[3], lam[0] - lam[4], lam[1] - lam[4], lam[2] - lam[4]]
        if wk == 'A': wcon = base + [lam[3] + lam[4] - wv[0]]
        elif wk == 'B': wcon = base + [wv[0] - lam[3] - lam[4]]
        elif wk == 'W1':   # one light contact: lam5 <= mu0, lam4 >= mu1, lam5 <= lam4
            wcon = base + [wv[0] - lam[4], lam[3] - wv[1], lam[3] - lam[4]]
        elif wk == 'W2':   # two light contacts: lam5 <= mu0, lam4 <= mu1, lam5 <= lam4
            wcon = base + [wv[0] - lam[4], wv[1] - lam[3], lam[3] - lam[4]]
        elif wk == 'WA':   # all weights >= mu0 (power cells)
            wcon = base + list(lam - wv[0])
        elif wk == 'R3':   # region (iii): all weights >= lam*, two lightest (p4, p5) at distance >= s0
            d45 = np.sum((P[3] - P[4]) ** 2)
            wcon = base + list(lam - wv[0]) + [d45 - wv[1] ** 2]
        elif wk == 'R1':   # region (i): p5 lightest with lam5 <= lam*
            wcon = [wv[0] - lam[4]] + list(lam[:4] - lam[4])
        elif wk in ('EL', 'EG'):   # p4, p5 = two lightest; EL: |p4 - p5| <= s0, EG: |p4 - p5| >= s0
            d45 = np.sum((P[3] - P[4]) ** 2)
            wcon = base + [(wv[0] ** 2 - d45) if wk == 'EL' else (d45 - wv[0] ** 2)]
        elif wk in ('EM', 'EA', 'EC'):
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1); dq = Dq[iu_]
            s02 = wv[0] ** 2
            if wk == 'EM':   # (p4, p5) is the closest pair and |p4 - p5| <= s0
                others = np.array([Dq[i, j] for i, j in zip(*iu_) if (i, j) != (3, 4)])
                wcon = [s02 - Dq[3, 4]] + list(others - Dq[3, 4])
            elif wk == 'EA':  # all edges >= s0, all weights >= mu0
                wcon = list(dq - s02) + list(lam - wv[1])
            else:             # EC: all edges >= s0, p5 lightest with lam5 <= mu0
                wcon = list(dq - s02) + [wv[1] - lam[4]] + list(lam[:4] - lam[4])
        elif wk == 'TD':   # complement of crux's T4h cover: all lam >= wv[0] and min(lam_a, lam_b)*|p_a - p_b| >= wv[1] for all pairs
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1); dd = np.sqrt(np.maximum(Dq[iu_], 1e-12))
            wcon = list(lam - wv[0]) + list(lam[iu_[0]] * dd - wv[1]) + list(lam[iu_[1]] * dd - wv[1])
        elif wk == 'LB':   # weight box: lam_a in [wv[2a], wv[2a+1]] (a = 0..4) plus the TD pair condition min(lam)*dist >= 13/256
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1); dd = np.sqrt(np.maximum(Dq[iu_], 1e-12))
            lo = np.array(wv[0::2]); hi = np.array(wv[1::2]); cs = 13 / 256
            wcon = list(lam - lo) + list(hi - lam) + list(lam[iu_[0]] * dd - cs) + list(lam[iu_[1]] * dd - cs)
        elif wk == 'SB':   # sorted weights lam_0 <= ... <= lam_4, lam_0 in [wv0, wv1], lam_1 in [wv2, wv3], all pairs >= wv4, TD pair condition
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1); dd = np.sqrt(np.maximum(Dq[iu_], 1e-12)); cs = 13 / 256
            wcon = list(np.diff(lam)) + [lam[0] - wv[0], wv[1] - lam[0], lam[1] - wv[2], wv[3] - lam[1]] + list(Dq[iu_] - wv[4] ** 2) \
                   + list(lam[iu_[0]] * dd - cs) + list(lam[iu_[1]] * dd - cs)
        elif wk == 'TDM':   # T4h complement (lam >= 0.0915, min(lam)*dist >= 13/256) and (p4, p5) closest pair with |p4 - p5| <= wv0
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1); dd = np.sqrt(np.maximum(Dq[iu_], 1e-12)); cs = 13 / 256
            others = np.array([Dq[i, j] for i, j in zip(*iu_) if (i, j) != (3, 4)])
            wcon = list(lam - 0.0915) + list(lam[iu_[0]] * dd - cs) + list(lam[iu_[1]] * dd - cs) + [wv[0] ** 2 - Dq[3, 4]] + list(others - Dq[3, 4])
        elif wk in ('DRS', 'DRSP', 'DRSM'):   # p7cert DR*: lam >= 0.0915 and no certified T4h' instance applies (direct cover)
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1)
            wcon = list(lam - 0.0915) + t4cover_g(P, lam)
            if wk == 'DRSP': wcon += list(Dq[iu_] - wv[0] ** 2)
            if wk == 'DRSM':
                others = np.array([Dq[i, j] for i, j in zip(*iu_) if (i, j) != (3, 4)])
                wcon += [wv[0] ** 2 - Dq[3, 4]] + list(others - Dq[3, 4])
        elif wk in ('ETA', 'ETAP', 'ETAM', 'ETAX', 'ETAMX'):   # p7cert Lemma P deep rest: lam >= 0.0915 (ETAX/ETAMX: >= wv2) and lam_m dist(p_m, conv(others)) >= wv0 for all m
            Dq = np.sum((P[:, None] - P[None]) ** 2, 2); iu_ = np.triu_indices(5, 1)
            eta = [lam[m_] * dist_conv(P[m_], P[[b_ for b_ in range(5) if b_ != m_]]) for m_ in range(5)]
            wcon = list(lam - (wv[2] if wk in ('ETAX', 'ETAMX') else 0.0915)) + [e_ - wv[0] for e_ in eta]
            if wk == 'ETAX': wcon += list(Dq[iu_] - wv[1] ** 2)
            if wk == 'ETAMX':
                others = np.array([Dq[i, j] for i, j in zip(*iu_) if (i, j) != (3, 4)])
                wcon += [wv[1] ** 2 - Dq[3, 4]] + list(others - Dq[3, 4])
            if wk == 'ETAP': wcon += list(Dq[iu_] - wv[1] ** 2)          # all pairs >= wv1 (outside the merged-pair cap domain)
            if wk == 'ETAM':                                              # (p4, p5) closest pair, |p4 - p5| <= wv1
                others = np.array([Dq[i, j] for i, j in zip(*iu_) if (i, j) != (3, 4)])
                wcon += [wv[1] ** 2 - Dq[3, 4]] + list(others - Dq[3, 4])
        else: raise ValueError(WREG)
    else:
        wcon = [LAM5MAX - lam[4]] + list(lam[:4] - lam[4])
    if NOFRAME:   # p7cert: no frame at all (rules that do not use it, e.g. power cells)
        out = [lam - LMIN, wcon, 1 - D]
        for v in (x, y):
            out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), part_cons(v, P, lam, n, PART)]
        return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])
    if NOWIT:   # no frame witnesses: only the frame bit <x, n> <= 1/2 (short side up) is used
        out = [lam - LMIN, wcon, 1 - D, [r - a @ a], P @ n - 0.5 + 0 * t]
        out[-1] = 0.5 - P @ n
        for v in (x, y):
            if LENS:
                mm = (P[3] + P[4]) / 2; q45 = np.sum((P[3] - P[4]) ** 2)
                balls = np.r_[1 - np.sum((P[:3] - v) ** 2, 1), 1 - q45 / 4 - np.sum((v - mm) ** 2)]
            else: balls = 1 - np.sum((P - v) ** 2, 1)
            out += [[r - v @ v], balls, [0.5 - v @ n], part_cons(v, P, lam, n, PART)]
        return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])
    out = [lam - LMIN, wcon, 1 - D, [r - a @ a, r - am @ am, 0.5 - t],
           1 - np.sum((P - a) ** 2, 1), 1 - np.sum((P - am) ** 2, 1), t - P @ n, P @ n - t + 1]
    for v in (x, y):
        out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [1 - np.sum((v - a) ** 2), 1 - np.sum((v - am) ** 2)],
                [t - v @ n, v @ n - t + 1], part_cons(v, P, lam, n, PART)]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])

cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)

def start_old():
    hmin = np.sqrt(max(r - 3 / 8, 0)) * 1.0001
    for _ in range(20000):
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
        h = rng.uniform(hmin, max(hmin + 0.02, 0.25)); rho = np.sqrt(max(r - h * h, 1e-9))
        P = np.zeros((5, 4))
        X3 = T0 + rng.uniform(0, 0.25) * rng.uniform() * rng.normal(size=(4, 3)); X3 /= np.linalg.norm(X3, axis=1)[:, None]
        P[:4, :3] = rho * X3; P[:4, 3] = h * SIDE
        u = rng.normal(size=3); u /= np.linalg.norm(u); dep = rng.uniform(0.2, 1.0) * R
        P[4] = np.r_[np.sqrt(max(r - dep * dep, 0)) * u, -SIDE * dep]
        P = P @ Q.T
        if np.max(np.sum((P[:, None] - P[None]) ** 2, 2)) > 1: continue
        A = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
        if np.any(lam < LMIN) or lam[4] > LAM5MAX or np.any(lam[:4] < lam[4]): continue
        n = normal(P); hs = P @ n
        lo = max(1 - R, hs.max()); hi = min(0.5, 1 + hs.min())
        if lo > hi: continue
        t = rng.uniform(lo, hi); w = rng.normal(size=4); w -= (w @ n) * n
        amax = np.sqrt(max(r - max(t, 1 - t) ** 2, 0)); w *= amax * rng.uniform() / max(np.linalg.norm(w), 1e-12)
        a = w + t * n; am = a - n
        if np.max(np.sum((P - a) ** 2, 1)) > 1 or np.max(np.sum((P - am) ** 2, 1)) > 1: continue
        V = rng.uniform(-R, R, (20000, 4))
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1) & (np.sum((V - a) ** 2, 1) <= 1) & (np.sum((V - am) ** 2, 1) <= 1)
        ok &= (V @ n <= t) & (V @ n >= t - 1)
        idx = np.flatnonzero(ok)[:3000]
        idx = idx[np.array([np.all(part_cons(V[i], P, lam, n, PART) >= 0) for i in idx], bool)] if len(idx) else idx
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        return np.r_[P.ravel(), lam, a, V[i], V[j]]
    raise RuntimeError('no start')


E5 = np.eye(5) - 1 / 5; _U, _s, _ = np.linalg.svd(E5); B0 = _U[:, :4] * _s[:4]; B0 /= np.linalg.norm(B0, axis=1)[:, None]

def f2_config():
    """split-apex configuration (9 unit edges) for this r, random rotation"""
    c2 = (1 / 24) / (r - 1 / 3); c = np.sqrt(min(c2, 1.0)); d = (1 / (2 * np.sqrt(6))) / c
    th_ = np.radians([0, 120, 240]); sq = np.sqrt(2 / 3)
    P = np.zeros((5, 4)); P[:3, 0] = np.cos(th_) / np.sqrt(3); P[:3, 1] = np.sin(th_) / np.sqrt(3); P[:3, 2] = -d
    sp = np.sqrt(max(1 - c * c, 0))
    P[3] = [0, 0, -d + sq * c, sq * sp]; P[4] = [0, 0, -d + sq * c, -sq * sp]
    return P

def start():
    if not WREG: return start_old()
    for _ in range(20000):
        Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
        if rng.uniform() < 0.6 and r > 3 / 8:
            P = f2_config() + rng.uniform(0, 0.03) * rng.normal(size=(5, 4))
        else:
            P = B0 + rng.uniform(0, 0.3) * rng.normal(size=(5, 4))
        P = R * P / np.linalg.norm(P, axis=1)[:, None]; P = P @ Q.T
        if np.max(np.sum((P[:, None] - P[None]) ** 2, 2)) > 1 + 2e-3: continue
        A = np.vstack([P.T, np.ones(5)])
        try: lam = np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
        except np.linalg.LinAlgError: continue
        if np.any(lam <= 0): continue
        o = np.argsort(-lam); P, lam = P[o], lam[o]          # two lightest last
        n = normal(P); hs = P @ n
        lo = max(1 - R, hs.max()); hi = min(0.5, 1 + hs.min())
        if lo > hi: continue
        t = rng.uniform(lo, hi); w = rng.normal(size=4); w -= (w @ n) * n
        amax = np.sqrt(max(r - max(t, 1 - t) ** 2, 0)); w *= amax * rng.uniform() / max(np.linalg.norm(w), 1e-12)
        a = w + t * n; am = a - n
        V = rng.uniform(-R, R, (20000, 4))
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P[None]) ** 2, 2) <= 1, 1)
        ok &= (V @ n <= t) & (V @ n >= t - 1)
        idx = np.flatnonzero(ok)[:3000]
        idx = idx[np.array([np.all(part_cons(V[i], P, lam, n, PART) >= 0) for i in idx], bool)] if len(idx) else idx
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        return np.r_[P.ravel(), lam, a, V[i], V[j]]
    raise RuntimeError('no start')

best = (-1, None)
for st in range(NS):
    try: z0 = start()
    except RuntimeError: continue
    res = minimize(lambda z: -np.sum((unpack(z)[3] - unpack(z)[4]) ** 2), z0, constraints=cons, method='SLSQP',
                   options={'maxiter': 800, 'ftol': 1e-12})
    z = res.x
    try: viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    except Exception: continue
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
if best[1] is None:
    print(json.dumps({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'lam5max': LAM5MAX, 'best': None})); sys.exit()
P, lam, a, x, y = unpack(best[1]); n = normal(P)
ed = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))[iu]
allp = {'p%d' % (i + 1): P[i] for i in range(5)}; allp.update({'a+': a, 'a-': a - n, 'x': x, 'y': y})
act = [k1 + '-' + k2 for k1 in allp for k2 in allp if k1 < k2 and abs(np.linalg.norm(allp[k1] - allp[k2]) - 1) < 1e-6]
print(json.dumps({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'lam5max': LAM5MAX, 'wreg': WREG, 'nowit': NOWIT, 'best': round(float(best[0]), 6),
                  'lam': [round(float(v), 4) for v in lam], 'edges': [round(float(v), 4) for v in sorted(ed)], 't': round(float(a @ n), 4),
                  'p5n': round(float(P[4] @ n), 4), 'unit_pairs': act}))
OUT = os.environ.get('OUTDIR', 'Borsuk/agents/crux/out'); os.makedirs(OUT, exist_ok=True)
json.dump({'type': 't5', 'r': r, 'rule': RULE, 'part': PART, 'side': SIDE, 'wreg': WREG, 'nowit': NOWIT, 'z': best[1].tolist(), 'val': float(best[0])},
          open('%s/adv5_%s_%s_p%d_s%d_l%s_%d.json' % (OUT, r, RULE.replace(':', '_'), PART, SIDE, LAM5MAX, seed), 'w'))
