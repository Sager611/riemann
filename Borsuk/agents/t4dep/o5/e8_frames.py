"""e8_frames.py (agent t4dep, Open5 scope, E8): EXACT refutation of ALL fixed frames with offsets chosen per K at one configuration.
Rule class: any 5 vectors v_0..v_4 in R^4 fixed by the configuration (power diagrams with arbitrary sites: regular fans of any rotation,
the contacts' power diagram, any frame), offsets beta chosen after seeing K, closed cells {x : <x, v_k> + beta_k >= <x, v_l> + beta_l}.
CEGAR: adversary = open5's kkm_block.solve (KKM witness at tau = 1 for the learner's frame, with slack: other distances <= 1 - SL,
|x|^2 <= r - SL) made EXACT (rational points on a 2^-40 grid; each unit pair y = x + u with u an exact rational unit vector
(inverse stereographic image of a rational point)), checked in exact arithmetic (all distances <= 1, unit pairs = 1, inside the ball
strictly, within 1 of the exact contacts); learner = z3 over (V in R^{5x4}, beta_W, colours): every witness set (contacts + 10 points)
properly coloured (no unit pair in one class), strict argmax margin 1 (scale-free: a working rule with closed cells perturbs to strict).
UNSAT => THEOREM at this configuration: every frame with offsets per K has a closed cell containing a unit pair of one witness set.
Usage: e8_frames.py CONF.json ROUNDS NST SEED OUT_PREFIX"""
import sys, os, json, time, itertools
import numpy as np
from fractions import Fraction as Fr
import z3
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_block
J = json.load(open(sys.argv[1])); ROUNDS = int(sys.argv[2]); NST = int(sys.argv[3]); seed = int(sys.argv[4]); OUT = sys.argv[5]
C = [[Fr(t) for t in p] for p in J['contacts']]; R2 = Fr(J['R']); P = np.array([[float(v) for v in p] for p in C]); r = float(R2)
rng = np.random.default_rng(seed); SL = 1e-6; GRID = 2 ** 40


def q(v): return Fr(int(round(v * GRID)), GRID)


def rat_unit(d):
    """exact rational unit vector close to the float unit vector d (inverse stereographic projection from the pole -e_k, k = argmin d_k)"""
    k = int(np.argmin(d)); idx = [i for i in range(4) if i != k]
    t = [d[i] / (1 + d[k]) for i in idx]; tq = [Fr(int(round(x * 2 ** 30)), 2 ** 30) for x in t]; s = sum(x * x for x in tq)
    u = [None] * 4
    for j, i in enumerate(idx): u[i] = 2 * tq[j] / (1 + s)
    u[k] = (1 - s) / (1 + s)
    return u


def d2(a, b): return sum((x - y) ** 2 for x, y in zip(a, b))


def exact_witness(X):
    """X: 10 x 4 float (x_s = X[s], y_s = X[s+5]); returns exact points or None"""
    pts = [None] * 10
    for s in range(5):
        x = [q(v) for v in X[s]]; dv = X[s + 5] - X[s]; dv = dv / np.linalg.norm(dv); u = rat_unit(dv)
        assert sum(c * c for c in u) == 1
        pts[s] = x; pts[s + 5] = [a + b for a, b in zip(x, u)]
    for p in pts:
        if not sum(c * c for c in p) < R2: return None
        if not all(d2(p, c) <= 1 for c in C): return None
    for i, j in itertools.combinations(range(10), 2):
        dd = d2(pts[i], pts[j])
        if j == i + 5 and i < 5:
            if dd != 1: return None
        elif dd > 1: return None
    return pts


from scipy.optimize import minimize
PAIRS = kkm_block.PAIRS
ZS = None


def omega_pts(n):
    R = np.sqrt(r); Z = rng.normal(size=(n * 3, 4)); Z *= (R * rng.uniform(0.7, 1, len(Z)) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    return Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1)]


def closed_members(S, tol):
    mx = S.max(1, keepdims=True); M = S >= mx - tol; return M


def balanced_b(V, Z, it=300):
    b = np.zeros(5); S = Z @ V.T; sc = np.std(S) + 1e-9; tol = 1e-9 * sc
    for _ in range(it):
        M = closed_members(S + b, tol); cnt = (M / M.sum(1, keepdims=True)).sum(0) / len(Z); b += 0.5 * sc * (0.2 - cnt)
    return b - b[0]


def solve_bal(V, nst, maxiter=500, gamma=0.0):
    """open5's kkm_block.solve with balanced random offsets as starts (works for degenerate frames too)."""
    global ZS
    if ZS is None: ZS = omega_pts(20000)
    def unpack(z): return np.r_[0.0, z[:4]], z[4:44].reshape(10, 4), z[44]
    def cons(z):
        b, X, tau = unpack(z); out = [r - SL - (X ** 2).sum(1), (1 - SL - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel()]
        S = X @ V.T + b; cell = np.r_[np.arange(5), np.arange(5)]; own = S[np.arange(10), cell]
        G = own[:, None] - S; G[np.arange(10), cell] = gamma; out.append((G - gamma).ravel())
        D2 = ((X[:, None, :] - X[None]) ** 2).sum(2)
        out.append(np.array([1 - SL - D2[i, j] for i, j in PAIRS])); out.append(np.array([D2[k, k + 5] - tau * tau for k in range(5)]))
        out.append(np.array([1 - D2[k, k + 5] for k in range(5)]))
        return np.concatenate(out)
    b_bal = balanced_b(V, ZS); best = (-1.0, None, None)
    for st in range(nst):
        SS = ZS @ V.T; sc = np.std(SS) + 1e-9
        # identical rows of V (up to 1e-9) keep identical offsets so that their closed cells coincide (ties)
        grp = [min(k2 for k2 in range(5) if np.abs(V[k2] - V[k]).max() <= 1e-9 * (np.abs(V).max() + 1e-12)) for k in range(5)]
        noise = rng.normal(scale=0.1 * sc, size=5); b0 = b_bal + np.array([noise[grp[k]] for k in range(5)])
        b0 = np.array([b0[grp[k]] for k in range(5)]); b0 = b0 - b0[0]
        Mm = closed_members(SS + b0, 1e-9 * sc); X0 = np.zeros((10, 4)); ok = True
        for s_ in range(5):
            Wp = ZS[Mm[:, s_]]
            if len(Wp) < 2: ok = False; break
            i = rng.integers(len(Wp)); d = ((Wp - Wp[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1))); X0[s_], X0[s_ + 5] = Wp[i], Wp[j]
        if not ok: continue
        res = minimize(lambda z: -z[44], np.r_[b0[1:], X0.ravel(), 0.5], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}],
                       options={'maxiter': maxiter, 'ftol': 1e-12})
        z = res.x
        if cons(z).min() > -1e-10 and z[44] > best[0]: best = (float(z[44]),) + unpack(z)[:2]
    return best


fam = []; log = open(OUT + '.jsonl', 'a'); t0 = time.time()
sol = z3.Solver(); Vz = [[z3.Real('v_%d_%d' % (k, i)) for i in range(4)] for k in range(5)]
V = kkm_block.frame(P, 'al')     # start from the aligned frame
for rd in range(ROUNDS):
    tau, b, X = solve_bal(V, NST)
    if X is None or tau < 1 - 1e-9: tau, b, X = solve_bal(V, 4 * NST)
    rec = {'round': rd, 'tau': None if X is None else round(tau, 9), 'sec': round(time.time() - t0)}
    if X is None or tau < 1 - 1e-9:
        rec['note'] = 'adversary found no unit-pair witness for the learner frame: candidate working frame (numerical)'
        rec['V'] = np.round(V, 6).tolist(); print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    W = exact_witness(X)
    if W is not None:   # sanity: the current frame must fail on W (closed cells) for random shifts; else the witness is useless
        Sf = np.array([[float(v) for v in p] for p in C + W]); Dm = ((Sf[:, None] - Sf[None]) ** 2).sum(2)
        Ii, Jj = np.nonzero(np.triu(Dm >= 1 - 1e-12, 1)); sc = Sf @ V.T; ok_split = False
        for bb in rng.normal(scale=np.std(sc) + 1e-9, size=(4000, 5)):
            lab = np.argmax(sc + bb, 1)
            if not (lab[Ii] == lab[Jj]).any(): ok_split = True; break
        if ok_split: rec['note'] = 'witness split by the current frame after exactification (tie); retry'; W = None
    if W is None:
        rec['note'] = 'exactification failed; retry'; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); continue
    fam.append(W); w = len(fam) - 1
    S = C + W; bt = [z3.Real('b_%d_%d' % (w, k)) for k in range(5)]; col = [z3.Int('c_%d_%d' % (w, u)) for u in range(15)]
    for u in range(15):
        sol.add(col[u] >= 0, col[u] <= 4)
        for k in range(5):
            sol.add(z3.Implies(col[u] == k, z3.And([z3.Sum([z3.RealVal(S[u][i]) * Vz[k][i] for i in range(4)]) + bt[k] >=
                                                     z3.Sum([z3.RealVal(S[u][i]) * Vz[l][i] for i in range(4)]) + bt[l] + 1 for l in range(5) if l != k])))
    for a, c in itertools.combinations(range(15), 2):
        if d2(S[a], S[c]) >= 1: sol.add(col[a] != col[c])
    res = sol.check(); rec.update(fam=len(fam), z3=str(res), sec=round(time.time() - t0))
    json.dump({'conf': sys.argv[1], 'family': [[[str(v) for v in p] for p in Wx] for Wx in fam]}, open(OUT + '_fam.json', 'w'))
    if res == z3.unsat:
        rec['note'] = 'UNSAT: no frame with offsets per K splits every witness set'; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    m = sol.model()
    def val(x):
        v = m.eval(x, model_completion=True); return float(Fr(v.numerator_as_long(), v.denominator_as_long()))
    V = np.array([[val(Vz[k][i]) for i in range(4)] for k in range(5)])
    V = V / np.abs(V).max()
    print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
