"""kkmrule.py (agent t4dep, Open5 scope): CEGAR for SHIFTED-LANDSCAPE rules ("KKM rules") at one five-contact configuration.
Rule: contact-determined continuous landscape g = (g_0..g_4) on Omega5; after seeing K choose a shift beta in R^5 and colour x by
argmax_k g_k(x) + beta_k (closed classes).  Lemma KKM' (open5's Theorem KKM with linear g replaced by any continuous g; proof: KKM
lemma on the shift simplex + monotonicity A_k(beta) ⊇ A_k(beta*) for k maximising beta_k - beta*_k): the rule fails on K at level T
iff ONE shift beta* puts a far pair (>= T) of K into each of the five classes  =>  failure has a 10-point witness (+ contacts).
Fans with apex per K = linear g (regular frame); power diagrams of the contacts with weights per K = g_k = -|x - p_k|^2.
Here g_k(x) = <x, v_k> + sum_i c_ki exp(-|x - z_i|^2 / (2 s^2)) (v: 5x4 free frame, c: 5xN RBF weights on N shell centres z_i).
Adversary: max tau over (beta*, 10 points) [SLSQP multi-start, numerical Jacobian; a LOWER bound on the rule's threshold].
Learner: LP over (v, c, beta_W per pool set W) maximising the margin of target colourings (proper on W's far graph at level TT; chosen
by SAT, nearest to the current rule's classes).  DECISION (named before running): adversary tau < 1 for 3 consecutive rounds at a
configuration where every linear frame is blocked => shifted landscapes are a live family with 10-point witnesses (fund certification);
learner margin <= 0 or tau >= 1 after RMAX rounds => this landscape class is dead there (next: exact refutation of ALL g by SMT).
Usage: kkmrule.py CONF.json RMAX NSTART TT NRBF SIGMA SEED OUT_PREFIX"""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize, linprog
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
from atlas_cegar import load_conf
import kkm_block
from pysat.solvers import Cadical153

P, r = load_conf(sys.argv[1]); RMAX = int(sys.argv[2]); NST = int(sys.argv[3]); TT = float(sys.argv[4]); NR = int(sys.argv[5])
SIG = float(sys.argv[6]); seed = int(sys.argv[7]); OUT = sys.argv[8]
rng = np.random.default_rng(seed); R = np.sqrt(r); CMAX = float(os.environ.get('KR_CMAX', '1.5'))


def omega_sample(n, rmin=0.7):
    Z = rng.normal(size=(n * 20, 4)); Z *= (R * rng.uniform(rmin, 1, len(Z)) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    Z = Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1)]; return Z[:n]


ZC = omega_sample(NR, 0.85) if NR > 0 else np.zeros((0, 4))
V0 = kkm_block.frame(P, 'al'); C0 = np.zeros((5, NR))


def gfun(X, V, C):
    S = X @ V.T
    if NR: S = S + np.exp(-((X[:, None, :] - ZC[None]) ** 2).sum(2) / (2 * SIG * SIG)) @ C.T
    return S


PAIRS = [(i, j) for i in range(10) for j in range(i + 1, 10) if not (j == i + 5 and i < 5)]


def adversary(V, C, nst, gamma=1e-4, warm=()):
    def unpack(z): return np.r_[0.0, z[:4]], z[4:44].reshape(10, 4), z[44]
    def cons(z):
        b, X, tau = unpack(z); out = [r - 1e-6 - (X ** 2).sum(1), (1 - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel()]
        S = gfun(X, V, C) + b; cell = np.r_[np.arange(5), np.arange(5)]; own = S[np.arange(10), cell]
        G = own[:, None] - S; G[np.arange(10), cell] = gamma; out.append((G - gamma).ravel())
        D2 = ((X[:, None, :] - X[None]) ** 2).sum(2)
        out.append(np.array([1 - D2[i, j] for i, j in PAIRS])); out.append(np.array([D2[k, k + 5] - tau * tau for k in range(5)]))
        out.append(np.array([1 - D2[k, k + 5] for k in range(5)]))
        return np.concatenate(out)
    best = (-1.0, None, None); Z = omega_sample(12000, 0.6)
    starts = []
    for Wp in warm:   # previous adversary structures (now split): perturb and re-polish
        X0 = Wp[5:] + rng.normal(scale=0.02, size=(10, 4)); b0 = rng.normal(scale=0.05, size=5); b0[0] = 0; starts.append((b0, X0))
    tries = 0
    while len(starts) < nst + len(warm) and tries < 20 * nst:
        tries += 1
        b0 = rng.normal(scale=0.1, size=5); b0[0] = 0; cl = np.argmax(gfun(Z, V, C) + b0, 1); X0 = np.zeros((10, 4)); ok = True
        for s in range(5):
            W = Z[cl == s]
            if len(W) < 2: ok = False; break
            i = rng.integers(len(W)); d = ((W - W[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1))); X0[s], X0[s + 5] = W[i], W[j]
        if ok: starts.append((b0, X0))
    for b0, X0 in starts:
        res = minimize(lambda z: -z[44], np.r_[b0[1:], X0.ravel(), 0.5], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}],
                       options={'maxiter': 400, 'ftol': 1e-10})
        z = res.x
        if cons(z).min() > -1e-7 and z[44] > best[0]: best = (float(z[44]),) + unpack(z)[:2]
    return best


def far_edges(Wp, T):
    D = np.sqrt(((Wp[:, None, :] - Wp[None]) ** 2).sum(2)); I, J = np.nonzero(np.triu(D >= T, 1)); return list(zip(I.tolist(), J.tolist()))


def colourings(Wp, T, pref, k=12):
    n = len(Wp); E = far_edges(Wp, T); out = []
    s = Cadical153(); v = lambda i, c: 5 * i + c + 1
    for i in range(n):
        s.add_clause([v(i, c) for c in range(5)])
        for c in range(5):
            for c2 in range(c + 1, 5): s.add_clause([-v(i, c), -v(i, c2)])
    for a, b in E:
        for c in range(5): s.add_clause([-v(a, c), -v(b, c)])
    assum = [v(i, int(pref[i])) for i in range(n)]
    for t in range(k):
        # prefer the current classes: try with assumptions dropping progressively
        ok = s.solve(assumptions=assum[:max(0, n - t * 3)]) or s.solve()
        if not ok: break
        m = s.get_model(); col = np.array([next(c for c in range(5) if m[5 * i + c] > 0) for i in range(n)]); out.append(col)
        s.add_clause([-v(i, int(col[i])) for i in range(n)])
    return out


def basis_rows(Wp):
    """g_k(u) = <u, v_k> + Phi(u) . c_k : coefficient row for (v_k, c_k) at point u"""
    Ph = np.exp(-((Wp[:, None, :] - ZC[None]) ** 2).sum(2) / (2 * SIG * SIG)) if NR else np.zeros((len(Wp), 0))
    return np.hstack([Wp, Ph])        # per point: 4 + NR


def learner(pool, cols, Vc, Cc):
    nb = 4 + NR; nvar_g = 5 * nb; nW = len(pool); nv = nvar_g + 5 * nW + 1
    A, bvec = [], []
    for w, (Wp, col) in enumerate(zip(pool, cols)):
        Bm = basis_rows(Wp)
        for u in range(len(Wp)):
            k = int(col[u])
            for l in range(5):
                if l == k: continue
                row = np.zeros(nv); row[k * nb:(k + 1) * nb] -= Bm[u]; row[l * nb:(l + 1) * nb] += Bm[u]
                row[nvar_g + 5 * w + k] -= 1; row[nvar_g + 5 * w + l] += 1; row[-1] = 1; A.append(row); bvec.append(0.0)
    cvec = np.zeros(nv); cvec[-1] = -1
    bounds = [(-1.5, 1.5)] * nvar_g + [(-5, 5)] * (5 * nW) + [(None, 1.0)]
    for k in range(5):
        for i in range(4, nb): bounds[k * nb + i] = (-CMAX, CMAX)
    res = linprog(cvec, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bounds, method='highs')
    if res.status != 0: return -1.0, Vc, Cc
    x = res.x; G = x[:nvar_g].reshape(5, nb); return float(x[-1]), G[:, :4], G[:, 4:]


def best_shift_classes(Wp, V, C):
    S = gfun(Wp, V, C); bestc, bestv = None, 1e9
    for _ in range(400):
        b = rng.normal(scale=0.15, size=5); cl = np.argmax(S + b, 1)
        E = far_edges(Wp, TT); bad = sum(1 for a, c in E if cl[a] == cl[c])
        if bad < bestv: bestv, bestc = bad, cl
    return bestc


pool, cols = [], []; V, C = V0.copy(), C0.copy(); log = open(OUT + '.jsonl', 'a'); t0 = time.time(); below = 0
for rd in range(1, RMAX + 1):
    tau, b, X = adversary(V, C, NST, warm=pool[-4:])
    if X is None: tau, b, X = adversary(V, C, 3 * NST, warm=pool)
    rec = {'conf': os.path.basename(sys.argv[1]), 'r': round(r, 6), 'round': rd, 'tau': round(tau, 6), 'pool': len(pool), 'sec': round(time.time() - t0)}
    below = below + 1 if (X is None or tau < 1 - 1e-6) else 0
    if X is None or below >= 3:
        rec['note'] = 'adversary below 1 for 3 rounds' if X is not None else 'adversary infeasible'
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    Wp = np.vstack([P, X]); pool.append(Wp); cols.append(best_shift_classes(Wp, V, C))
    # make every target colouring proper (nearest SAT colouring), then LP; retry worst sets with alternative colourings
    for w in range(len(pool)):
        E = far_edges(pool[w], TT)
        if any(cols[w][a] == cols[w][c] for a, c in E): cols[w] = colourings(pool[w], TT, cols[w], 1)[0]
    m, V2, C2 = learner(pool, cols, V, C)
    tries = 0
    while m <= 1e-6 and tries < 3 * len(pool):
        w = len(pool) - 1 - (tries % len(pool)); alts = colourings(pool[w], TT, cols[w], 10)
        bestm = (m, None)
        for alt in alts[1:]:
            cc = list(cols); cc[w] = alt; mm, V3, C3 = learner(pool, cc, V, C)
            if mm > bestm[0]: bestm = (mm, (alt, V3, C3))
        if bestm[1] is not None: cols[w] = bestm[1][0]; m, V2, C2 = bestm[0], bestm[1][1], bestm[1][2]
        tries += 1
    rec.update(margin=round(m, 6))
    print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
    if m <= 1e-6: rec2 = {'round': rd, 'note': 'learner infeasible (no landscape of this class splits the pool)'}; print(json.dumps(rec2)); log.write(json.dumps(rec2) + '\n'); break
    V, C = V2, C2
    np.savez(OUT + '_rule.npz', V=V, C=C, ZC=ZC, sigma=SIG)
