# xadv.py -- adversary for H' (SINGULAR.md s4/s7): grow a finite crux set X (r = 1/3, diam <= 1) to push its normal margin down.
# normal margin m(X): largest eps with a 5-colouring s.t. monochromatic pairs have pessimistic cells L_X >= eps from antipodal.
# angles: sample screen (NS points per cell) then SLSQP (xang-style) for screened pairs; only SLSQP-verified edges are used.
# env: SEED, START (npy path or 'tri'), TL (s), NC (candidates/round), NS, SLACK (deg), TAG, OUTDIR
from tempfile import gettempdir as _paths_tmp
import numpy as np, os, sys, time, json
from scipy.optimize import minimize, nnls
from pysat.solvers import Cadical153
import xconf_lib as xl
r = 1/3; R = np.sqrt(r)
SEED = int(os.environ.get('SEED', '1')); rng = np.random.default_rng(SEED)
TL = float(os.environ.get('TL', '600')); NC = int(os.environ.get('NC', '200')); NS = int(os.environ.get('NS', '64'))
SLACK = float(os.environ.get('SLACK', '8')); TAG = os.environ.get('TAG', 'xadv'); OUTD = os.environ.get('OUTDIR', (_paths_tmp()))
P = np.array([[1/np.sqrt(3), 0, 0, 0], [-1/(2*np.sqrt(3)), 0.5, 0, 0], [-1/(2*np.sqrt(3)), -0.5, 0, 0]])
st = os.environ.get('START', 'tri')
X = P.copy() if st == 'tri' else np.load(st)
t0 = time.time()
def unit(N): d = rng.normal(size=(N, 4)); return d / np.linalg.norm(d, axis=1, keepdims=True)
def cell_rows(Y, i): return xl.rows_minus(Y, Y[i], r)
def cell_samples(A, b, y, N):
    c = y / np.linalg.norm(y); out = []; tot = 0; tries = 0
    while tot < N and tries < 6:
        U = unit(30 * N); U = U[U @ c >= np.cos(np.radians(31))]
        U = U[np.all(U @ A.T >= b - 1e-12, axis=1)]; out.append(U); tot += len(U); tries += 1
    return np.vstack(out)[:N] if tot else np.zeros((0, 4))
def ldp_pt(A, b):
    E = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=50 * E.shape[1]); rr = E @ lam - f
    if np.linalg.norm(rr) < 1e-13 or abs(rr[4]) < 1e-15: return None
    u = -rr[:4] / rr[4]; nu = np.linalg.norm(u)
    return u / nu if nu <= 1 + 1e-9 else None
def exact_angle(A1, b1, p1, A2, b2, p2, hint):
    cons = [{'type': 'ineq', 'fun': lambda z: A1 @ z[:4] - b1, 'jac': lambda z: np.hstack([A1, np.zeros((len(A1), 4))])},
            {'type': 'ineq', 'fun': lambda z: A2 @ z[4:] - b2, 'jac': lambda z: np.hstack([np.zeros((len(A2), 4)), A2])},
            {'type': 'eq', 'fun': lambda z: np.array([z[:4] @ z[:4] - 1, z[4:] @ z[4:] - 1]),
             'jac': lambda z: np.array([np.r_[2 * z[:4], np.zeros(4)], np.r_[np.zeros(4), 2 * z[4:]]])}]
    best = np.inf
    for z0 in ([np.r_[p1, p2]] + ([hint] if hint is not None else [])):
        o = minimize(lambda z: z[:4] @ z[4:], z0, jac=lambda z: np.r_[z[4:], z[:4]], constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-13})
        u, w = o.x[:4], o.x[4:]
        if abs(u @ u - 1) < 1e-8 and abs(w @ w - 1) < 1e-8 and (A1 @ u - b1).min() > -1e-9 and (A2 @ w - b2).min() > -1e-9:
            best = min(best, np.degrees(np.arccos(np.clip(-(u @ w), -1, 1))))
    return best
class State:
    def __init__(s, X):
        s.X = X; n = len(X); s.rows = [cell_rows(X, i) for i in range(n)]
        s.p = [ldp_pt(*s.rows[i]) for i in range(n)]; s.act = np.array([q is not None for q in s.p])
        s.S = [cell_samples(*s.rows[i], X[i], NS) if s.act[i] else np.zeros((0, 4)) for i in range(n)]
        for i in range(n):
            if s.act[i]: s.S[i] = np.vstack([s.S[i], s.p[i][None]])
        s.ang = {}
    def screen(s, i, j):
        if len(s.S[i]) == 0 or len(s.S[j]) == 0: return np.inf, None
        M = -(s.S[i] @ s.S[j].T); k = np.unravel_index(np.argmax(M), M.shape)
        return np.degrees(np.arccos(np.clip(M[k], -1, 1))), np.r_[s.S[i][k[0]], s.S[j][k[1]]]
    def all_angles(s, emax):
        n = len(s.X); D = np.sqrt(((s.X[:, None] - s.X[None]) ** 2).sum(-1)); s.ang = {}
        for i in range(n):
            if not s.act[i]: continue
            for j in range(i + 1, n):
                if not s.act[j] or D[i, j] < 2 - 2 * R - 2 * np.sin(np.radians(emax) / 2) - 1e-9: continue
                a0, h = s.screen(i, j)
                if a0 > emax + SLACK: continue
                a = exact_angle(*s.rows[i], s.p[i], *s.rows[j], s.p[j], h)
                if a < emax: s.ang[(i, j)] = a
    def margin(s, emax, tri=(0, 1, 2)):
        n = len(s.X)
        def sat(eps, want=False):
            S = Cadical153()
            for k in range(n):
                if s.act[k]: S.add_clause([5 * k + c + 1 for c in range(5)])
            for (i, j), a in s.ang.items():
                if a < eps:
                    for c in range(5): S.add_clause([-(5 * i + c + 1), -(5 * j + c + 1)])
            for k, v in enumerate(tri): S.add_clause([5 * v + k + 1])
            ok = S.solve(); col = None
            if ok and want:
                m = set(l for l in S.get_model() if l > 0); col = np.array([next((c for c in range(5) if 5 * k + c + 1 in m), -1) for k in range(n)])
            S.delete(); return ok, col
        if sat(emax)[0]: lo, hi = emax, None
        else:
            lo, hi = 0.0, emax
            for _ in range(12):
                mid = (lo + hi) / 2
                if sat(mid)[0]: lo = mid
                else: hi = mid
        return lo, sat(lo - 1e-6, True)[1]
def candidates_partner(st, N):
    # partner-face candidates: c = y - u, u in L_X(y) (points of Omega_X at distance 1 from y along y's cell), slightly jittered
    act = np.nonzero(st.act)[0]; out = []
    for _ in range(N):
        i = int(rng.choice(act)); S_ = st.S[i]
        if len(S_) == 0: continue
        u = S_[rng.integers(len(S_))]; c = st.X[i] - u * (1 - abs(rng.normal(0, 0.01)))
        if np.linalg.norm(c) > R: c = c * (R / np.linalg.norm(c))
        if np.all(((st.X - c) ** 2).sum(1) <= 1 + 1e-12): out.append(c)
    return np.array(out) if out else np.zeros((0, 4))
def candidates(X, N):
    # points of Omega_X = B(0,R) cap /\ B(z,1): half on the circumsphere (fat cells), half in the outer shell
    out = []; tot = 0; tries = 0
    while tot < N and tries < 40:
        U = unit(20 * N); rad = np.where(rng.random(20 * N) < 0.5, R, np.sqrt(rng.uniform(0.27, r, 20 * N)))
        Y = U * rad[:, None]
        ok = np.all(((Y[:, None, :] - X[None]) ** 2).sum(-1) <= 1 + 1e-12, axis=1)
        out.append(Y[ok]); tot += ok.sum(); tries += 1
    return np.vstack(out)[:N] if tot else np.zeros((0, 4))
def kill_score(s, c, col, eps):
    # add c: its cell rows (with X), others' cells shrink by c's ball; count colours of verified eps-conflicts of c
    Y = np.vstack([s.X, c[None]]); A, b = xl.rows_minus(Y, c, r); pc = ldp_pt(A, b)
    if pc is None: return -1, set()
    Sc = np.vstack([cell_samples(A, b, c, NS), pc[None]])
    hit = set(); n = len(s.X); D = np.linalg.norm(s.X - c, axis=1)
    order = np.argsort(-D)
    for j in order:
        if not s.act[j] or col[j] < 0 or col[j] in hit or D[j] < 2 - 2 * R - 2 * np.sin(np.radians(eps) / 2): continue
        # j's cell shrinks by c: <X_j - c, u> >= |X_j - c|^2/2
        A2, b2 = s.rows[j]; d = s.X[j] - c; A2 = np.vstack([A2, d[None]]); b2 = np.r_[b2, d @ d / 2]
        Sj = s.S[j][s.S[j] @ d >= d @ d / 2 - 1e-12]
        if len(Sj) == 0: continue
        M = -(Sc @ Sj.T); k = np.unravel_index(np.argmax(M), M.shape); a0 = np.degrees(np.arccos(np.clip(M[k], -1, 1)))
        if a0 > eps + SLACK: continue
        pj = Sj[k[1]]
        a = exact_angle(A, b, pc, A2, b2, pj, np.r_[Sc[k[0]], Sj[k[1]]])
        if a < eps: hit.add(int(col[j]))
    return len(hit), hit
SATETA = float(os.environ.get('SAT', '0'))
def saturate_set(X):
    if SATETA <= 0: return X
    X = X.copy()
    for _ in range(3000):
        Y = []; tot = 0; tries = 0
        while tot < 3000 and tries < 100:
            U_ = rng.normal(size=(12000, 4)); U_ /= np.linalg.norm(U_, axis=1, keepdims=True)
            Z = U_ * (R * rng.uniform(0, 1, size=(12000, 1)) ** 0.25)
            ok = np.ones(len(Z), bool)
            for k in range(0, len(X), 256): ok &= np.all(((Z[:, None, :] - X[None, k:k + 256]) ** 2).sum(-1) <= 1 + 1e-12, axis=1)
            Y.append(Z[ok]); tot += ok.sum(); tries += 1
        Y = np.vstack(Y)[:3000]; m = np.full(len(Y), np.inf)
        for k in range(0, len(X), 256): m = np.minimum(m, np.sqrt(((Y[:, None, :] - X[None, k:k + 256]) ** 2).sum(-1)).min(1))
        i = int(np.argmax(m))
        if m[i] <= SATETA: break
        X = np.vstack([X, Y[i][None]])
    return X
X = saturate_set(X)
log = open(os.path.join(OUTD, TAG + '.jsonl'), 'a'); EMAX = 60.0
s = State(X); s.all_angles(EMAX); m, col = s.margin(EMAX); best = m; rnd = 0
print(json.dumps({'round': 0, 'n': len(s.X), 'active': int(s.act.sum()), 'margin': round(m, 3), 'sec': round(time.time() - t0, 1)}), file=log, flush=True)
stall = 0
def try_set(Xn):
    t = State(saturate_set(Xn)); t.all_angles(EMAX); mm, cc = t.margin(EMAX); return t, mm, cc
while time.time() - t0 < TL:
    rnd += 1; PF = float(os.environ.get('PFRAC', '0'))
    C = np.vstack([candidates(s.X, int(NC * (1 - PF))), candidates_partner(s, int(NC * PF))]); scored = []
    for c in C:
        sc, _ = kill_score(s, c, col, m); scored.append((sc, rng.random(), c))
        if sc == 5 and sum(1 for q in scored if q[0] == 5) >= 3: break
    scored.sort(key=lambda q: (-q[0], q[1])); moves = []
    for sc, _, c in scored[:3]:
        if sc < 0: continue
        t, mm, cc = try_set(np.vstack([s.X, c[None]])); moves.append((mm, 'add', sc, t, cc))
    nonc = [i for i in range(3, len(s.X))]
    for i in rng.permutation(nonc)[:int(os.environ.get('NDEL', '3'))]:
        t, mm, cc = try_set(np.delete(s.X, i, axis=0)); moves.append((mm, 'del', -1, t, cc))
    for _ in range(int(os.environ.get('NMOVE', '0'))):
        if not nonc: break
        i = int(rng.choice(nonc)); sig = float(os.environ.get('SIG', '0.03'))
        y = s.X[i] + sig * rng.normal(size=4)
        if rng.random() < 0.5: y = y * (R / np.linalg.norm(y))          # snap to the circumsphere half the time
        elif np.linalg.norm(y) > R: y = y * (R / np.linalg.norm(y))
        others = np.delete(s.X, i, axis=0)
        if np.any(((others - y) ** 2).sum(1) > 1 + 1e-12): continue
        Xn = s.X.copy(); Xn[i] = y
        t, mm, cc = try_set(Xn); moves.append((mm, 'move', -1, t, cc))
    if not moves: break
    moves.sort(key=lambda q: q[0]); mm, kind, sc, t, cc = moves[0]
    if mm <= m + 1e-3:
        stall = 0 if mm < m - 1e-3 else stall + 1
        s, m, col = t, mm, cc
    else: stall += 1
    best = min(best, m)
    rec = {'round': rnd, 'n': len(s.X), 'active': int(s.act.sum()), 'move': kind, 'score': sc, 'margin': round(m, 3), 'best': round(best, 3), 'sec': round(time.time() - t0, 1)}
    print(json.dumps(rec), file=log, flush=True)
    if m <= best + 1e-9: np.save(os.path.join(OUTD, TAG + '_X.npy'), s.X)
    if stall >= int(os.environ.get('STALL', '40')): break
np.save(os.path.join(OUTD, TAG + '_X.npy'), s.X)
print(json.dumps({'final': True, 'n': len(s.X), 'margin': round(m, 3), 'best': round(best, 3), 'rounds': rnd, 'sec': round(time.time() - t0, 1)}), file=log, flush=True)
