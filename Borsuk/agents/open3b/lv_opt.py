r"""lv_opt.py - escape region of the barrier (PATCH.md §6): search offsets / scale / small theta perturbations of the levels construction
for admissible sets whose non-contacts ALL have |b| >= m with m as large as possible, keeping exact-Lemma-X blocking (T = 1, all
points far; float, 3 deg grid).  Usage: lv_opt.py n NITER SEED thT thA rho"""
import sys, itertools, math; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import levels_open3 as levels
n, NIT, SEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
import os; MARGIN = float(os.environ.get('MARGIN', '2e-5'))
thT0 = np.array([float(v) for v in sys.argv[4].split(',')]); thA0 = np.array([float(v) for v in sys.argv[5].split(',')]); rr0 = np.array([float(v) for v in sys.argv[6].split(',')])
rng = np.random.default_rng(SEED); L = 3; t = 180.0 / n
P2 = np.array([[0, 1 / math.sqrt(3)], [-0.5, -1 / (2 * math.sqrt(3))], [0.5, -1 / (2 * math.sqrt(3))]])
def param(k, plus, th, g):
    w = P2[k]; wp = P2[(k + 1) % 3]; wm = P2[(k - 1) % 3]
    base, other = (wp, wm) if plus else (wm, wp)
    u0 = other - base; v = w - base; sgn = -np.sign(u0[0] * v[1] - u0[1] * v[0])
    c, s = math.cos(math.radians(th)), math.sin(math.radians(th)) * sgn
    u = np.array([u0[0] * c - u0[1] * s, u0[0] * s + u0[1] * c]); d = 2 * math.cos(math.radians(th + 60)) / (1 + g @ g)
    return np.r_[base + d * u, d * g]
DESIGN = []
def build(thT, thA, rho, offs):
    global DESIGN
    X = [np.r_[P2[k], 0, 0] for k in range(3)]; DESIGN = []
    for k in range(3):
        for l in range(L):
            cll = math.cos(math.radians(60 - thT[l] - thA[l]))
            gs = [rho[l] * np.array([math.cos(math.radians(offs[k] + l * 2 * t / L + 2 * t * j)), math.sin(math.radians(offs[k] + l * 2 * t / L + 2 * t * j))]) for j in range(n)]
            for j in range(n):
                g1, g2 = gs[j], gs[(j + 1) % n]; det = g1[0] * g2[1] - g1[1] * g2[0]
                h = np.array([(-cll * g2[1] + cll * g1[1]) / det, (-g1[0] * cll + g2[0] * cll) / det])
                X.append(param(k, True, thT[l], g1)); X.append(param((k + 1) % 3, False, thA[l], h))
                ia = len(X) - 1; it_ = len(X) - 2; inext = it_ + 2 if j < n - 1 else it_ - 2 * (n - 1)
                DESIGN.append((it_, ia)); DESIGN.append((inext, ia)); DESIGN.append((it_, k)); DESIGN.append((ia, (k + 1) % 3))
    return np.array(X)
def evaluate(X):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
    if D2.max() > 1 + 1e-10: return None
    M2 = D2.copy()
    for a, c in DESIGN: M2[a, c] = M2[c, a] = 0
    M2[0, 1] = M2[1, 0] = M2[0, 2] = M2[2, 0] = M2[1, 2] = M2[2, 1] = 0
    if M2.max() > 1 - MARGIN: return None
    bn = np.linalg.norm(X[3:, 2:], axis=1); m = bn.min()
    adj = D2 >= 1 - 1e-9; ang = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    S = [np.r_[[False] * 3, np.ones(len(X) - 3, bool)] & adj[:, k] for k in range(3)]
    for phi in np.arange(0, 90, 3.0):
        q = (((ang - phi) % 360) // 90).astype(int)
        for p, qq in itertools.permutations(range(3), 2):
            I, J = np.nonzero(adj[np.ix_(S[p], S[qq])])
            got = set(zip(q[S[p]][I].tolist(), q[S[qq]][J].tolist()))
            if len(got) < 12 and any((j, jp) not in got for j, jp in itertools.permutations(range(4), 2)): return (m, False)
    return (m, True)
best = (0, None)
import os
LOCAL = os.environ.get('LOCAL')          # 'scale,o1,o2,o3': hill-climb from these
cur = None
if LOCAL: v = [float(a) for a in LOCAL.split(',')]; cur = (v[0], np.array(v[1:4]), thT0.copy(), thA0.copy())
for it in range(NIT):
    if cur is None:
        scale = rng.uniform(1.3, 2.2); offs = rng.uniform(0, 360, 3)
        thT = thT0 + rng.normal(scale=0.3, size=3) * (it > 0); thA = np.maximum(thA0 + rng.normal(scale=0.3, size=3) * (it > 0), 0.05)
    else:
        sc0, of0, tT0, tA0 = cur
        scale = sc0 * math.exp(rng.normal(scale=0.03)); offs = of0 + rng.normal(scale=3.0, size=3)
        thT = tT0 + rng.normal(scale=0.15, size=3); thA = np.maximum(tA0 + rng.normal(scale=0.15, size=3), 0.05)
    W, selfok = levels.system(n, list(thT), list(thA))
    if selfok < 0: continue
    s, cyc = levels.best_slack(W, L)
    if s <= 0: continue
    x = levels.solve_x(W, L, s / 2); rho = scale * np.exp(x - x[0])
    res = evaluate(build(thT, thA, rho, offs))
    if res is None or not res[1]: continue
    if res[0] > best[0]:
        best = (res[0], (thT.tolist(), thA.tolist(), rho.tolist(), offs.tolist()))
        if cur is not None: cur = (scale, offs, thT, thA)
        print(f'it {it}: admissible (margin {MARGIN}) + blocked, min |b| {res[0]:.4f}; ARGS ' + ' '.join(','.join(repr(float(v)) for v in a) for a in best[1]), flush=True)
print('BEST', best[0], 'ARGS', ' '.join(','.join(repr(float(v)) for v in a) for a in best[1]) if best[1] else None)
