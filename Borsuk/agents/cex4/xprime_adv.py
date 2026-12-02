#!/usr/bin/env python3
"""cex4: adversary against crux's Lemma X' (canonical TRI2 choice).  Build an admissible crux set where
 - q's and r's SHALLOW shadows (E < sqrt2) are dense (all gaps < 90 deg), p's shallow shadow has a single gap G = [g0, g0 + W)
   with W slightly > 90 (so the canonical choice is p with the quarter Q0 = [a, a + 90), a in [g0, g0 + W - 90]);
 - inside G: deep fat points y ~ q-side and y' ~ r-side in N(p) (E >= sqrt2) with partners z_j in N(q) and x_j in N(r) in the
   three other quarters (j = 1, 2, 3 relative to Q0 with a = g0 + (W - 90)/2), edges exact; all pairs <= 1.
SLSQP feasibility (maximise margin).  Then check the canonical choice at every admissible rotation.
Usage: xprime_adv.py STARTS SEED [W] [NS]  (NS = shallow points per contact)"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
NST, seed = int(sys.argv[1]), int(sys.argv[2]); W = float(sys.argv[3]) if len(sys.argv) > 3 else 96.0; NSH = int(sys.argv[4]) if len(sys.argv) > 4 else 5; NSHP = int(sys.argv[6]) if len(sys.argv) > 6 else NSH
rng = np.random.default_rng(seed)
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
def coords(k, t, d, ph):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    bb = np.sqrt(max(nu2, 0) / 2); A = mu + d
    return np.r_[mu @ P2, bb * np.cos(ph), bb * np.sin(ph)], nu2, A[i] * A[j] / max(nu2 / 2, 1e-300)
g0 = 0.0; a0 = g0 + (W - 90) / 2                          # canonical quarter Q0 = [a0, a0 + 90)
# point list: (contact, role, target angle window lo, hi) ; roles: 's' shallow, 'f' fat (deep), 'z' partner (any)
pts = []
for k in range(NSHP):                                       # p shallow outside the gap: spread over [g0 + W, g0 + 360)
    c = g0 + W + (360 - W) * (k + 0.5) / NSHP; pts.append((0, 's', c - 0.45 * (360 - W) / NSHP, c + 0.45 * (360 - W) / NSHP))
for cc in (1, 2):                                           # q, r shallow, dense: windows of width 360/NSH * 0.6
    for k in range(NSH):
        c = 360 * (k + 0.5) / NSH; pts.append((cc, 's', c - 0.3 * 360 / NSH, c + 0.3 * 360 / NSH))
MODE = sys.argv[5] if len(sys.argv) > 5 else 'full'
if MODE in ('full', 'q'):
    pts.append((0, 'fq', a0 + 2, a0 + 88))
    for j in (1, 2, 3): pts.append((1, 'z%d' % j, a0 + 90 * j + 2, a0 + 90 * j + 88))
if MODE == 'full':
    pts.append((0, 'fr', a0 + 2, a0 + 88))
    for j in (1, 2, 3): pts.append((2, 'z%d' % j, a0 + 90 * j + 2, a0 + 90 * j + 88))
npt = len(pts); edges = []
for f, cc in (('fq', 1), ('fr', 2)):
    fi = [i for i, p in enumerate(pts) if p[1] == f]
    if fi: edges += [(fi[0], i) for i, p in enumerate(pts) if p[0] == cc and p[1].startswith('z')]
def unpack(v):
    V = v[:-1].reshape(npt, 3); return V, [coords(pts[i][0], *V[i]) for i in range(npt)]
def eqs(v):
    V, C = unpack(v); return np.array([((C[a][0] - C[b][0]) ** 2).sum() - 1 for a, b in edges] or [0.0])
def ineqs(v):
    V, C = unpack(v); mg = v[-1]; X = np.vstack([P] + [c[0][None] for c in C]); out = []
    for i, c in enumerate(C):
        out.append(c[1] - 1e-6)
        role = pts[i][1]; b2 = c[1] / 2; Ai_Aj = c[2] * b2              # E * |b|^2 = A^i A^j
        if role == 's': out.append(np.sqrt(2) * b2 * 0.98 - Ai_Aj)          # shallow: E < sqrt2 (margin 2 %)
        if role in ('fq', 'fr'): out.append(Ai_Aj - np.sqrt(2) * b2)        # deep
        ph = np.degrees(V[i][2]); lo, hi = pts[i][2], pts[i][3]; out += [ph - lo - mg, hi - ph - mg]
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); iu = np.triu_indices(len(X), 1); out += list(1 + 1e-12 - D2[iu])
    return np.array(out)
best = (-99, None); fails = []
for s in range(NST):
    v0 = []
    for (cc, role, lo, hi) in pts:
        if role == 'fq': v0 += [rng.uniform(0.0, 0.08), rng.uniform(0, 0.02), np.radians(rng.uniform(lo, hi))]
        elif role == 'fr': v0 += [rng.uniform(0.92, 1.0), rng.uniform(0, 0.02), np.radians(rng.uniform(lo, hi))]
        else: v0 += [rng.uniform(0.05, 0.95), rng.uniform(0, 0.03) if role == 's' else rng.choice([0.0, rng.uniform(0, 0.1)]), np.radians(rng.uniform(lo, hi))]
    v0 = np.array(v0 + [0.0]); bnds = [(0, 1), (0, 0.33), (None, None)] * npt + [(None, 20)]
    res = minimize(lambda v: -v[-1], v0, method='SLSQP', bounds=bnds, constraints=[{'type': 'eq', 'fun': eqs}, {'type': 'ineq', 'fun': ineqs}], options={'maxiter': 1500, 'ftol': 1e-12})
    ok = np.abs(eqs(res.x)).max() < 1e-9 and ineqs(res.x).min() > -1e-9
    if not ok: fails.append(round(float(max(np.abs(eqs(res.x)).max(), -ineqs(res.x).min())), 5))
    if ok and res.x[-1] > best[0]: best = (float(res.x[-1]), res.x.copy())
print(json.dumps({'mode': MODE, 'W': W, 'NSH': NSH, 'npt': npt, 'starts': NST, 'best_margin': None if best[1] is None else round(best[0], 3), 'least_infeasibility': sorted(fails)[:3]}))
if best[1] is not None:
    V, C = unpack(best[1]); X = np.vstack([P] + [c[0][None] for c in C]); np.save('Borsuk/agents/cex4/out/xprime_X_%d.npy' % seed, X)
    json.dump({'pts': pts, 'V': V.tolist(), 'edges': edges, 'W': W}, open('Borsuk/agents/cex4/out/xprime_%d.json' % seed, 'w'))
