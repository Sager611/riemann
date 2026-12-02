"""Generator of corner-form certificates for ONE five-contact configuration and an explicit power diagram (agent p7cert, DR_note T3).
Contacts: exact rationals from a JSON ('contacts': list of 5 points as strings); weights W (5 rationals) define the power cells
{x : |x - p_i|^2 - w_i <= |x - p_j|^2 - w_j}.  The cell of contact CELL is relabelled to index 0; in a-coordinates (origin o, a_j =
<x - o, p_0 - p_j>) it is a_j >= c_j = (w_j - w_0)/2, |x - p_j| <= 1.  Single 'vertex' s* = (1 - |p_a - p_b|^2).  Floating point, NOT
trusted: verified exactly by powone_check.py.  Usage: powone.py CONF.json CELL W0,W1,W2,W3,W4 FACET OUT [MINH_LOG2]
(FACET -1 writes the header; the header has SYM 1: facets with sg = -1 only)."""
import sys, numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
SC = 24
def Emat(s):
    Q = np.zeros((5,5))
    for k,(a,b) in enumerate(PR): Q[a,b] = Q[b,a] = 1 - s[k]
    E = np.zeros((4,4))
    for j in range(4):
        for k in range(4): E[j,k] = Q[0,j+1] if j == k else (Q[0,j+1] + Q[0,k+1] - Q[j+1,k+1]) / 2
    return E
def cvec(s, beta):
    D = np.zeros(5)
    for k,(a,b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
    return beta * (D[1:] - D[0]) / 2
import json
a = sys.argv
CONF = json.load(open(a[1])); CELL = int(a[2]); WS = a[3]; FACET = int(a[4]); OUT = a[5]
MINH = 2.0**-(int(a[6]) if len(a) > 6 else 12)
Pq = [[F(t) for t in p] for p in CONF['contacts']]; Wq = [F(t) for t in WS.split(',')]
perm = [CELL] + [i for i in range(5) if i != CELL]
Pp = [Pq[i] for i in perm]; Wp = [Wq[i] for i in perm]
sq = [1 - sum((Pp[i][t] - Pp[j][t]) ** 2 for t in range(4)) for (i, j) in PR]
SV = [np.array([float(v) for v in sq])]
EV = np.array([Emat(s) for s in SV]); EPS = np.array([np.diag(E) for E in EV]); NV = 1
CV = np.array([[float((Wp[j + 1] - Wp[0]) / 2) for j in range(4)]])
Tf = np.linalg.inv(np.linalg.cholesky(EV[0])).T
Tint = np.round(Tf * 2**SC).astype(np.int64); T = Tint / 2.0**SC
def Fz(z, d):
    out = np.zeros(NV); J = np.zeros((NV, 19))
    for sgn, off in ((1, 0), (-1, 9)):
        nu, th, t00 = z[off:off+4], z[off+4:off+8], z[off+8]
        w = sgn*d + nu - 2*th; Th = th.sum(); Tp = Th + t00
        Ew = EV @ w; quad = Ew @ w; we = EPS @ w
        out += quad/(4*Tp) + we/2 - CV @ nu + Th + t00
        gw = EPS/2 + Ew/(2*Tp); dQ = quad/(4*Tp*Tp)
        J[:, off:off+4] = gw - CV; J[:, off+4:off+8] = -2*gw + (1 - dQ)[:, None]; J[:, off+8] = 1 - dQ
    out -= np.sqrt(np.einsum('i,vij,j->v', d, EV, d))
    return out, J
SYM = True
ZINIT = np.r_[[0.05]*4, [0.1]*4, 0.1, [0.05]*4, [0.1]*4, 0.1, 0.0]
A2 = np.zeros((2, 19)); A2[0, 4:9] = 1; A2[1, 13:18] = 1
BND = [(0, None)] * 18 + [(None, None)]
def minimax(d, z0):
    cache = {}
    def FF(z):
        k = z.tobytes()
        if k not in cache: cache.clear(); cache[k] = Fz(z, d)
        return cache[k]
    cons = [{'type': 'ineq', 'fun': lambda z: z[18] - FF(z)[0], 'jac': lambda z: np.c_[-FF(z)[1][:, :18], np.ones(NV)]},
            {'type': 'ineq', 'fun': lambda z: A2 @ z - 1e-7, 'jac': lambda z: A2}]
    z0 = z0.copy(); z0[18] = Fz(z0, d)[0].max()
    best = None
    for start in (z0, ZINIT):
        s0 = start.copy(); s0[18] = Fz(s0, d)[0].max()
        res = minimize(lambda z: z[18], s0, jac=lambda z: np.eye(19)[18], method='SLSQP', bounds=BND, constraints=cons,
                       options={'maxiter': 400, 'ftol': 1e-13})
        z = np.maximum(res.x, 0)
        if z[4:9].sum() <= 0: z[8] = 1e-7
        if z[13:18].sum() <= 0: z[17] = 1e-7
        z[18] = Fz(z, d)[0].max()
        if best is None or z[18] < best[18]: best = z
        if res.success and best[18] < 0: break
    return best
def rnd(v): return np.maximum(np.round(np.asarray(v) * 2**SC), 0).astype(np.int64)
def G_Q(rule, X, X0):
    zm, nu0, th, t00 = rule
    nu = nu0[None, :] - zm[None, :] * (X - X0[None, :]); w = X + nu - 2*th[None, :]; Tp = th.sum() + t00
    if Tp <= 0 or (zm.any() and nu[:, zm > 0].min() < 1e-12): return None   # non-adapting nu = nu0 >= 0 exactly (dyadic)
    quad = np.einsum('ci,vij,cj->cv', w, EV, w)
    return quad/(4*Tp) + (w @ EPS.T)/2 - nu @ CV.T + th.sum() + t00
def G_M(ms, X):
    out = np.empty((8, NV))
    for c in range(8):
        nu, th, t00 = ms[c]
        g = G_Q((np.zeros(4), nu, th, t00), X[c:c+1], X[c])
        if g is None: return None
        out[c] = g[0]
    return out
def G_B(X): return np.maximum(X[:, None, :]*CV[None, :, :], X[:, None, :]/2).sum(-1)
nleaf = 0; nnode = 0; worst = -np.inf; fails = 0; NRULE = {'B': 0, 'Q': 0, 'M': 0}
USE_M = True
def patch(v0, h, ax, z0, out, depth):
    global nleaf, nnode, worst, fails
    nnode += 1
    fr = [i for i in range(4) if i != ax]
    d0 = T @ v0
    C = np.array([[v0[i] + (h if (c >> fr.index(i)) & 1 else -h) if i in fr else v0[i] for i in range(4)] for c in range(8)])
    X = C @ T.T
    n = np.einsum('i,vij,j->v', d0, EV, d0); m = np.einsum('i,vij,cj->cv', d0, EV, X)
    z = minimax(d0, z0)
    if m.min() > 0:
        rows = np.abs(T[:, fr]).sum(1) * h
        cand = []
        for side, X0, XX in ((0, d0, X), (1, -d0, -X)):
            off = 9*side; nu0 = rnd(z[off:off+4]); th = rnd(z[off+4:off+8]); t00 = rnd([z[off+8]])[0]
            if th.sum() + t00 == 0: t00 = 1
            nu0f, thf, t00f = nu0 / 2.0**SC, th / 2.0**SC, t00 / 2.0**SC
            act = (nu0f >= rows * (1 + 1e-6) + 1e-9).astype(float)
            rs = []
            for zm in ([act] if act.any() else []) + [np.zeros(4)]:
                g = G_Q((zm, nu0f, thf, t00f), XX, X0)
                if g is not None: rs.append((('Q', int(sum(int(zm[j]) << j for j in range(4))), nu0, th, t00), g))
            rs.append((('B',), G_B(XX)))
            cand.append(rs)
        best = None
        for rp, gp in cand[0]:
            for rm, gm in cand[1]:
                viol = ((gp + gm) * np.sqrt(n)[None, :] - m) / m
                vm = viol.max()
                if best is None or vm < best[0]: best = (vm, rp, rm)
        if best[0] < -1e-9:
            nleaf += 1; worst = max(worst, best[0]); NRULE[best[1][0]] += 1; NRULE[best[2][0]] += 1
            out.append(' L ' + fmt(best[1]) + ' ' + fmt(best[2])); return
        if USE_M:
            zc = [minimax(X[c], z) for c in range(8)]
            mcand = []
            for side, XX in ((0, X), (1, -X)):
                off = 9*side; ms = []; msi = []
                for c in range(8):
                    nu0 = rnd(zc[c][off:off+4]); th = rnd(zc[c][off+4:off+8]); t00 = rnd([zc[c][off+8]])[0]
                    if th.sum() + t00 == 0: t00 = 1
                    ms.append((nu0 / 2.0**SC, th / 2.0**SC, t00 / 2.0**SC)); msi.append((nu0, th, t00))
                gm_ = G_M(ms, XX)
                mcand.append([(('M', msi), gm_)] if gm_ is not None else [])
            for rp, gp in mcand[0] + cand[0]:
                for rm, gm in mcand[1] + cand[1]:
                    if rp[0] != 'M' and rm[0] != 'M': continue
                    viol = ((gp + gm) * np.sqrt(n)[None, :] - m) / m
                    vm = viol.max()
                    if vm < best[0]: best = (vm, rp, rm)
            if best[0] < -1e-9:
                nleaf += 1; worst = max(worst, best[0]); NRULE[best[1][0]] += 1; NRULE[best[2][0]] += 1
                out.append(' L ' + fmt(best[1]) + ' ' + fmt(best[2])); return
    if h / 2 < MINH:
        fails += 1; nleaf += 1; out.append(' L B B'); print('FAIL patch', v0, h, ax, file=sys.stderr); return
    out.append(' N')
    for c in range(8):
        v = v0.copy()
        for q in range(3): v[fr[q]] += h/2 if (c >> q) & 1 else -h/2
        patch(v, h/2, ax, z, out, depth + 1)
def fmt(r):
    if r[0] == 'B': return 'B'
    if r[0] == 'M': return 'M ' + ' '.join('%s %s %d' % (' '.join(str(int(x)) for x in nu), ' '.join(str(int(x)) for x in th), int(t00)) for nu, th, t00 in r[1])
    _, zm, nu0, th, t00 = r
    return 'Q %d %s %s %d' % (zm, ' '.join(str(int(x)) for x in nu0), ' '.join(str(int(x)) for x in th), int(t00))
with open(OUT, 'w') as f:
    if FACET < 0:
        f.write('P7ONE 1\nCONF %s\nCELL %d\nW %s\nSCALE %d\nT %s\nSYM 1\n' % (a[1], CELL, WS, SC, ' '.join(str(int(x)) for x in Tint.flatten())))
    else:
        ax, sg = FACET // 2, (-1 if FACET % 2 == 0 else 1)
        v0 = np.zeros(4); v0[ax] = sg; out = []
        z0 = np.r_[[0.05]*4, [0.1]*4, 0.1, [0.05]*4, [0.1]*4, 0.1, 0.0]
        patch(v0, 1.0, ax, z0, out, 0)
        f.write('FACET %d %d\n' % (ax, sg)); f.write('\n'.join(out) + '\n')
print('powlean facet', FACET, 'nodes', nnode, 'leaves', nleaf, 'fails', fails, 'worst', worst, 'rules', NRULE)
