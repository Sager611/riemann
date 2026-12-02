"""boxlib: polytope (lambda-box) power-cell machinery for ExPowDR (agent dr5).  Floating point; NOT trusted (certificates are
checked separately).  Variables y = (s_0..s_9, r); s_k = 1 - |p_a - p_b|^2 for PR[k] = (a, b).
Cell i is relabelled to index 0 (perm [i, others...]); a-coordinates a_j = (|x - p_{j+1}|^2 - |x - p_0|^2)/2 (relabelled frame).
Dual bound (LEAN_CERT S6): G = w'Ew/(4T') + <w,eps>/2 - <nu,c> + T', w = x + nu - 2 th, T' = sum th + t00; affine in y for fixed x, m.
RHS lower bound l(y) <= <d0,x>_E(y)/|d0|_E(y) (tangent of n^-1/2 + McCormick), affine in y."""
import numpy as np
from scipy.optimize import linprog, minimize
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
def Emat(s):
    q = 1 - np.asarray(s, float); Q = np.zeros((5, 5))
    for k, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k]
    E = np.zeros((4, 4))
    for j in range(4):
        for l in range(4): E[j, l] = Q[0, j+1] if j == l else (Q[0, j+1] + Q[0, l+1] - Q[j+1, l+1]) / 2
    return E
E0 = Emat(np.zeros(10)); EK = np.array([Emat(np.eye(10)[k]) - E0 for k in range(10)])
def perm_of(i): return [i] + [a for a in range(5) if a != i]
def sigma(i):
    """sigma[k'] = original pair index of relabelled pair k'"""
    p = perm_of(i); return [kk(p[a], p[b]) for a, b in PR]
class Frame:
    """Affine data of cell i in the relabelled frame, as functions of the ORIGINAL y (11-vector).  W(y) = W0 + Wm @ y (5 weights)."""
    def __init__(s, i, W0, Wm):
        sg = sigma(i); p = perm_of(i)
        s.Ey = np.zeros((11, 4, 4))           # dE/dy
        for kp in range(10): s.Ey[sg[kp]] += EK[kp]
        s.E0 = E0.copy(); s.e0 = np.diag(E0).copy(); s.ey = np.array([np.diag(M) for M in s.Ey])   # (11,4)
        W0 = np.asarray(W0, float); Wm = np.asarray(Wm, float)
        s.c0 = np.array([(W0[p[j+1]] - W0[p[0]]) / 2 for j in range(4)])
        s.cy = np.array([(Wm[p[j+1]] - Wm[p[0]]) / 2 for j in range(4)]).T   # (11,4)
    def at(s, y):
        y = np.asarray(y, float)
        E = s.E0 + np.tensordot(y, s.Ey, 1); return E, np.diag(E).copy(), s.c0 + y @ s.cy
def G_aff(F, x, m):
    """affine coefficients (g0, g) of G(y) for direction x and multipliers m = (nu4, th4, t00)."""
    nu, th, t00 = m[:4], m[4:8], m[8]; w = x + nu - 2*th; Tp = th.sum() + t00
    g0 = w @ F.E0 @ w / (4*Tp) + w @ F.e0 / 2 - nu @ F.c0 + Tp
    g = np.einsum('i,kij,j->k', w, F.Ey, w) / (4*Tp) + F.ey @ w / 2 - F.cy @ nu
    return g0, g
def G_B_aff(F, x):
    """rule B: G = sum_j max(x_j c_j, x_j/2) = sum_{x_j>=0} x_j/2 + sum_{x_j<0} x_j c_j (valid when c_j <= 1/2 on P)."""
    g0 = 0.0; g = np.zeros(11)
    for j in range(4):
        if x[j] >= 0: g0 += x[j] / 2
        else: g0 += x[j] * F.c0[j]; g += x[j] * F.cy[:, j]
    return g0, g
def rhs_aff(F, x, d0, ylo, yhi, n0=None):
    """affine l(y) <= m(y)/sqrt(n(y)), m = d0'E x, n = d0'E d0, over the box ylo <= y <= yhi.  Returns (l0, l, ok)."""
    m0 = d0 @ F.E0 @ x; mk = np.einsum('i,kij,j->k', d0, F.Ey, x)
    n0_ = d0 @ F.E0 @ d0; nk = np.einsum('i,kij,j->k', d0, F.Ey, d0)
    def rng(c0, ck):
        lo = c0 + np.sum(np.minimum(ck*ylo, ck*yhi)); hi = c0 + np.sum(np.maximum(ck*ylo, ck*yhi)); return lo, hi
    mlo, mhi = rng(m0, mk); nlo, nhi = rng(n0_, nk)
    if mlo <= 0 or nlo <= 0: return None
    nr = n0 if n0 is not None else (nlo + nhi) / 2
    p0 = nr ** -0.5; p1 = -0.5 * nr ** -1.5
    tlo = nlo - nr
    # m t <= mhi t + m tlo - mhi tlo,  t = n - nr
    U0 = mhi * (n0_ - nr) + m0 * tlo - mhi * tlo; Uk = mhi * nk + mk * tlo
    l0 = p0 * m0 + p1 * U0; l = p0 * mk + p1 * Uk
    return l0, l
class Poly:
    def __init__(s, A, b, bounds):
        s.A = np.asarray(A, float); s.b = np.asarray(b, float); s.bounds = bounds
        s.ylo = np.array([lo for lo, hi in bounds], float); s.yhi = np.array([hi for lo, hi in bounds], float)
    def tighten(s):
        lo = s.ylo.copy(); hi = s.yhi.copy()
        for k in range(11):
            for sg in (1, -1):
                c = np.zeros(11); c[k] = sg
                res = linprog(c, A_ub=s.A, b_ub=s.b, bounds=s.bounds, method='highs')
                if res.status != 0: return False
                if sg == 1: lo[k] = max(lo[k], res.fun)
                else: hi[k] = min(hi[k], -res.fun)
        s.ylo, s.yhi = lo, hi; return True
    def lpmax(s, g0, g):
        res = linprog(-g, A_ub=s.A, b_ub=s.b, bounds=s.bounds, method='highs')
        if res.status != 0: return None, None
        return g0 - res.fun, res.x
def mult_grad(F, Es, x, m):
    """G and dG/dm (9) at configurations Es = list of (E, eps, c)."""
    nu, th, t00 = m[:4], m[4:8], m[8]; w = x + nu - 2*th; Th = th.sum(); Tp = Th + t00
    out = []; J = []
    for E, eps, c in Es:
        Ew = E @ w; quad = Ew @ w; we = w @ eps
        out.append(quad/(4*Tp) + we/2 - nu @ c + Tp)
        gw = eps/2 + Ew/(2*Tp); dQ = quad/(4*Tp*Tp)
        J.append(np.r_[gw - c, -2*gw + 1 - dQ, 1 - dQ])
    return np.array(out), np.array(J)
ZINIT = np.r_[[0.05]*4, [0.1]*4, 0.1]
def minimax(F, Ys, x, lvals, z0=None):
    """min over shared (m+, m-) of max_i [G+(y_i; x) + G-(y_i; -x) - l_i].  Returns (value, m+, m-)."""
    Es = [F.at(y) for y in Ys]; nv = len(Es); lv = np.asarray(lvals)
    def Fz(z):
        gp, Jp = mult_grad(F, Es, x, z[:9]); gm, Jm = mult_grad(F, Es, -x, z[9:18])
        return gp + gm - lv, np.c_[Jp, Jm]
    cache = {}
    def FF(z):
        k = z.tobytes()
        if k not in cache: cache.clear(); cache[k] = Fz(z)
        return cache[k]
    A2 = np.zeros((2, 19)); A2[0, 4:9] = 1; A2[1, 13:18] = 1
    cons = [{'type': 'ineq', 'fun': lambda z: z[18] - FF(z)[0], 'jac': lambda z: np.c_[-FF(z)[1], np.ones(nv)]},
            {'type': 'ineq', 'fun': lambda z: A2 @ z - 1e-7, 'jac': lambda z: A2}]
    BND = [(0, None)] * 18 + [(None, None)]
    starts = ([z0] if z0 is not None else []) + [np.r_[ZINIT, ZINIT, 0.0]]
    best = None
    for st in starts:
        s0 = np.array(st, float).copy(); s0[18] = Fz(s0)[0].max()
        res = minimize(lambda z: z[18], s0, jac=lambda z: np.eye(19)[18], method='SLSQP', bounds=BND, constraints=cons,
                       options={'maxiter': 300, 'ftol': 1e-12})
        z = np.maximum(res.x, 0)
        if z[4:9].sum() <= 0: z[8] = 1e-7
        if z[13:18].sum() <= 0: z[17] = 1e-7
        z[18] = Fz(z)[0].max()
        if best is None or z[18] < best[18]: best = z
        if best[18] < -1e-4: break
    return best
def corner_check(F, P, x, d0, Ys, z0=None, maxit=8, tol=1e-6):
    """Kelley loop: shared multipliers for direction x over polytope P.  Returns (val, z, Ys).  val < 0 = certified (float)."""
    rh = rhs_aff(F, x, d0, P.ylo, P.yhi)
    if rh is None: return np.inf, None, Ys
    l0, l = rh
    Ys = list(Ys); z = z0
    for it in range(maxit):
        lv = [l0 + l @ y for y in Ys]
        z = minimax(F, Ys, x, lv, z)
        gp0, gp = G_aff(F, x, z[:9]); gm0, gm = G_aff(F, -x, z[9:18])
        val, ystar = P.lpmax(gp0 + gm0 - l0, gp + gm - l)
        if val is None: return np.inf, z, Ys
        if val < 0: return val, z, Ys
        if val <= z[18] + tol: return val, z, Ys
        Ys.append(ystar)
    return val, z, Ys


def Gmat(y):
    s = y[:10]; r = y[10]; G = np.full((5, 5), r)
    for k, (a, b) in enumerate(PR): G[a, b] = G[b, a] = r - (1 - s[k]) / 2
    return G
def psd_cut(v):
    """valid cut v'G(y)v >= 0  as  row . y <= rhs  (row, rhs)."""
    row = np.zeros(11)
    for k, (a, b) in enumerate(PR): row[k] = -v[a] * v[b]
    row[10] = -np.sum(v) ** 2
    rhs = -sum(v[a] * v[b] for a, b in PR)
    return row, rhs
def lpmax_psd(P, g0, g, maxcuts=60, tol=1e-10):
    """LP max over P with lazily added PSD cuts (cuts are appended to P permanently)."""
    for it in range(maxcuts):
        val, y = P.lpmax(g0, g)
        if val is None: return None, None
        w, V = np.linalg.eigh(Gmat(y))
        if w[0] >= -tol: return val, y
        row, rhs = psd_cut(V[:, 0]); P.A = np.vstack([P.A, row]); P.b = np.r_[P.b, rhs]
    return val, y
def corner_check2(F, P, x, d0, Ys, z0=None, maxit=8, tol=1e-6):
    rh = rhs_aff(F, x, d0, P.ylo, P.yhi)
    if rh is None: return np.inf, None, Ys
    l0, l = rh
    Ys = list(Ys); z = z0; val = np.inf
    for it in range(maxit):
        lv = [l0 + l @ y for y in Ys]
        z = minimax(F, Ys, x, lv, z)
        gp0, gp = G_aff(F, x, z[:9]); gm0, gm = G_aff(F, -x, z[9:18])
        val, ystar = lpmax_psd(P, gp0 + gm0 - l0, gp + gm - l)
        if val is None: return np.inf, z, Ys
        if val < 0: return val, z, Ys
        if val <= z[18] + tol: return val, z, Ys
        Ys.append(ystar)
    return val, z, Ys
def tighten_psd(P, rounds=3):
    """bounding box of P with PSD cuts."""
    lo = P.ylo.copy(); hi = P.yhi.copy()
    for rd in range(rounds):
        for k in range(11):
            for sg in (1, -1):
                c = np.zeros(11); c[k] = sg
                val, y = lpmax_psd(P, 0.0, -c)
                if val is None: return False
                if sg == 1: lo[k] = max(lo[k], -val)
                else: hi[k] = min(hi[k], val)
    P.ylo, P.yhi = lo, hi
    P.bounds = [(lo[k], hi[k]) for k in range(11)]
    return True

