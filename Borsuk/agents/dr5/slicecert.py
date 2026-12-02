"""slicecert: LP-method machinery over a Slice relaxation (agent dr5; float, NOT trusted).  y = LP vector (36): s(10) r lam(5) z(20).
Rule: W(y) = W0 + Wm @ y (5 weights, affine in s, r, lam).  Cell i relabelled to 0.  G affine in y for fixed direction/multipliers.
Optional circumball (CIRC): constraint gamma'E gamma - <gamma, eps> <= 0 with multiplier tc; G adds [-2 tc <w,eps> + 4 tc^2 r]/(4T')
(exact for real configurations since eps'E^-1 eps = 4r)."""
import numpy as np
from scipy.optimize import linprog, minimize
import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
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
    p = perm_of(i); return [kk(p[a], p[b]) for a, b in PR]
class Frame:
    def __init__(s, i, W0, Wm, circ=False):
        sg = sigma(i); p = perm_of(i); s.circ = circ
        s.Ey = np.zeros((NV, 4, 4))
        for kp in range(10): s.Ey[sg[kp]] += EK[kp]
        s.E0 = E0.copy(); s.e0 = np.diag(E0).copy(); s.ey = np.array([np.diag(M) for M in s.Ey])
        W0 = np.asarray(W0, float); Wm = np.asarray(Wm, float)
        s.c0 = np.array([(W0[p[j+1]] - W0[p[0]]) / 2 for j in range(4)])
        s.cy = np.array([(Wm[p[j+1]] - Wm[p[0]]) / 2 for j in range(4)]).T
        s.ry = np.zeros(NV); s.ry[10] = 1.0
    def at(s, y):
        E = s.E0 + np.tensordot(y, s.Ey, 1); return E, np.diag(E).copy(), s.c0 + y @ s.cy, y[10]
NM = 10   # multipliers per side: nu(4) th(4) t00 tc
def G_aff(F, x, m):
    nu, th, t00, tc = m[:4], m[4:8], m[8], (m[9] if F.circ else 0.0)
    w = x + nu - 2*th; Tp = th.sum() + t00 + tc
    g0 = (w @ F.E0 @ w - 2*tc*(w @ F.e0)) / (4*Tp) + w @ F.e0 / 2 - nu @ F.c0 + th.sum() + t00
    g = (np.einsum('i,kij,j->k', w, F.Ey, w) - 2*tc*(F.ey @ w) + 4*tc*tc*F.ry) / (4*Tp) + F.ey @ w / 2 - F.cy @ nu
    return g0, g
def mult_val_grad(F, Es, x, m):
    nu, th, t00, tc = m[:4], m[4:8], m[8], (m[9] if F.circ else 0.0)
    w = x + nu - 2*th; Th = th.sum(); Tp = Th + t00 + tc; out = []; J = []
    for E, eps, c, r in Es:
        Ew = E @ w; we = w @ eps; quad = Ew @ w - 2*tc*we + 4*tc*tc*r
        out.append(quad/(4*Tp) + we/2 - nu @ c + Th + t00)
        dq_dw = 2*Ew - 2*tc*eps; gw = eps/2 + dq_dw/(4*Tp); dT = -quad/(4*Tp*Tp)
        gtc = (-2*we + 8*tc*r)/(4*Tp) + dT
        J.append(np.r_[gw - c, -2*gw + 1 + dT, 1 + dT, gtc])
    return np.array(out), np.array(J)
ZINIT1 = np.r_[[0.05]*4, [0.1]*4, 0.1, 0.0]
def minimax(F, Ys, x, lvals, z0=None):
    Es = [F.at(y) for y in Ys]; nv = len(Es); lv = np.asarray(lvals)
    def Fz(z):
        gp, Jp = mult_val_grad(F, Es, x, z[:NM]); gm, Jm = mult_val_grad(F, Es, -x, z[NM:2*NM])
        return gp + gm - lv, np.c_[Jp, Jm]
    cache = {}
    def FF(z):
        k = z.tobytes()
        if k not in cache: cache.clear(); cache[k] = Fz(z)
        return cache[k]
    nz = 2*NM + 1
    A2 = np.zeros((2, nz)); A2[0, 4:NM] = 1; A2[1, NM+4:2*NM] = 1
    cons = [{'type': 'ineq', 'fun': lambda z: z[-1] - FF(z)[0], 'jac': lambda z: np.c_[-FF(z)[1], np.ones(nv)]},
            {'type': 'ineq', 'fun': lambda z: A2 @ z - 1e-7, 'jac': lambda z: A2}]
    BND = [(0, None)] * (2*NM) + [(None, None)]
    if not F.circ: BND[9] = (0, 0); BND[19] = (0, 0)
    starts = ([z0] if z0 is not None else []) + [np.r_[ZINIT1, ZINIT1, 0.0]]
    best = None
    for st in starts:
        s0 = np.array(st, float).copy(); s0[-1] = Fz(s0)[0].max()
        res = minimize(lambda z: z[-1], s0, jac=lambda z: np.eye(nz)[-1], method='SLSQP', bounds=BND, constraints=cons,
                       options={'maxiter': 300, 'ftol': 1e-12})
        z = np.maximum(res.x, 0)
        if z[4:NM].sum() <= 0: z[8] = 1e-7
        if z[NM+4:2*NM].sum() <= 0: z[NM+8] = 1e-7
        z[-1] = Fz(z)[0].max()
        if best is None or z[-1] < best[-1]: best = z
        if best[-1] < -1e-4: break
    return best
def rhs_aff(F, x, d0, ylo, yhi):
    m0 = d0 @ F.E0 @ x; mk = np.einsum('i,kij,j->k', d0, F.Ey, x)
    n0_ = d0 @ F.E0 @ d0; nk = np.einsum('i,kij,j->k', d0, F.Ey, d0)
    def rng(c0, ck):
        return c0 + np.sum(np.minimum(ck*ylo, ck*yhi)), c0 + np.sum(np.maximum(ck*ylo, ck*yhi))
    mlo, mhi = rng(m0, mk); nlo, nhi = rng(n0_, nk)
    if mlo <= 0 or nlo <= 0: return None
    nr = (nlo + nhi) / 2; p0 = nr ** -0.5; p1 = -0.5 * nr ** -1.5; tlo = nlo - nr
    U0 = mhi * (n0_ - nr) + m0 * tlo - mhi * tlo; Uk = mhi * nk + mk * tlo
    return p0 * m0 + p1 * U0, p0 * mk + p1 * Uk
class SliceLP:
    def __init__(s, S):
        s.S = S; s.ylo = np.r_[S.lo[:16], np.full(20, -np.inf)]; s.yhi = np.r_[S.hi[:16], np.full(20, np.inf)]
        # z bounds from products
        for a in range(5):
            for b in range(5):
                if b == a: continue
                k = kk(a, b); Z = zi(a, b)
                pr_ = [S.lo[k]*S.lo[11+b], S.lo[k]*S.hi[11+b], S.hi[k]*S.lo[11+b], S.hi[k]*S.hi[11+b]]
                s.ylo[Z] = min(pr_); s.yhi[Z] = max(pr_)
    def lpmax(s, g0, g):
        val, v = s.S.lpmax(g)
        if val is None: return None, None
        return g0 + val, v
def corner_check(F, LP, x, d0, Ys, z0=None, maxit=8, tol=1e-6):
    rh = rhs_aff(F, x, d0, LP.ylo, LP.yhi)
    if rh is None: return np.inf, None, Ys
    l0, l = rh; Ys = list(Ys); z = z0; val = np.inf
    for it in range(maxit):
        lv = [l0 + l @ y for y in Ys]
        z = minimax(F, Ys, x, lv, z)
        gp0, gp = G_aff(F, x, z[:NM]); gm0, gm = G_aff(F, -x, z[NM:2*NM])
        val, ystar = LP.lpmax(gp0 + gm0 - l0, gp + gm - l)
        if val is None: return np.inf, z, Ys
        if val < 0 or val <= z[-1] + tol: return val, z, Ys
        Ys.append(ystar)
    return val, z, Ys

