"""slicetree: LP-method direction tree for one (polytope Q, cell) (agent dr5; float generator, NOT trusted).
Q: dict with A (rows over y = (s, r), 11 cols), b, bounds (11), psd (list of PSD cut vectors v, rows recomputed), rule (W0, Wm 5x11).
Leaf rule: per-corner multipliers m_c = (nu4, th4, t00, tc) for +x and -x (rule M of LEAN_CERT, extended with the circumball tc);
claim per (leaf, corner): max over Q of [G+(x_c) + G-(-x_c) - l(y)] < 0, l = affine lower bound of <d0,x_c>_E/|d0|_E over the
bounding box of Q.  Usage: (library) build_tree(Q, cell, ...)."""
import sys, time, numpy as np
from scipy.optimize import linprog, minimize
sys.path.insert(0, 'Borsuk/agents/dr5')
from boxlib import PR, kk, Emat, E0, EK, perm_of, sigma
SC = 24
class QPoly:
    def __init__(s, A, b, bounds, psd=None):
        s.A = np.asarray(A, float); s.b = np.asarray(b, float); s.bounds = list(bounds); s.psd = list(psd or [])
        s.ylo = np.array([l for l, h in bounds], float); s.yhi = np.array([h for l, h in bounds], float)
    def psd_rows(s):
        """PSD cut rows of the whole pool (cached incrementally)."""
        n = len(s.psd)
        if not hasattr(s, '_pr') or s._pr[0] > n: s._pr = [0, np.zeros((0, 11)), np.zeros(0)]
        k, R, rb = s._pr
        if k < n:
            V = np.array(s.psd[k:]); ia = np.array([a for a, b in PR]); ib = np.array([b for a, b in PR])
            Rn = np.zeros((len(V), 11)); Rn[:, :10] = -V[:, ia] * V[:, ib]; Rn[:, 10] = -V.sum(1) ** 2
            R = np.vstack([R, Rn]); rb = np.r_[rb, -(V[:, ia] * V[:, ib]).sum(1)]; s._pr = [n, R, rb]
        return s._pr[1], s._pr[2]
    def rows(s):
        R, rb = s.psd_rows(); return np.vstack([s.A, R]), np.r_[s.b, rb]
    WIN = 400
    def lpmax(s, g0, g, maxcuts=50, extra=None, record=False):
        """max g0 + g.y over the facet rows, the extra rows and the PSD cut pool.  Cut management (float generator only; the checker
        uses the whole pool): LPs use the cuts binding or added within the last WIN solves, pool cuts violated by the LP optimum are
        added before a new eigenvector cut is generated."""
        if not hasattr(s, '_lu'): s._lu = []; s._it = 0
        while len(s._lu) < len(s.psd): s._lu.append(s._it)
        A0 = s.A if extra is None else np.vstack([s.A, extra[0]]); b0 = s.b if extra is None else np.r_[s.b, extra[1]]
        newc = 0; res = None
        for it in range(maxcuts * 4):
            s._it += 1; R, rb = s.psd_rows(); lu = np.array(s._lu)
            act = np.flatnonzero(s._it - lu <= s.WIN)
            res = linprog(-g, A_ub=np.vstack([A0, R[act]]), b_ub=np.r_[b0, rb[act]], bounds=s.bounds, method='highs')
            if res.status != 0: return None, None
            y = res.x; viol = R @ y - rb
            if len(act): bind = act[viol[act] > -1e-9]; lu[bind] = s._it
            out = np.flatnonzero(viol > 1e-9)
            out = out[s._it - lu[out] > s.WIN] if len(out) else out
            if len(out):
                top = out[np.argsort(-viol[out])[:20]]; lu[top] = s._it; s._lu = lu.tolist(); continue
            s._lu = lu.tolist()
            G = np.full((5, 5), y[10])
            for k, (a_, b_) in enumerate(PR): G[a_, b_] = G[b_, a_] = y[10] - (1 - y[k]) / 2
            w, V = np.linalg.eigh(G)
            if w[0] >= -1e-10 or newc >= maxcuts:
                if record:
                    if not hasattr(s, 'keep'): s.keep = set()
                    s.keep.update(act[viol[act] > -1e-7].tolist())
                return g0 - res.fun, y
            s.psd.append(np.round(V[:, 0] * 2**20) / 2**20); s._lu.append(s._it); newc += 1
        return g0 - res.fun, y
    def kept_psd(s):
        """cuts the checker needs: those present when the y-box was computed (tighten) and those binding in a recorded LP."""
        keep = set(range(getattr(s, 'n_tight', len(s.psd)))) | getattr(s, 'keep', set())
        return [s.psd[i] for i in sorted(keep)]
    def tighten(s):
        """float LP bounds widened by 1e-9 and rounded outward to 2^-30 (dyadic claims, verified by the checker)."""
        for k in range(11):
            for sg in (1, -1):
                g = np.zeros(11); g[k] = sg; val, _ = s.lpmax(0.0, g)
                if val is None: return False
                if sg == 1: s.yhi[k] = min(s.yhi[k], np.ceil((val + 1e-9) * 2**30) / 2**30)
                else: s.ylo[k] = max(s.ylo[k], np.floor((-val - 1e-9) * 2**30) / 2**30)
        s.n_tight = len(s.psd)
        return True
class Frame:
    def __init__(s, i, W0, Wm, circ):
        sg = sigma(i); p = perm_of(i); s.circ = circ
        s.Ey = np.zeros((11, 4, 4))
        for kp in range(10): s.Ey[sg[kp]] += EK[kp]
        s.E0 = E0.copy(); s.e0 = np.diag(E0).copy(); s.ey = np.array([np.diag(M) for M in s.Ey])
        W0 = np.asarray(W0, float); Wm = np.asarray(Wm, float)
        s.c0 = np.array([(W0[p[j+1]] - W0[p[0]]) / 2 for j in range(4)])
        s.cy = np.array([(Wm[p[j+1]] - Wm[p[0]]) / 2 for j in range(4)]).T
        s.ry = np.zeros(11); s.ry[10] = 1.0
    def at(s, y):
        E = s.E0 + np.tensordot(y, s.Ey, 1); return E, np.diag(E).copy(), s.c0 + y @ s.cy, y[10]
NM = 10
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
        gw = eps/2 + (2*Ew - 2*tc*eps)/(4*Tp); dT = -quad/(4*Tp*Tp)
        J.append(np.r_[gw - c, -2*gw + 1 + dT, 1 + dT, (-2*we + 8*tc*r)/(4*Tp) + dT])
    return np.array(out), np.array(J)
ZI = np.r_[[0.05]*4, [0.1]*4, 0.1, 0.0]
def minimax(F, Ys, x, lv, z0=None):
    Es = [F.at(y) for y in Ys]; nv = len(Es); lv = np.asarray(lv)
    def Fz(z):
        gp, Jp = mult_val_grad(F, Es, x, z[:NM]); gm, Jm = mult_val_grad(F, Es, -x, z[NM:2*NM])
        return gp + gm - lv, np.c_[Jp, Jm]
    cache = {}
    def FF(z):
        k = z.tobytes()
        if k not in cache: cache.clear(); cache[k] = Fz(z)
        return cache[k]
    nz = 2*NM + 1; A2 = np.zeros((2, nz)); A2[0, 4:NM] = 1; A2[1, NM+4:2*NM] = 1
    cons = [{'type': 'ineq', 'fun': lambda z: z[-1] - FF(z)[0], 'jac': lambda z: np.c_[-FF(z)[1], np.ones(nv)]},
            {'type': 'ineq', 'fun': lambda z: A2 @ z - 1e-7, 'jac': lambda z: A2}]
    BND = [(0, None)] * (2*NM) + [(None, None)]
    if not F.circ: BND[9] = (0, 0); BND[19] = (0, 0)
    best = None
    for st in ([z0] if z0 is not None else []) + [np.r_[ZI, ZI, 0.0]]:
        s0 = np.array(st, float).copy(); s0[-1] = Fz(s0)[0].max()
        res = minimize(lambda z: z[-1], s0, jac=lambda z: np.eye(nz)[-1], method='SLSQP', bounds=BND, constraints=cons, options={'maxiter': 200, 'ftol': 1e-12})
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
    def rng(c0, ck): return c0 + np.sum(np.minimum(ck*ylo, ck*yhi)), c0 + np.sum(np.maximum(ck*ylo, ck*yhi))
    mlo, mhi = rng(m0, mk); nlo, nhi = rng(n0_, nk)
    if mlo <= 0 or nlo <= 0: return None
    nr = (nlo + nhi) / 2; p0 = nr ** -0.5; p1 = -0.5 * nr ** -1.5; tlo = nlo - nr
    U0 = mhi * (n0_ - nr) + m0 * tlo - mhi * tlo; Uk = mhi * nk + mk * tlo
    return p0 * m0 + p1 * U0, p0 * mk + p1 * Uk
NPIECE = 6
def pieces(F, x, d0, Q):
    """split the range of n(y) = d0'E(y)d0 over Q's box into NPIECE pieces [rho_i^2, rho_{i+1}^2] (rho dyadic); per piece the affine
    l(y) = rho_i + (n(y) - rho_i^2)/(rho_i + rho_{i+1}) + delta(y)*nr^-1/2 - c  <=  m/sqrt(n) = sqrt(n) + delta/sqrt(n),
    delta = d0'E(x - d0) = m - n (secant of the concave sqrt on the piece; |delta| <= dmax on the box, c = dmax*max|n^-1/2 - nr^-1/2|).
    Returns list of (a, b, l0, l, n0, nk) with piece constraint a <= n0 + nk.y <= b."""
    m0 = d0 @ F.E0 @ x; mk = np.einsum('i,kij,j->k', d0, F.Ey, x)
    n0_ = d0 @ F.E0 @ d0; nk = np.einsum('i,kij,j->k', d0, F.Ey, d0)
    def rng(c0, ck): return c0 + np.sum(np.minimum(ck*Q.ylo, ck*Q.yhi)), c0 + np.sum(np.maximum(ck*Q.ylo, ck*Q.yhi))
    nlo, nhi = rng(n0_, nk); dlo, dhi = rng(m0 - n0_, mk - nk)
    if nlo <= 0: return None
    dmax = max(abs(dlo), abs(dhi)); out = []
    r0 = np.floor(np.sqrt(nlo) * 2**20) / 2**20; r1 = np.ceil(np.sqrt(nhi) * 2**20) / 2**20
    rs = np.round(np.linspace(r0, r1, NPIECE + 1) * 2**20) / 2**20; rs[0] = r0; rs[-1] = r1
    for i in range(NPIECE):
        ra, rb = rs[i], rs[i + 1]; a_, b_ = ra * ra, rb * rb; inr = 2 / (ra + rb)
        c = dmax * max(abs(1 / ra - inr), abs(1 / rb - inr))
        l0 = ra + (n0_ - a_) / (ra + rb) + (m0 - n0_) * inr - c; l = nk / (ra + rb) + (mk - nk) * inr
        out.append((a_, b_, l0, l, n0_, nk))
    return out
def lp_value(F, Q, x, d0, z, record=False):
    """max over pieces of max_y in Q, piece of [G+ + G- - l]."""
    P = pieces(F, x, d0, Q)
    if P is None: return np.inf, None
    gp0, gp = G_aff(F, x, z[:NM]); gm0, gm = G_aff(F, -x, z[NM:2*NM]); best = (-np.inf, None)
    for (a_, b_, l0, l, n0_, nk) in P:
        val, y = Q.lpmax(gp0 + gm0 - l0, gp + gm - l, extra=(np.vstack([nk, -nk]), np.r_[b_ - n0_, -(a_ - n0_)]), record=record)
        if val is not None and val > best[0]: best = (val, y)
    return best
def check_mult(F, Q, x, d0, z):
    return lp_value(F, Q, x, d0, z, record=True)
def rhs_exact(F, x, d0, y):
    E = F.at(y)[0]; return (d0 @ E @ x) / np.sqrt(d0 @ E @ d0)
def kelley(F, Q, x, d0, Ys, z0=None, maxit=10):
    z = z0; val = np.inf
    for it in range(maxit):
        z = minimax(F, Ys, x, [rhs_exact(F, x, d0, y) for y in Ys], z)
        val, ys = lp_value(F, Q, x, d0, z)
        if ys is None: return np.inf, z, Ys
        if val < 0 or val <= z[-1] + 1e-6: return val, z, Ys
        Ys = Ys + [ys]
    return val, z, Ys
def rnd(z):
    """round multipliers to dyadics (>= 0); keep T' > 0."""
    q = np.maximum(np.round(np.asarray(z[:2*NM]) * 2**SC), 0) / 2**SC
    if q[4:NM].sum() <= 0: q[8] = 2.0**-SC
    if q[NM+4:2*NM].sum() <= 0: q[NM+8] = 2.0**-SC
    return np.r_[q, z[-1]]
class Tree:
    def __init__(s, Q, cell, W0, Wm, circ, yref, minh=2.0**-9, maxleaves=50000):
        s.Q = Q; s.F = Frame(cell, W0, Wm, circ); s.cell = cell
        E, _, _, _ = s.F.at(yref); Tf = np.linalg.inv(np.linalg.cholesky(E)).T
        s.Tint = np.round(Tf * 2**SC).astype(np.int64); s.T = s.Tint / 2.0**SC
        s.Ys = [np.asarray(yref, float)]; s.minh = minh; s.out = []; s.nleaf = 0; s.nfail = 0; s.worst = -np.inf; s.maxleaves = maxleaves
        s.cache = {}
    def corner_ok(s, x, d0, zhint):
        """returns rounded multipliers z with certified-in-float value < 0, else None."""
        key = tuple(np.round(x, 12))
        cand = [s.cache[key]] if key in s.cache else []
        if zhint is not None: cand.append(zhint)
        for z in cand:
            zr = rnd(z); val, _ = check_mult(s.F, s.Q, x, d0, zr)
            if val is not None and val < -1e-9: return zr, val
        val, z, Ys = kelley(s.F, s.Q, x, d0, s.Ys, zhint)
        if len(Ys) > len(s.Ys): s.Ys = Ys[-12:] if len(Ys) > 12 else Ys
        if z is None: return None, val
        zr = rnd(z); v2, _ = check_mult(s.F, s.Q, x, d0, zr)
        if v2 is not None and v2 < -1e-9: s.cache[key] = z; return zr, v2
        return None, v2
    def patch(s, v0, h, ax, zh):
        fr = [i for i in range(4) if i != ax]; d0 = s.T @ v0
        C = np.array([[v0[i] + (h if (c >> fr.index(i)) & 1 else -h) if i in fr else v0[i] for i in range(4)] for c in range(8)])
        X = C @ s.T.T; zs = []; ok = True; vals = []
        if s.nleaf < s.maxleaves:
            for c in range(8):
                z, v = s.corner_ok(X[c], d0, zh)
                if z is None: ok = False; break
                zs.append(z); vals.append(v)
        else: ok = False
        if ok:
            s.nleaf += 1; s.worst = max(s.worst, max(vals)); s.out.append(('L', zs))
            if s.nleaf % 50 == 0: print('  leaves', s.nleaf, 'fails', s.nfail, 'worst %.5f' % s.worst, 'h', h, file=sys.stderr, flush=True)
            return
        if h / 2 < s.minh or s.nleaf >= s.maxleaves:
            s.nfail += 1; s.nleaf += 1; s.out.append(('F',)); return
        s.out.append(('N',))
        zc = zh
        for c in range(8):
            v = v0.copy()
            for q in range(3): v[fr[q]] += h/2 if (c >> q) & 1 else -h/2
            s.patch(v, h/2, ax, zc)
    def run(s, facets=(0, 2, 4, 6)):
        t0 = time.time()
        for f in facets:
            ax, sg = f // 2, (-1 if f % 2 == 0 else 1); v0 = np.zeros(4); v0[ax] = sg
            s.out.append(('FACET', ax, sg)); s.patch(v0, 1.0, ax, None)
        return {'cell': s.cell, 'leaves': s.nleaf, 'fails': s.nfail, 'worst': s.worst, 't': time.time() - t0, 'nY': len(s.Ys), 'npsd': len(s.Q.psd)}








