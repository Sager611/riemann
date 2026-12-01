"""p7c: parametric dual certifier for P7 (search phase, float64).  p7cert agent.

Cell body of contact p_1 (label 0) for 5 points with squared distances q = 1 - s (s in R^10, pairs PAIRS):
  K'(q) = {x : |x - p_1| <= |x - p_j| <= 1, j = 2..5}   (circumcentre ball dropped: superset).
a-coordinates a_j = <x, p_1 - p_j>;  E = Gram(p_j - p_1) is AFFINE in s;  |x - y|^2 = (a - b)' E^{-1} (a - b).
Support function in a-direction c, any nu >= 0, theta >= 0 (Theta = sum theta > 0), w = c + nu - 2 theta:
  h_q(c) <= G = w'E(q)w/(4 Theta) + <w, eps(q)>/2 + Theta      (eps = diag E)   -- affine in s.
diam K'(q) < 1  <=>  h(c) + h(-c) < ||c||_E for all c != 0.  Directions c = T v, v on the cube surface.
"""
import numpy as np, itertools, math

PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
E0 = 0.5 * (np.eye(4) + np.ones((4, 4)))
EK = np.zeros((10, 4, 4))            # dE/ds_k
for k, (i, j) in enumerate(PAIRS):
    if i == 0:
        a = j - 1; EK[k, a, a] -= 1.0
        for b in range(4):
            if b != a: EK[k, a, b] -= 0.5; EK[k, b, a] -= 0.5
    else:
        a, b = i - 1, j - 1; EK[k, a, b] += 0.5; EK[k, b, a] += 0.5
EPSK = np.array([np.diag(EK[k]) for k in range(10)])   # d eps / ds_k

def E_of_s(s):
    return E0 + np.tensordot(s, EK, axes=1)

def cell_data_s(s):
    E = E_of_s(s); M = np.linalg.inv(E); eps = np.diag(E).copy(); lam = M @ eps / 2; r = lam @ eps / 2
    return E, M, eps, lam, r

def circ_r(s):
    """circumradius^2 of the configuration (float)"""
    return cell_data_s(s)[4]

# ---------------------------------------------------------------- support solver (log barrier, Newton)
def support(M, lam, r, c, tfinal=1e10):
    """max <c, a> over K' = {a >= 0, a'Ma - 2<lam - e_j, a> <= 1 - r}.  Returns a, nu, theta, primal value."""
    a = np.full(4, 1e-3)
    I4 = np.eye(4)
    def slacks(a):
        q = a @ M @ a - 2 * (lam @ a) + 2 * a
        return (1 - r) - q
    t = 1.0
    while True:
        for it in range(100):
            s = slacks(a)
            gs = -2 * (M @ a)[None, :] + 2 * (lam[None, :] - I4)      # grad of slack_j (rows)
            g = -t * c - 1 / a - (gs / s[:, None]).sum(0)
            H = np.diag(1 / a ** 2) + (gs[:, :, None] * gs[:, None, :] / (s ** 2)[:, None, None]).sum(0) + 2 * M * (1 / s).sum()
            try:
                dx = -np.linalg.solve(H, g)
            except np.linalg.LinAlgError:
                break
            dec = -g @ dx
            if dec < 1e-12: break
            st = 1.0
            for _ in range(60):
                an = a + st * dx
                if np.all(an > 0) and np.all(slacks(an) > 0): break
                st *= 0.5
            else:
                break
            a = an
            if dec < 1e-9 and st == 1.0: break
        if t >= tfinal: break
        t *= 8.0
    s = slacks(a)
    nu = 1 / (t * a); theta = 1 / (t * s)
    return a, nu, theta, c @ a

def Gval(c, nu, theta, E, eps):
    w = c + nu - 2 * theta; Th = theta.sum()
    return w @ E @ w / (4 * Th) + w @ eps / 2 + Th

# ---------------------------------------------------------------- per-side candidates
FP = 1e-9
def side_candidates(sgn, c0, T, free, sig, Ec, Mc, epsc, lamc, rc, R_x):
    """Upper-bound candidates for h_s(sgn*c), c = c0 + T delta, as dicts of arrays (see combine)."""
    out = []
    cdir = sgn * c0
    a, nu, theta, val = support(Mc, lamc, rc, cdir)
    sl = (1 - rc) - (a @ Mc @ a - 2 * (lamc @ a) + 2 * a)
    Th = theta.sum()
    Td = T[:, free]                                    # c - c0 = T delta = Td delta_free
    rowsum = np.abs(Td).sum(1) * sig
    # (Q) fixed theta, linear nu on Z
    Z = [j for j in range(4) if a[j] < 1e-6]
    if Th > 1e-14:
        Zv = [j for j in Z if nu[j] >= rowsum[j] * (1 + 1e-12) + 1e-15]
        P = np.ones(4); P[Zv] = 0.0
        w0 = cdir + nu - 2 * theta
        PT = P[:, None] * Td
        q = dict(kind='Q',
                 A_c=w0 @ Ec @ w0 / (4 * Th) + w0 @ epsc / 2 + Th,
                 A_k=np.einsum('i,kij,j->k', w0, EK, w0) / (4 * Th) + EPSK @ w0 / 2,
                 b_c=sgn * PT.T @ (Ec @ w0 / (2 * Th) + epsc / 2),
                 b_k=sgn * (np.einsum('ji,kjl,l->ki', PT, EK, w0) / (2 * Th) + (EPSK @ PT) / 2),
                 C_c=PT.T @ Ec @ PT / (4 * Th), C_k=np.einsum('ji,kjl,lm->kim', PT, EK, PT) / (4 * Th), lip=0.0, bil=0.0)
        out.append(q)
        # (L) Lipschitz around the centre with the same multipliers
        out.append(dict(kind='L', A_c=q['A_c'], A_k=q['A_k'], b_c=np.zeros(len(free)), b_k=np.zeros((10, len(free))),
                        C_c=np.zeros((len(free), len(free))), C_k=np.zeros((10, len(free), len(free))), lip=R_x, bil=0.0))
    # (V) exact vertex: a_j = 0 on Z, sphere j active on S, Z u S = all, disjoint
    S = [j for j in range(4) if sl[j] < 1e-6 and j not in Z]
    if len(Z) + len(S) == 4:
        if S:
            al = np.zeros(4); al[S] = 1.0
            Qs = al @ Mc @ al; cc = 1 - lamc @ al
            tau = (1 - rc) / (cc + math.sqrt(cc * cc + (1 - rc) * Qs)); av = tau * al
        else:
            av = np.zeros(4)
        GA = np.zeros((4, 4))
        for j in Z: GA[j, j] = -1.0                     # column j: -e_j
        for j in S: GA[:, j] = 2 * (Mc @ av) - 2 * lamc + 2 * np.eye(4)[j]
        try:
            Gi = np.linalg.inv(GA)
        except np.linalg.LinAlgError:
            Gi = None
        if Gi is not None:
            mu0 = Gi @ cdir
            dmu = np.abs(Gi @ Td).sum(1) * sig            # |mu(c) - mu0| <= dmu over the patch
            if np.all(mu0 - dmu >= 0):
                gam = lamc - Mc @ av                       # gamma* (centre configuration)
                kap = np.einsum('i,kij,j->k', gam, EK, gam) - EPSK @ gam
                lTh = np.zeros(4); lTh[S] = 1.0
                lTh = lTh @ Gi                             # Theta(c) = lTh . c
                Th0 = lTh @ cdir
                out.append(dict(kind='V', A_c=cdir @ av, A_k=Th0 * kap, b_c=sgn * (Td.T @ av), b_k=np.zeros((10, len(free))),
                                C_c=np.zeros((len(free), len(free))), C_k=np.zeros((10, len(free), len(free))), lip=0.0,
                                bilk=np.abs(lTh @ Td).sum() * sig * np.abs(kap)))
    return out, a, val

def combine(cp, cm, sc, h, T, v0, free, sig):
    Ec = E_of_s(sc)
    A_c = cp['A_c'] + cm['A_c']; A_k = cp['A_k'] + cm['A_k']; b_c = cp['b_c'] + cm['b_c']; b_k = cp['b_k'] + cm['b_k']
    C_c = cp['C_c'] + cm['C_c']; C_k = cp['C_k'] + cm['C_k']; lip = cp['lip'] + cm['lip']
    bil = (cp.get('bilk', np.zeros(10)) + cm.get('bilk', np.zeros(10))) @ h
    TV = T @ v0
    n_c = TV @ Ec @ TV; n_k = np.einsum('i,kij,j->k', TV, EK, TV)
    dn = np.abs(n_k) @ h; n_min = n_c - dn; n_max = n_c + dn
    if n_min <= 0: return math.inf
    rn = math.sqrt(n_c)
    term0 = A_c - rn
    term_s = np.abs(A_k - n_k / (2 * rn)) @ h + dn ** 2 / (8 * n_min ** 1.5)
    if sig == 0: return term0 + term_s + bil
    Td = T[:, free]
    u_c = Td.T @ Ec @ TV; u_k = np.einsum('ji,kjl,l->ki', Td, EK, TV)
    du = np.abs(u_k).T @ h; db = np.abs(b_k).T @ h
    rlo, rhi = math.sqrt(n_min), math.sqrt(n_max)
    glo = np.minimum((u_c - du) / rlo, (u_c - du) / rhi); ghi = np.maximum((u_c + du) / rlo, (u_c + du) / rhi)
    beta = np.maximum(np.abs(b_c - db - ghi), np.abs(b_c + db - glo))
    term_lin = beta.sum() * sig
    term_quad = (np.abs(C_c).sum() + np.abs(C_k).sum((1, 2)) @ h) * sig * sig
    if lip > 0:
        TEk = np.einsum('ji,kjl,lm->kim', Td, EK, Td)
        nd = sig * math.sqrt(np.abs(Td.T @ Ec @ Td).sum() + np.abs(TEk).sum((1, 2)) @ h)
        term_lip = lip * nd
    else:
        term_lip = 0.0
    return term0 + term_s + term_lin + term_quad + term_lip + bil

def patch_bound(sc, h, T, v0, ax, sig, R_x, cache=None):
    Ec, Mc, epsc, lamc, rc = cache if cache is not None else cell_data_s(sc)
    free = [i for i in range(4) if i != ax]
    c0 = T @ v0
    cps, ap, vp = side_candidates(1, c0, T, free, sig, Ec, Mc, epsc, lamc, rc, R_x)
    cms, am, vm = side_candidates(-1, c0, T, free, sig, Ec, Mc, epsc, lamc, rc, R_x)
    best = (math.inf, None)
    for cp in cps:
        for cm in cms:
            b = combine(cp, cm, sc, h, T, v0, free, sig)
            if b < best[0]: best = (b, (cp['kind'], cm['kind']))
    return best[0], best[1], vp + vm - math.sqrt(c0 @ Ec @ c0)

def cube_patches(sig0=0.5):
    out = []
    for ax in range(4):
        for sg in (-1, 1):
            for idx in itertools.product((-1, 1), repeat=3):
                v = np.zeros(4); v[ax] = sg; t = 0
                for i in range(4):
                    if i != ax: v[i] = idx[t] * sig0; t += 1
                out.append((v, ax, sig0))
    return out

def certify_box(slo, shi, r0, minsig=1.0 / 512, maxpatch=200000, verbose=False):
    """Direction branch and bound for one configuration box.  Returns (ok, npatches, worst, leaves)."""
    sc = (slo + shi) / 2; h = (shi - slo) / 2
    cache = cell_data_s(sc); Ec = cache[0]
    wv, U = np.linalg.eigh(Ec)
    T = U @ np.diag(wv ** -0.5) @ U.T
    R_x = math.sqrt(1 - r0)
    stack = cube_patches(); n = 0; worst = -math.inf; leaves = []; kinds = {}
    while stack:
        v0, ax, sig = stack.pop(); n += 1
        if n > maxpatch: return False, n, worst, None
        b, kind, prim = patch_bound(sc, h, T, v0, ax, sig, R_x, cache)
        if b < -FP:
            worst = max(worst, b); leaves.append((v0, ax, sig, kind)); kinds[kind] = kinds.get(kind, 0) + 1; continue
        if sig <= minsig:
            b0, k0, _ = patch_bound(sc, h, T, v0, ax, 0.0, R_x, cache)
            if verbose: print('fail at patch', v0, ax, sig, 'bound', b, kind, 'centre-only', b0, 'primal', prim)
            return False, n, b, None
        s2 = sig / 2
        for idx in itertools.product((-1, 1), repeat=3):
            v = v0.copy(); t = 0
            for i in range(4):
                if i != ax: v[i] += idx[t] * s2; t += 1
            stack.append((v, ax, s2))
    if verbose: print('kinds', kinds)
    return True, n, worst, leaves
