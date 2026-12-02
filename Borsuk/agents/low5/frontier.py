"""frontier.py — adversary over five-contact configurations at fixed r with d = dist(o, ∂Δ) >= d0 (agent low5). NUMERICAL.
Maximises the max cell diameter of a fixed contact rule (cc | powd:BETA) by an adaptive random hill climb from perturbed regular
configurations. Usage: frontier.py r d0 RULE steps seed   -> JSON lines (best value, configuration)"""
import numpy as np, sys, json, time, itertools, math
sys.path.insert(0, '.')
from geom5 import simplex_dirs, bary0, contact_cells, power_cells
from fd import cells_diam2
def dist_boundary(P):
    lam = bary0(P)
    if lam.min() <= 0: return -1.0
    d = np.inf
    for m in range(5):
        T = np.delete(P, m, 0); E = (T[1:] - T[0]).T          # 4x3
        n = np.linalg.svd(E, full_matrices=True)[0][:, 3]      # normal of H_m
        d = min(d, abs(n @ T[0]))                              # dist(0, H_m)
    return d
def powd_w(P, beta):
    Q = ((P[:, None] - P[None]) ** 2).sum(2); S = 1 - Q; np.fill_diagonal(S, 0); return beta * S.sum(1)
def rule_cells(P, rule):
    if rule == 'cc': return contact_cells(P)
    return power_cells(P, powd_w(P, float(rule.split(':')[1])))
class Obj:
    def __init__(self, r, rule): self.r, self.rule, self.dirs = r, rule, [[] for _ in range(5)]
    def __call__(self, P, ns=6, it=18, seed=3):
        k = 3; U0 = np.zeros((5, k, 4))
        for i in range(5):
            for j, u in enumerate(self.dirs[i][-k:]): U0[i, j] = u
        w, xp, xm = cells_diam2(P, self.r, rule_cells(P, self.rule), U0, nstart=ns, iters=it, seed=seed)
        w = np.where(w < 0, 0, w)
        for i in range(5):
            v = xp[i] - xm[i]; nv = np.linalg.norm(v)
            if nv > 0.8: self.dirs[i].append(v / nv)
        return float(w.max())
REGION = None   # None or 'DRp' (outside the T4h'/Lemma P cover below 3/8: lam_min > lam*(r), eta_m > H(r) for all m)
def eta(P):
    lam = bary0(P); out = []
    for m in range(5):
        T = np.delete(P, m, 0); x = P[m]
        # distance from p_m to conv T (projected gradient on the simplex weights)
        mu = np.ones(4) / 4
        for _ in range(400):
            g = 2 * (T @ (mu @ T - x)); mu = mu - 0.5 * g
            u = np.sort(mu)[::-1]; css = np.cumsum(u); k = np.nonzero(u * np.arange(1, 5) > (css - 1))[0][-1]
            mu = np.maximum(mu - (css[k] - 1) / (k + 1), 0)
        out.append(lam[m] * np.linalg.norm(mu @ T - x))
    return np.array(out)
def in_DRp(P, r):
    lam = bary0(P)
    if lam.min() <= 0: return False
    a = 77 / 208; L = 2 / 27
    lo, hi = 0.0, 2 / 27                        # Lambda(r): r(1 - 2L)/(1 - L)^2 = 77/208
    if r * (1 - 2 * hi) / (1 - hi) ** 2 >= a: lstar = 2 / 27
    elif r < a: lstar = 0.0
    else:
        for _ in range(60):
            mid = (lo + hi) / 2
            if r * (1 - 2 * mid) / (1 - mid) ** 2 >= a: lo = mid
            else: hi = mid
        lstar = lo
    if lam.min() <= lstar: return False
    Ha = min(41 / 1024, np.sqrt(max(r - 50463 / 136316, 0))); Hb = min(1 / 16, np.sqrt(max(r - 50351 / 135868, 0)))
    if REGION == 'DRp': return bool((eta(P) > max(Ha, Hb)).all())
    # DRq: also Lemma P instances (c), (d) and the direct T4h' cover (DR_note Result 2) excluded
    Hc = min(3 / 64, np.sqrt(max(r - 25251 / 68236, 0))); Hd = min(9 / 128, np.sqrt(max(r - 25105 / 67652, 0)))
    if not (eta(P) > max(Ha, Hb, Hc, Hd)).all(): return False
    Q = ((P[:, None] - P[None]) ** 2).sum(2); S = 1 - Q
    for m in range(5):
        T = [a for a in range(5) if a != m]; sT = sum(S[a, b] for i, a in enumerate(T) for b in T[i + 1:])
        X = P[T]; E = (X[1:] - X[0]).T; n = np.linalg.svd(E, full_matrices=True)[0][:, 3]; dist = abs(n @ X[0])
        for (D, Hm, Hp) in ((529 / 8192, 9 / 128, 3 / 32), (1199 / 16384, 1 / 16, 17 / 256), (675 / 8192, 3 / 64, 9 / 128), (1311 / 16384, 41 / 1024, 1 / 16)):
            if sT <= D and dist <= Hp and (dist <= Hm or dist > lam[m] / (2 * (1 - lam[m]))): return False
    return True
def feasible(P, r, d0):
    Q = ((P[:, None] - P[None]) ** 2).sum(2)
    if Q.max() > 1: return False
    if REGION in ('DRp', 'DRq') and not in_DRp(P, r): return False
    return dist_boundary(P) >= d0
def project(P, R): return R * P / np.linalg.norm(P, axis=1, keepdims=True)
if __name__ == '__main__':
    r = float(sys.argv[1]); d0 = float(sys.argv[2]); rule = sys.argv[3]; steps = int(sys.argv[4]); seed = int(sys.argv[5])
    if len(sys.argv) > 6: REGION = sys.argv[6]
    rng = np.random.default_rng(seed); R = math.sqrt(r); obj = Obj(r, rule); t0 = time.time()
    U = simplex_dirs()
    # start: random rotation of the regular simplex, perturbed until d is about d0 (keep feasible)
    M = rng.normal(size=(4, 4)); Qr, _ = np.linalg.qr(M); P = R * U @ Qr.T
    sig = 0.05
    for _ in range(2000):
        Pn = project(P + sig * rng.normal(size=P.shape), R)
        if feasible(Pn, r, d0) and dist_boundary(Pn) < dist_boundary(P): P = Pn
        if dist_boundary(P) < d0 + 0.004: break
    val = obj(P); best = (val, P.copy()); sig = 0.02; acc = 0
    for s in range(steps):
        Pn = project(best[1] + sig * rng.normal(size=P.shape), R)
        if not feasible(Pn, r, d0): sig = max(sig * 0.97, 1e-4); continue
        v = obj(Pn)
        if v > best[0]: best = (v, Pn); sig = min(sig * 1.3, 0.05); acc += 1
        else: sig = max(sig * 0.97, 1e-4)
    vfin = obj(best[1], ns=24, it=30, seed=11)
    P = best[1]
    print(json.dumps({'r': r, 'd0': d0, 'rule': rule, 'seed': seed, 'val': round(vfin, 5), 'val_search': round(best[0], 5), 'd': round(dist_boundary(P), 5),
                      'lam': np.round(bary0(P), 5).tolist(), 'acc': acc, 'sec': round(time.time() - t0, 1), 'P': np.round(P, 10).tolist()}), flush=True)
