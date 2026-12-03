r"""ru_cegar.py - CEGAR adversary against Rule U'' (PATCH.md §8) at r = 1/3.  For an unblocked choice (alpha, map) with borrowed
contact k (quarter Q_k), free quarters Q_3, Q_4 and unborrowed k3, place an R1 gadget: x (|b| >= BP, b in Q_k, |x - p_k| >= T),
y3 in Q_3 and y4 in Q_4 (|b| >= BP, T-far from x), z3 (|b| < BP, Voronoi part k3, T-far from x); all in Omega_3, pairwise <= 1 and
<= 1 from the current set (SLSQP, slack maximised).  Rule U'' is then re-evaluated exactly on all choices.
Usage: ru_cegar.py T BP STEP ITERS SEED [START]"""
import sys, itertools, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, BP, STEP, ITERS, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
START = sys.argv[6] if len(sys.argv) > 6 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T
src = open('Borsuk/agents/open3b/ru_adv.py').read()
exec(src.split('def in_omega(')[0].split("OUT = f'")[0].replace('T, STEP, NC, NSTEP, SEED = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])', '').replace("START = sys.argv[6] if len(sys.argv) > 6 else None", "").replace("rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; BP = 0.4; T2 = T * T", ""))
exec('A3 =' + src.split('A3 =')[1].split('def in_omega(')[0])
OUT = f'Borsuk/agents/open3b/out/rucegar_T{T}_b{BP}_s{SEED}.npy'
def mu(x): return np.linalg.solve(A3, np.r_[x[:2], 1.0])
def gadget(c, Xa):
    a, mp = CH[c]; bor = [x for x in mp if x < 3]; k3 = [k for k in range(3) if k not in mp][0]
    k = bor[rng.integers(2)]; qk = mp.index(k); q3 = mp.index(3); q4 = mp.index(4)
    cen = [np.radians(a + 90 * q + 45) for q in (qk, q3, q4)]; W = np.radians(44)
    def cons(z):
        x, y3, y4, z3, t = z[:4], z[4:8], z[8:12], z[12:16], z[16]
        out = []
        for p in (x, y3, y4, z3):
            out += [R * R - p @ p - t] + list(1 - ((p[None] - P) ** 2).sum(1) - t) + list(1 - ((Xa - p) ** 2).sum(1) - t)
        G = [x, y3, y4, z3]
        for i in range(4):
            for j in range(i + 1, 4): out.append(1 - ((G[i] - G[j]) ** 2).sum() - t)
        out += [((x - P[k]) ** 2).sum() - T2 - t, x[2:] @ x[2:] - BP ** 2 - t, y3[2:] @ y3[2:] - BP ** 2 - t, y4[2:] @ y4[2:] - BP ** 2 - t,
                BP ** 2 - z3[2:] @ z3[2:] - t, ((x - y3) ** 2).sum() - T2 - t, ((x - y4) ** 2).sum() - T2 - t, ((x - z3) ** 2).sum() - T2 - t]
        for p, cc in ((x, cen[0]), (y3, cen[1]), (y4, cen[2])):
            out.append(np.cos(np.arctan2(p[3], p[2]) - cc) - np.cos(W) - t)
        m = mu(z3); out += [m[k3] - m[j] - t for j in range(3) if j != k3]
        return np.array(out)
    best = (-1, None)
    for s in range(10):
        x0 = np.r_[-P[k][:2] * 0.6, 0.45 * np.cos(cen[0]), 0.45 * np.sin(cen[0])]
        y30 = np.r_[rng.normal(scale=0.1, size=2), 0.45 * np.cos(cen[1]), 0.45 * np.sin(cen[1])]
        y40 = np.r_[rng.normal(scale=0.1, size=2), 0.45 * np.cos(cen[2]), 0.45 * np.sin(cen[2])]
        z30 = np.r_[P[k3][:2] * 0.7 + rng.normal(scale=0.05, size=2), -0.2 * np.cos(cen[0]), -0.2 * np.sin(cen[0])]
        z0 = np.r_[x0, y30, y40, z30, -0.3] + np.r_[rng.normal(scale=0.03, size=16), 0]
        r = minimize(lambda z: -z[16], z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-12})
        if cons(r.x).min() >= -1e-10 and r.x[16] > best[0]: best = (r.x[16], r.x)
    return best
def gadget2(c, Xa):
    """R2 gadget: z (Voronoi side, part k, k borrowed) T-far from yk (Q_k), y3 (Q_3), y4 (Q_4) and z3 (Voronoi part k3); yk also
    T-far from w3 (Voronoi part k3), y3b (Q_3) and y4b (Q_4) so that the fallback move of yk fails too."""
    a, mp = CH[c]; bor = [x for x in mp if x < 3]; k3 = [k for k in range(3) if k not in mp][0]
    k = bor[rng.integers(2)]; qk = mp.index(k); q3 = mp.index(3); q4 = mp.index(4)
    cen = {q: np.radians(a + 90 * q + 45) for q in range(4)}; Wd = np.radians(44); NPT = 8
    def unpack(z): return [z[4 * i:4 * i + 4] for i in range(NPT)], z[4 * NPT]
    def cons(zz):
        G, t = unpack(zz); zc, yk, y3, y4, z3, w3, y3b, y4b = G
        out = []
        for p in G: out += [R * R - p @ p - t] + list(1 - ((p[None] - P) ** 2).sum(1) - t) + list(1 - ((Xa - p) ** 2).sum(1) - t)
        for i in range(NPT):
            for j in range(i + 1, NPT): out.append(1 - ((G[i] - G[j]) ** 2).sum() - t)
        for p in (yk, y3, y4, y3b, y4b): out.append(p[2:] @ p[2:] - BP ** 2 - t)
        for p in (zc, z3, w3): out.append(BP ** 2 - p[2:] @ p[2:] - t)
        for p, q in ((yk, qk), (y3, q3), (y4, q4), (y3b, q3), (y4b, q4)): out.append(np.cos(np.arctan2(p[3], p[2]) - cen[q]) - np.cos(Wd) - t)
        m = mu(zc); out += [m[k] - m[j] - t for j in range(3) if j != k]
        for p in (z3, w3):
            m = mu(p); out += [m[k3] - m[j] - t for j in range(3) if j != k3]
        for p in (yk, y3, y4, z3): out.append(((zc - p) ** 2).sum() - T2 - t)
        for p in (w3, y3b, y4b): out.append(((yk - p) ** 2).sum() - T2 - t)
        out.append(T2 - ((yk - P[k]) ** 2).sum() - t)            # yk is not a shadow of p_k (else R1 moves it first)
        return np.array(out)
    best = (-1, None)
    for s_ in range(8):
        z0 = []
        zc0 = np.r_[P[k][:2] * 0.6, 0.25 * np.cos(cen[qk] + np.pi), 0.25 * np.sin(cen[qk] + np.pi)]
        for p0 in [zc0] + [np.r_[rng.normal(scale=0.1, size=2), 0.45 * np.cos(cen[q]), 0.45 * np.sin(cen[q])] for q in (qk, q3, q4)] +                   [np.r_[P[k3][:2] * 0.6, 0.2 * rng.normal(size=2)] for _ in range(2)] + [np.r_[rng.normal(scale=0.1, size=2), 0.45 * np.cos(cen[q]), 0.45 * np.sin(cen[q])] for q in (q3, q4)]:
            z0.append(p0 + rng.normal(scale=0.03, size=4))
        zz0 = np.r_[np.concatenate(z0), -0.3]
        r = minimize(lambda zz: -zz[-1], zz0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 600, 'ftol': 1e-12})
        if cons(r.x).min() >= -1e-10 and r.x[-1] > best[0]: best = (r.x[-1], r.x)
    return best
X = np.array([p for p in P])
if START: X = np.vstack([X, np.load(START)[3:, :4]])
valid = evaluate(X, range(len(CH))); t0 = time.time(); fails = 0
print(f'start n {len(X)}: valid {valid.sum()}/{len(CH)}', flush=True)
for it in range(ITERS):
    vi = np.flatnonzero(valid)
    if len(vi) == 0: print('ALL CHOICES BLOCKED', flush=True); break
    c = int(rng.choice(vi)); use2 = rng.random() < 0.5
    t, z = gadget2(c, X) if use2 else gadget(c, X)
    if z is None or t < 1e-6: fails += 1
    else:
        Xn = np.vstack([X, z[:-1].reshape(-1, 4)])
        if ((Xn[:, None] - Xn[None]) ** 2).sum(-1).max() <= 1 + 1e-9:
            X = Xn; valid[vi] = evaluate(X, vi)
        else: fails += 1
    if it % 5 == 0: print(f'it {it}: n {len(X)}, valid {valid.sum()}/{len(CH)}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, X)
    if fails >= 150: break
valid = evaluate(X, range(len(CH)))
print(f'FINAL n {len(X)}: valid {valid.sum()}/{len(CH)} (full re-evaluation); diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.6f}', flush=True)
np.save(OUT, X)
