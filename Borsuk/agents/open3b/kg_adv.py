r"""kg_adv.py - adversary against the Kempe-greedy extension (PATCH.md §10b) at r = 1/3, T = 0.999, beta = 1/4.
Kempe-greedy: exterior (|b| <= 1/4, contacts) frozen to the Voronoi colour; patch points in decreasing |b| take the first free colour
of [own cell, 3, 4, other list colours]; when stuck, try one Kempe swap for every pair (a, b) of x's list colours (component of
coloured patch points with colours {a, b}, all having a and b in their lists, containing all a-neighbours of x and no b-neighbour).
Hill climbing: from a pool of admissible candidates (|z - y| <= 1 for all y, in Omega_3, >= 1e-3 from S, 1e-6 inside a cell) add
the point maximising (failure, #Kempe swaps, #points with <= 1 free colour).  Stops at the first failure (saved).
Usage: kg_adv.py ITERS NPOOL SEED START"""
import sys, time
import numpy as np
from scipy.optimize import minimize
ITERS, NPOOL, SEED, START = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(SEED); RR = 1 / 3; R = np.sqrt(RR); B2 = 1 / 16; T2 = 0.998001
ang = np.radians([90, 210, 330]); P = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
OUT = f'Borsuk/agents/open3b/out/kgadv_s{SEED}.npy'
S = np.load(START)[:, :4]
if not np.allclose(S[:3], P, atol=1e-9): raise SystemExit('contacts first')
def kg(S):
    n = len(S); v = np.argmin(((S[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); v[:3] = [0, 1, 2]
    bb = (S[:, 2:] ** 2).sum(1); patch = bb > B2; patch[:3] = False
    D2 = ((S[:, None] - S[None]) ** 2).sum(-1); A = D2 >= T2 - 1e-12; np.fill_diagonal(A, False)
    col = np.where(patch, -1, v)
    L = [set(range(5)) - set(v[A[i] & ~patch].tolist()) if patch[i] else None for i in range(n)]
    order = np.flatnonzero(patch); order = order[np.argsort(-bb[order])]
    swaps = 0; tight = 0; minwork = 99
    for x in order:
        nb = np.flatnonzero(A[x]); used = set(col[nb][col[nb] >= 0].tolist())
        pref = [int(v[x]), 3, 4] + [c for c in (0, 1, 2) if c != v[x]]
        free = [c for c in pref if c in L[x] and c not in used]
        if len(free) <= 1: tight += 1
        if free: col[x] = free[0]; continue
        done = False; nwork = 0; firstswap = None
        for a in pref:
            if a not in L[x]: continue
            for b in pref:
                if b == a or b not in L[x]: continue
                an = [j for j in nb if col[j] == a]
                if any(not patch[j] for j in an): continue
                bset = set(j for j in nb if col[j] == b); comp = set(); st = list(an); ok = True
                while st and ok:
                    w = st.pop()
                    if w in comp: continue
                    if not patch[w] or a not in L[w] or b not in L[w] or w in bset: ok = False; break
                    comp.add(w)
                    for y in np.flatnonzero(A[w]):
                        if col[y] in (a, b) and y not in comp:
                            if not patch[y]: ok = False; break
                            st.append(y)
                if ok:
                    nwork += 1
                    if firstswap is None: firstswap = (a, b, comp)
        if firstswap is None: return True, swaps, tight, 0
        a, b, comp = firstswap
        for w in comp: col[w] = b if col[w] == a else a
        col[x] = a; swaps += 1; minwork = min(minwork, nwork)
    return False, swaps, tight, minwork
def in_omega(Z): return ((Z ** 2).sum(1) <= RR) & (((Z[:, None] - P[None]) ** 2).sum(-1) <= 1).all(1)
def pool(S, n):
    d = rng.normal(size=(6 * n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    Z = d * (R * rng.uniform(0, 1, 6 * n) ** 0.25)[:, None]; Z = Z[in_omega(Z)]
    DZ = ((Z[:, None] - S[None]) ** 2).sum(-1); Z = Z[(DZ <= 1).all(1) & (DZ.min(1) >= 1e-6)]
    dd = np.sort(((Z[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); Z = Z[dd[:, 1] - dd[:, 0] >= 1e-6]
    return Z[:n]
f, sw, ti, mw = kg(S); t0 = time.time()
print(f'start n {len(S)}: fail {f}, swaps {sw}, tight {ti}, min working swaps {mw}', flush=True)
for it in range(ITERS):
    if f: break
    Z = list(pool(S, NPOOL)); DZ = ((np.array(Z)[:, None] - S[None]) ** 2).sum(-1) if Z else np.zeros((0, len(S)))
    Z = [z for z, d in zip(Z, DZ) if (d >= T2).sum() >= 2]
    for _ in range(40):                                   # SLSQP candidates: far from 2-3 chosen points, admissible
        m = int(rng.integers(2, 4)); tg = S[rng.choice(np.arange(3, len(S)), size=min(m, len(S) - 3), replace=False)]
        z0 = -tg.mean(0) + rng.normal(scale=0.1, size=4)
        cs = [{'type': 'ineq', 'fun': lambda z: np.r_[RR - z @ z, 1 - ((z[None] - P) ** 2).sum(1), (1 - 1e-6) - ((S - z) ** 2).sum(1)]}]
        r = minimize(lambda z: -min(((z - y) ** 2).sum() for y in tg), z0, constraints=cs, method='SLSQP', options={'maxiter': 200})
        z = r.x
        if cs[0]['fun'](z).min() >= -1e-10 and -r.fun >= T2 and ((S - z) ** 2).sum(1).min() >= 1e-6:
            dd = np.sort(((z[:2][None] - P[:, :2]) ** 2).sum(1))
            if dd[1] - dd[0] >= 1e-6: Z.append(z)
    Z = np.array(Z) if Z else np.zeros((0, 4))
    best = None
    for z in Z[:400]:
        r = kg(np.vstack([S, z]))
        key = (r[0], -r[3], r[1], r[2])
        if best is None or key > best[0]: best = (key, z)
    if best is None:
        stall = locals().get('stall', 0) + 1
        if stall >= 5: print('empty pool x5'); break
        continue
    S = np.vstack([S, best[1]]); f, mw, sw, ti = best[0]; mw = -mw
    if it % 5 == 0 or f: print(f'it {it}: n {len(S)}, fail {f}, swaps {sw}, tight {ti}, min working swaps {mw}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, S)
print(f'FINAL n {len(S)}: Kempe-greedy {"FAILS" if f else "succeeds"}; diameter {np.sqrt(((S[:, None] - S[None]) ** 2).sum(-1)).max():.6f}', flush=True)
np.save(OUT, S)
