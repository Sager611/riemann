r"""kg_target.py - targeted attack on the last working Kempe swap (PATCH.md §10b, candidate KS) at r = 1/3, T = 0.999, beta = 1/4.
Loop: run Kempe-greedy (decreasing |b|, own > 3 > 4); at the stuck point x with the fewest working swaps, for a working swap (a, b)
with chain K, try to add a point p linking K to a b-neighbour y of x: p in cell a (so the greedy colours it a), |b_p| >= |b_x|, p at
distance >= T from a chain member m and from y, admissible (in Omega_3, <= 1 - 1e-6 from every point, >= 1e-3 from every point,
1e-6 inside its cell).  Accept the candidate that minimises (not failed, working swaps at the hardest stuck point).
Usage: kg_target.py ITERS SEED START"""
import sys, time
import numpy as np
from scipy.optimize import minimize
ITERS, SEED, START = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rng = np.random.default_rng(SEED); RR = 1 / 3; R = np.sqrt(RR); B2 = 1 / 16; T2 = 0.998001
ang = np.radians([90, 210, 330]); P = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
OUT = f'Borsuk/agents/open3b/out/kgt_s{SEED}.npy'
S = np.load(START)[:, :4]
def kg(S, detail=False):
    n = len(S); v = np.argmin(((S[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); v[:3] = [0, 1, 2]
    bb = (S[:, 2:] ** 2).sum(1); patch = bb > B2; patch[:3] = False
    D2 = ((S[:, None] - S[None]) ** 2).sum(-1); A = D2 >= T2 - 1e-12; np.fill_diagonal(A, False)
    col = np.where(patch, -1, v); L = [set(range(5)) - set(v[A[i] & ~patch].tolist()) if patch[i] else None for i in range(n)]
    order = np.flatnonzero(patch); order = order[np.argsort(-bb[order])]
    hardest = None
    for x in order:
        nb = np.flatnonzero(A[x]); used = set(col[nb][col[nb] >= 0].tolist())
        pref = [int(v[x]), 3, 4] + [c for c in (0, 1, 2) if c != v[x]]
        free = [c for c in pref if c in L[x] and c not in used]
        if free: col[x] = free[0]; continue
        works = []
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
                if ok: works.append((a, b, comp, [j for j in nb if col[j] == b]))
        if not works: return True, (x, [], col)
        if hardest is None or len(works) < len(hardest[1]): hardest = (x, works, col.copy())
        a, b, comp, _ = works[0]
        for w in comp: col[w] = b if col[w] == a else a
        col[x] = a
    return False, hardest
def cell_of(z): return int(np.argmin(((z[:2][None] - P[:, :2]) ** 2).sum(1)))
t0 = time.time(); fails = 0
for it in range(ITERS):
    failed, info = kg(S)
    if failed: print(f'it {it}: KEMPE-GREEDY FAILS at n {len(S)}', flush=True); np.save(OUT, S); break
    if info is None: print(f'it {it}: no stuck point at all (n {len(S)})', flush=True); break
    x, works, col = info; nw = len(works); best = None
    for (a, b, comp, ybs) in works:
        if a > 2: continue                          # p must take colour a as its own cell colour
        ms = [m for m in comp if col[m] == b] or list(comp)
        for trial in range(12):
            m = ms[int(rng.integers(len(ms)))]; y = ybs[int(rng.integers(len(ybs)))] if ybs else None
            tg = [S[m]] + ([S[y]] if y is not None else [])
            bx = (S[x, 2:] ** 2).sum()
            def cs(z, tg=tg, a=a, bx=bx):
                d = ((z[:2][None] - P[:, :2]) ** 2).sum(1)
                return np.r_[RR - z @ z, 1 - ((z[None] - P) ** 2).sum(1), (1 - 1e-6) - ((S - z) ** 2).sum(1), z[2:] @ z[2:] - bx - 1e-6,
                             [d[j] - d[a] - 1e-6 for j in range(3) if j != a], [((z - q) ** 2).sum() - T2 for q in tg]]
            z0 = np.r_[P[a][:2] * rng.uniform(0.1, 0.7), -(np.mean(tg, 0)[2:]) + rng.normal(scale=0.1, size=2)]
            r = minimize(lambda z: -min(((z - q) ** 2).sum() for q in tg), z0, constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 300})
            z = r.x
            if cs(z).min() < -1e-10 or ((S - z) ** 2).sum(1).min() < 1e-6: continue
            Sn = np.vstack([S, z]); fl, inf2 = kg(Sn)
            key = (not fl, len(inf2[1]) if (inf2 is not None and not fl) else -1)
            if best is None or key < best[0]: best = (key, z)
    if best is None: fails += 1
    else: S = np.vstack([S, best[1]])
    if best is not None and not best[0][0]: print(f'it {it}: KEMPE-GREEDY FAILS at n {len(S)}', flush=True); np.save(OUT, S); break
    if it % 5 == 0: print(f'it {it}: n {len(S)}, hardest stuck point has {nw} working swaps, best next {best[0] if best else None}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, S)
    if fails >= 20: break
print(f'FINAL n {len(S)}', flush=True)
