r"""rand_row.py - random saturated admissible sets on the row (PATCH.md §10): contacts on the circle of radius sqrt r with central angles
(A, B, 360 - A - B); points added at random (uniform in Omega_3(r), biased to the sphere) while keeping diameter <= 1, until saturation;
then PLE(1/4, 0.999) (SAT) and Kempe-greedy are checked.  Usage: rand_row.py r A B NSETS NPTS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pysat.solvers import Cadical153
r_, A_, B_, NS, NP, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(SEED); R = np.sqrt(r_); T2 = 0.998001; B2 = 1 / 16
ang = np.radians([90, 90 + A_, 90 + A_ + B_]); P = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
if (((P[:, None] - P[None]) ** 2).sum(-1) > 1 + 1e-12).any(): raise SystemExit('sides > 1')
def sample(n):
    d = rng.normal(size=(n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    rad = R * np.where(rng.random(n) < 0.5, 1.0, rng.uniform(0, 1, n) ** 0.25)
    Z = d * rad[:, None]; return Z[(((Z[:, None] - P[None]) ** 2).sum(-1) <= 1).all(1)]
def analyse(S):
    n = len(S); v = np.argmin(((S[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); v[:3] = [0, 1, 2]
    bb = (S[:, 2:] ** 2).sum(1); patch = bb > B2; patch[:3] = False
    D2 = ((S[:, None] - S[None]) ** 2).sum(-1); A = D2 >= T2 - 1e-12; np.fill_diagonal(A, False)
    ext_bad = int(np.triu(A & (v[:, None] == v[None]) & ~patch[:, None] & ~patch[None], 1).sum())
    L = {i: set(range(5)) - set(v[A[i] & ~patch].tolist()) for i in np.flatnonzero(patch)}
    s = Cadical153(); V = lambda i, c: int(5 * i + c + 1)
    for i, l in L.items():
        s.add_clause([V(i, c) for c in sorted(l)] if l else [V(i, 0)]); 
        for c in range(5):
            if c not in l: s.add_clause([-V(i, c)])
    I, J = np.nonzero(np.triu(A, 1))
    for i, j in zip(I, J):
        if patch[i] and patch[j]:
            for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    ple = s.solve(); s.delete()
    # Kempe-greedy
    col = np.where(patch, -1, v); order = np.flatnonzero(patch); order = order[np.argsort(-bb[order])]; kg = True; swaps = 0
    for x in order:
        nb = np.flatnonzero(A[x]); used = set(col[nb][col[nb] >= 0].tolist()); own = int(v[x])
        pref = [own, 3, 4] + [c for c in (0, 1, 2) if c != own]
        free = [c for c in pref if c in L[x] and c not in used]
        if free: col[x] = free[0]; continue
        done = False
        for a in pref:
            for b in pref:
                if done or a == b or a not in L[x] or b not in L[x]: continue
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
                    for w in comp: col[w] = b if col[w] == a else a
                    col[x] = a; swaps += 1; done = True
        if not done: kg = False; break
    return ext_bad, int(patch.sum()), ple, kg, swaps
res = []
for k in range(NS):
    S = P.copy(); C = sample(20000)
    while len(S) < NP and len(C):
        z = C[rng.integers(len(C))]; S = np.vstack([S, z]); C = C[((C - z) ** 2).sum(1) <= 1]
    eb, npat, ple, kg, sw = analyse(S)
    res.append((eb, ple, kg, sw))
    if eb or not ple or not kg: print(f'set {k}: n {len(S)} patch {npat} exterior-bad {eb} PLE {ple} Kempe-greedy {kg} swaps {sw}', flush=True); np.save(f'Borsuk/agents/open3b/out/randrow_r{r_}_{A_}_{B_}_{SEED}_{k}.npy', S)
print(f'r {r_} angles {A_}/{B_}: {NS} random saturated sets (<= {NP} pts): exterior-bad {sum(x[0] > 0 for x in res)}, PLE fails {sum(not x[1] for x in res)}, Kempe-greedy fails {sum(not x[2] for x in res)}, max swaps {max(x[3] for x in res)}', flush=True)
