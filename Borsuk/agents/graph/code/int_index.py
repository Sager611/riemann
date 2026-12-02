#!/usr/bin/env python3
"""Integral (twisted) Smith classes of Hom(K2, H) and the primary obstruction to a Z2-map Hom(K2, H) -> S^(K-1).
Cells (A, B) = Δ^A × Δ^B (A, B nonempty, A × B ⊆ E), oriented by increasing vertex order, product orientation;
∂(Δ^A × Δ^B) = ∂Δ^A × Δ^B + (−1)^dimA Δ^A × ∂Δ^B.  Involution τ(A,B) = (B,A), τ_# = (−1)^(pq) on the oriented cell.
C^k_ε = cochains with c(τ_# σ) = ε c(σ).  z_0 = 1 ∈ C^0_+, z_{k+1} = δ(lift z_k) ∈ C^{k+1}_{−ε} (connecting map of
0 → C_∓ → C → C_± → 0).  z_K is the pullback of the generator of H^K(RP^∞; Z_{(−1)^K}); it is the primary obstruction
to a Z2-map Hom(K2,H) -> S^(K−1) (target antipodal of degree (−1)^K).  If z_K is not a coboundary of C^(K−1)_ε even
mod 2^m, there is no such map, so ind Hom(K2, H) >= K.  Mod 2, z_K reduces to w^K (code/sw_index.py).
Usage: int_index.py GRAPH.jsonl TRIAL K M   (tests solvability of δ y = z_K mod 2^M)"""
import sys, json, itertools, time
import numpy as np
t0 = time.time()
fn, T, K, M = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rec = [json.loads(l) for l in open(fn)][T]
N = rec.get('nv') or (len(rec['verts']) if 'verts' in rec else 1 + max(max(e) for e in rec['edges']))
E = [tuple(e) for e in rec['edges']]
nb = [0] * N
for a, b in E: nb[a] |= 1 << b; nb[b] |= 1 << a
FULL = (1 << N) - 1
cells = [dict() for _ in range(K + 1)]
frontier = [(0, FULL, -1)]
while frontier:
    new = []
    for mask, c, last in frontier:
        if mask:
            a = bin(mask).count('1'); cl = [v for v in range(N) if c >> v & 1]
            for b in range(1, K + 3 - a):
                for Bt in itertools.combinations(cl, b):
                    Bm = sum(1 << v for v in Bt); cells[a + b - 2][(mask, Bm)] = None
        if bin(mask).count('1') >= K + 1: continue
        for v in range(last + 1, N):
            c2 = c & nb[v]
            if c2: new.append((mask | (1 << v), c2, v))
    frontier = new
def bits(m):
    out = []
    while m:
        low = m & -m; out.append(low); m ^= low
    return out                                   # increasing vertex order
def faces(A, B):
    """list of ((A', B'), sign) with sign = incidence [σ : face]"""
    out = []; p = bin(A).count('1') - 1
    if p >= 1:
        for i, x in enumerate(bits(A)): out.append(((A ^ x, B), (-1) ** i))
    if bin(B).count('1') >= 2:
        for j, x in enumerate(bits(B)): out.append(((A, B ^ x), (-1) ** (p + j)))
    return out
def s_of(A, B): return (-1) ** ((bin(A).count('1') - 1) * (bin(B).count('1') - 1))
reps = []
for k in range(K + 1):
    r = sorted(key for key in cells[k] if key[0] < key[1]); reps.append({key: i for i, key in enumerate(r)})
# iteration
z = {key: 1 for key in reps[0]}                 # z_0 on reps (all 1)
eps = 1
consistent = True
for k in range(K):
    znew = {}
    for key in reps[k + 1]:
        A, B = key; v = 0
        for (fa, fb), sg in faces(A, B):
            if fa < fb: v += sg * z.get((fa, fb), 0)
        if v: znew[key] = v
    # consistency check on a sample of non-rep cells: (δc)(τσ') must equal (−eps) s(σ') (δc)(σ')
    cnt = 0
    for key in list(reps[k + 1])[:300]:
        A, B = key; v2 = 0
        for (fa, fb), sg in faces(B, A):
            if fa < fb: v2 += sg * z.get((fa, fb), 0)
        if v2 != (-eps) * s_of(A, B) * znew.get(key, 0): consistent = False
    z = znew; eps = -eps
res = {'n_vertices': N, 'cells_by_dim': [len(c) for c in cells], 'K': K, 'eps_K': eps, 'z_support': len(z), 'z_max_abs': max([abs(v) for v in z.values()] or [0]), 'consistent': consistent}
if M == 0:
    print(json.dumps(res)); sys.exit(0)
# matrix D: rows K-reps, cols (K-1)-reps, D[σ', ρ] = Σ_{faces = ρ} sign + Σ_{faces = τρ} sign * eps_K * s(ρ)
R = reps[K]; Cc = reps[K - 1]
mod = 1 << M
Dm = np.zeros((len(R), len(Cc)), dtype=np.int64)
for key, i in R.items():
    A, B = key
    for (fa, fb), sg in faces(A, B):
        if fa < fb: Dm[i, Cc[(fa, fb)]] += sg
        else: Dm[i, Cc[(fb, fa)]] += sg * eps * s_of(fb, fa)
zv = np.zeros(len(R), dtype=np.int64)
for key, v in z.items(): zv[R[key]] = v
Dm %= mod; zv %= mod
def val2(x):
    x = int(x) % mod
    if x == 0: return M
    v = 0
    while x % 2 == 0: x //= 2; v += 1
    return v
# elimination over Z/2^M (local ring): pivot = entry of minimal 2-adic valuation
A_ = Dm.copy(); b_ = zv.copy(); r0 = 0; nr, nc = A_.shape; pivots = []
col_used = np.zeros(nc, bool)
while r0 < nr:
    sub = A_[r0:, :] % mod
    if not sub.any(): break
    # minimal valuation among nonzero entries
    best = None
    for vv in range(M):
        mask = (sub % (1 << (vv + 1)) != 0) & (sub != 0)
        if mask.any():
            ii, jj = np.argwhere(mask)[0]; best = (vv, r0 + ii, jj); break
    vv, pi, pj = best
    A_[[r0, pi]] = A_[[pi, r0]]; b_[[r0, pi]] = b_[[pi, r0]]
    unit = (int(A_[r0, pj]) >> vv) % mod
    inv = pow(unit, -1, mod)
    A_[r0] = (A_[r0] * inv) % mod; b_[r0] = (b_[r0] * inv) % mod     # pivot now 2^vv
    piv = 1 << vv
    colv = A_[:, pj].copy()
    for i in range(nr):
        if i != r0 and colv[i] % mod:
            f = (int(colv[i]) // piv) % mod                          # divisible since vv minimal
            A_[i] = (A_[i] - f * A_[r0]) % mod; b_[i] = (b_[i] - f * b_[r0]) % mod
    # clear row r0 by column operations (does not affect solvability): set other entries in row r0 to 0
    rowv = A_[r0].copy()
    for j in range(nc):
        if j != pj and rowv[j] % mod:
            f = (int(rowv[j]) // piv) % mod
            A_[:, j] = (A_[:, j] - f * A_[:, pj]) % mod
    pivots.append((r0, vv)); r0 += 1
ok = True; bad = None
for (r, vv) in pivots:
    if b_[r] % (1 << vv): ok = False; bad = (r, vv, int(b_[r])); break
if ok:
    for r in range(r0, nr):
        if b_[r] % mod: ok = False; bad = (r, 'nopivot', int(b_[r])); break
res['M'] = M; res['rank_pivots'] = len(pivots); res['valuations'] = {str(v): sum(1 for _, x in pivots if x == v) for v in range(M)}
res['z_is_coboundary_mod_2^M'] = ok; res['witness'] = bad; res['sec'] = round(time.time() - t0, 1)
print(json.dumps(res))
