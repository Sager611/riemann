#!/usr/bin/env python3
"""Mod-4 test of the integral primary obstruction z_K via GF(2) linear algebra (no dense matrices).
z_K is a coboundary mod 4 iff z' = (z − δỹ)/2 lies in im δ₂ + span{(δk̃)/2 : k ∈ ker δ₂} (mod 2), where δ₂ỹ ≡ z (mod 2).
If w^K ≠ 0 (z not a coboundary mod 2) this is reported directly.  Shares the cell/orientation conventions of int_index.py.
Integral (twisted) Smith classes of Hom(K2, H) and the primary obstruction to a Z2-map Hom(K2, H) -> S^(K-1).
Cells (A, B) = Δ^A × Δ^B (A, B nonempty, A × B ⊆ E), oriented by increasing vertex order, product orientation;
∂(Δ^A × Δ^B) = ∂Δ^A × Δ^B + (−1)^dimA Δ^A × ∂Δ^B.  Involution τ(A,B) = (B,A), τ_# = (−1)^(pq) on the oriented cell.
C^k_ε = cochains with c(τ_# σ) = ε c(σ).  z_0 = 1 ∈ C^0_+, z_{k+1} = δ(lift z_k) ∈ C^{k+1}_{−ε} (connecting map of
0 → C_∓ → C → C_± → 0).  z_K is the pullback of the generator of H^K(RP^∞; Z_{(−1)^K}); it is the primary obstruction
to a Z2-map Hom(K2,H) -> S^(K−1) (target antipodal of degree (−1)^K).  If z_K is not a coboundary of C^(K−1)_ε even
mod 2^m, there is no such map, so ind Hom(K2, H) >= K.  Mod 2, z_K reduces to w^K (code/sw_index.py).
Usage: int_bock.py GRAPH.jsonl TRIAL K"""
import sys, json, itertools, time
import numpy as np
t0 = time.time()
fn, T, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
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

# sparse integer coboundary δ: C^{K-1}_eps -> C^K_eps on representatives (eps = eps_K)
R = reps[K]; Cc = reps[K - 1]
cols = [dict() for _ in range(len(Cc))]          # column j (a (K-1)-rep) -> {row i: integer}
for key, i in R.items():
    A, B = key
    for (fa, fb), sg in faces(A, B):
        if fa < fb: j = Cc[(fa, fb)]; v = sg
        else: j = Cc[(fb, fa)]; v = sg * eps * s_of(fb, fa)
        cols[j][i] = cols[j].get(i, 0) + v
nR, nC = len(R), len(Cc)
def bits_of(d):                                     # GF(2) bitset of a sparse integer vector
    b = 0
    for i, v in d.items():
        if v % 2: b |= 1 << i
    return b
zvec = {R[key]: v for key, v in z.items()}
zb = bits_of(zvec)
# GF(2) column elimination with history to get: a solution y of δ₂ y = z and a basis of ker δ₂
piv = {}                                            # pivot row -> (reduced column bits, history bits)
kernel = []
for j in range(nC):
    c = bits_of(cols[j]); hist = 1 << j
    while c:
        low = c.bit_length() - 1
        if low in piv:
            pc, ph = piv[low]; c ^= pc; hist ^= ph
        else:
            piv[low] = (c, hist); break
    if not c: kernel.append(hist)
# solve δ₂ y = z
r_ = zb; ysol = 0
while r_:
    low = r_.bit_length() - 1
    if low not in piv: break
    pc, ph = piv[low]; r_ ^= pc; ysol ^= ph
res['rank_mod2'] = len(piv); res['kernel_dim'] = len(kernel); res['w^K_nonzero'] = bool(r_)
if r_:
    res['mod4_coboundary'] = False; res['note'] = 'already nonzero mod 2'
    print(json.dumps(res)); sys.exit(0)
def apply_delta(bitsY):
    out = {}
    m = bitsY; j = 0
    while m:
        low = m & -m; j = low.bit_length() - 1; m ^= low
        for i, v in cols[j].items(): out[i] = out.get(i, 0) + v
    return out
dy = apply_delta(ysol)
zp = {}
for i in set(zvec) | set(dy):
    v = zvec.get(i, 0) - dy.get(i, 0)
    assert v % 2 == 0
    if (v // 2) % 2: zp[i] = 1
zpb = bits_of(zp)
# span of im δ₂ (pivot columns) and Bockstein images of kernel vectors
basis = {}
def insert(v):
    while v:
        low = v.bit_length() - 1
        if low in basis: v ^= basis[low]
        else: basis[low] = v; return True
    return False
for low, (pc, ph) in piv.items(): insert(pc)
nb = 0
for kh in kernel:
    dk = apply_delta(kh)
    bv = 0
    for i, v in dk.items():
        assert v % 2 == 0
        if (v // 2) % 2: bv |= 1 << i
    if insert(bv): nb += 1
v = zpb
while v:
    low = v.bit_length() - 1
    if low in basis: v ^= basis[low]
    else: break
res['bockstein_new_directions'] = nb; res['mod4_coboundary'] = (v == 0); res['sec'] = round(time.time() - t0, 1)
print(json.dumps(res))
