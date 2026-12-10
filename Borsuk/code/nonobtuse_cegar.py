#!/usr/bin/env python3
"""2-level CEGAR: is there a NON-OBTUSE subset S of a vector pool V (all pairwise inner products >= 0) whose orthogonality
graph is not K-colourable?  Such S on the sphere of radius D/sqrt 2 is a set of diameter D whose diameter graph is its
orthogonality graph; chi >= n + 2 is a Borsuk counterexample in R^n, and two copies in orthogonal R^a + R^b give the join
(chi adds).  Level 1 (CaDiCaL, incremental): choose S, killing every stored colouring (each must leave a monochromatic
orthogonal pair inside S).  Level 2: K-colour G(S); a colouring (extended greedily to V) is added.  Exact integer Gram.
Usage: nonobtuse_cegar.py POOL K MAXIT [SEED] [FREE]   POOL: z<n>_<m> (Z^n, entries |x| <= m), d<n> (D_n roots).
FREE = m forbids orthogonal m-cliques in S (sound when an m-clique forces chi <= K, e.g. m = n - 1: lemma in R046)."""
import os as _paths_os
import numpy as np, sys, json, time, itertools, os
from pysat.solvers import Cadical153
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
pool, K, MAXIT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
FREE = int(sys.argv[5]) if len(sys.argv) > 5 else 0
THR = int(sys.argv[6]) if len(sys.argv) > 6 else 0   # diametral inner product (0: non-obtuse sets; < 0: spherical orbit at angle > 90 deg)
rng = np.random.default_rng(seed)
def zpool(n, m):
    V = [v for v in itertools.product(range(-m, m + 1), repeat=n) if any(v)]
    # primitive vectors only (one representative per direction, both signs kept)
    from math import gcd
    from functools import reduce
    V = [v for v in V if reduce(gcd, [abs(x) for x in v]) == 1]
    return np.array(V, np.int64)
def orbit(v, signs, perm=True):
    out = set()
    for pm in (set(itertools.permutations(v)) if perm else [tuple(v)]):
        for sg in itertools.product((1, -1), repeat=len(v)):
            if signs == 'even' and sum(1 for x, g in zip(pm, sg) if x != 0 and g < 0) % 2: continue
            if signs == 'none' and any(g < 0 for g in sg): continue
            out.add(tuple(x * g for x, g in zip(pm, sg)))
    return np.array(sorted(out), np.int64)
FORCE0 = None
if pool.startswith('trip:') or pool.startswith('triphex:'):
    # c(5) with a triangle: WLOG the triangle is e1, e2, e3, so every vector has alpha = x[:3] >= 0; alpha = 0 would
    # complete a K4 (Lemma K), so it is excluded.  Integer vectors alpha in [0, m]^3, p in [-q, q]^2, primitive.
    from math import gcd
    from functools import reduce
    _, m_, q_ = pool.split(':'); m_, q_ = int(m_), int(q_)
    V = np.array([v for v in itertools.product(range(0, m_ + 1), range(0, m_ + 1), range(0, m_ + 1), range(-q_, q_ + 1), range(-q_, q_ + 1))
                  if any(v[:3]) and reduce(gcd, [abs(x) for x in v]) == 1], np.int64)
    G = V @ V.T; THR = 0
    if pool.startswith('triphex:'):
        # residual plane carries the hexagonal (A2) lattice: <p, p'> = x x' + (x y' + x' y)/2 + y y'; Gram scaled by 2
        A_, P_ = V[:, :3], V[:, 3:]
        G = 2 * (A_ @ A_.T) + 2 * np.outer(P_[:, 0], P_[:, 0]) + np.outer(P_[:, 0], P_[:, 1]) + np.outer(P_[:, 1], P_[:, 0]) + 2 * np.outer(P_[:, 1], P_[:, 1])
elif pool.startswith('file:'):
    # explicit point set (npy, float coordinates) and squared diameter s: relation coded with tolerance 1e-7
    _, fnp, s_ = pool.split(':'); s_ = float(s_); V = np.load(fnp); nr = (V * V).sum(1); Dm = nr[:, None] + nr[None, :] - 2 * V @ V.T
    G = np.where(np.abs(Dm - s_) < 1e-7, 0, np.where(Dm > s_, -1, 1)).astype(np.int64); np.fill_diagonal(G, 1); THR = 0
elif pool.startswith('latlens:'):
    # lens of a lattice threshold: points within sqrt s of the origin and of y (|y|^2 = s); S must contain 0 and y
    _, lat, s_, ys = pool.split(':'); s_ = int(s_); y = np.array([int(x) for x in ys.split(',')]); R = int(np.floor(np.sqrt(s_))) + 1; P = []
    dim = 4 if lat in ('A4', 'A4s') else (8 if lat == 'E8' else int(lat[1:]))
    # vectorised enumeration (dim 8: 7^8 grid points), coordinates as int16
    ax = np.arange(-R, R + 1, dtype=np.int16); W = np.zeros((1, 0), np.int16)
    for d_ in range(dim):
        W = np.hstack([np.repeat(W, len(ax), 0), np.tile(ax, len(W))[:, None]])
        if d_ >= 1:   # prune partial norms
            W = W[(W.astype(np.int32) ** 2).sum(1) <= s_]
    if lat in ('A4', 'A4s'): W = np.hstack([W, -W.sum(1, keepdims=True)])
    Wi = W.astype(np.int64)
    ok = ((Wi * Wi).sum(1) <= s_) & (((Wi - y) ** 2).sum(1) <= s_)
    if lat[0] == 'D': ok &= Wi.sum(1) % 2 == 0
    if lat == 'A4s': ok &= np.all(Wi % 5 == (Wi[:, :1] % 5), axis=1)
    if lat == 'E8': ok &= (np.all(Wi % 2 == 0, axis=1) | np.all(Wi % 2 == 1, axis=1)) & (Wi.sum(1) % 4 == 0)
    V = Wi[ok]; Gm = V @ V.T; nr = np.diag(Gm); G = -(nr[:, None] + nr[None, :] - 2 * Gm); THR = -s_
    FORCE0 = [int(np.flatnonzero((V == 0).all(1))[0]), int(np.flatnonzero((V == y).all(1))[0])]
    import os as _os2
    if _os2.environ.get('SUBZ') is not None:
        # sub-lens: z = the first neighbour of 0 in S other than y (index order of the lens); S avoids earlier neighbours of 0
        o, yi = FORCE0; nb0 = [j for j in np.flatnonzero(G[o] == THR) if j != yi]; zi = nb0[int(_os2.environ['SUBZ'])]
        earlier = set(nb0[:int(_os2.environ['SUBZ'])])
        keep = np.array([j for j in range(len(V)) if G[zi, j] >= THR and j not in earlier]); V = V[keep]; G = G[np.ix_(keep, keep)]
        FORCE0 = [int(np.flatnonzero(keep == o)[0]), int(np.flatnonzero(keep == yi)[0]), int(np.flatnonzero(keep == zi)[0])]
elif pool.startswith('lat:'):
    # lattice subsets of squared diameter s: WLOG (translation) containing the origin, inside B(0, sqrt s); G = -D, THR = -s
    _, lat, s_ = pool.split(':'); s_ = int(s_); R = int(np.floor(np.sqrt(s_))) + 1; P = []
    for v in itertools.product(range(-R, R + 1), repeat=4):
        w = v if lat in ('Z4', 'D4') else (*v, -sum(v))
        if lat == 'D4' and sum(v) % 2: continue
        if lat == 'A4s' and len({x % 5 for x in w}) != 1: continue
        if sum(x * x for x in w) <= s_: P.append(w)
    V = np.array(P, np.int64); Gm = V @ V.T; nr = np.diag(Gm); G = -(nr[:, None] + nr[None, :] - 2 * Gm); THR = -s_
    FORCE0 = [int(np.flatnonzero((V == 0).all(1))[0])]
elif ':' in pool and not pool.startswith('tri120'):
    kind, vec = pool.split(':'); v = [int(x) for x in vec.split(',')]
    V = orbit(v, 'all' if kind[0] == 'b' else ('even' if kind[0] == 'd' else 'none')); G = V @ V.T
elif pool.startswith('z'):
    n, m = map(int, pool[1:].split('_')); V = zpool(n, m); G = V @ V.T
elif pool.startswith('d'):
    n = int(pool[1:]); V = []
    for i in range(n):
        for j in range(i + 1, n):
            for si in (1, -1):
                for sj in (1, -1):
                    v = [0] * n; v[i] = si; v[j] = sj; V.append(v)
    V = np.array(V, np.int64); G = V @ V.T
elif pool.startswith('o'):
    # o<m>_<r>_<A>_<B>: first m coordinates in 0..A (inside the orthant of an orthogonal m-clique), last r in -B..B
    from math import gcd
    from functools import reduce
    m_, r_, A_, B_ = map(int, pool[1:].split('_'))
    V = [v for v in itertools.product(*([range(0, A_ + 1)] * m_ + [range(-B_, B_ + 1)] * r_)) if any(v) and reduce(gcd, [abs(x) for x in v]) == 1]
    V = np.array(V, np.int64); G = V @ V.T
elif pool.startswith('tri120'):
    # 120-degree spherical configuration in R^4 around an equilateral triple a1, a2, a3 (plane Pi) with the orthogonal plane P:
    # points u + p, u on the triangle conv(a_i) (edge parameters SV, interior barycentric grid of step 1/IG), |p|^2 = 1 - |u|^2,
    # p-directions multiples of 360/NPHI degrees.  Relation coded as G: -1 incompatible (<x,y> < -1/2), 0 diametral, 1 otherwise.
    _, nphi, svals, ig = pool.split(':'); nphi = int(nphi); svals = [float(x) for x in svals.split(',')]; ig = int(ig)
    A = np.array([[1, 0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])
    pts = [np.r_[A[i], 0, 0] for i in range(3)]
    bary = set()
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        for sv in svals:
            b = [0.0] * 3; b[j] = 1 - sv; b[k] = sv; bary.add(tuple(round(x, 12) for x in b))
    for a1 in range(1, ig):
        for a2 in range(1, ig - a1):
            bary.add((a1 / ig, a2 / ig, 1 - a1 / ig - a2 / ig))
    for b in sorted(bary):
        u = np.array(b) @ A; r2 = 1 - u @ u
        if r2 <= 1e-12: continue
        for t in range(nphi):
            ph = 2 * np.pi * t / nphi; pts.append(np.r_[u, np.sqrt(r2) * np.cos(ph), np.sqrt(r2) * np.sin(ph)])
    V = np.array(pts); Gf = V @ V.T
    G = np.where(np.abs(Gf + 0.5) < 1e-9, 0, np.where(Gf < -0.5, -1, 1)).astype(np.int64); np.fill_diagonal(G, 1)
elif pool in ('e8', 'e7', 'e6', 'e8s2'):
    # E8 lattice vectors scaled by 2 (integer coordinates; even or odd coordinates, coordinate sum = 0 mod 4)
    n2 = 16 if pool == 'e8s2' else 8
    V = []
    for v in itertools.product(range(-4, 5), repeat=8):
        if sum(x * x for x in v) != n2: continue
        if (all(x % 2 == 0 for x in v) or all(x % 2 for x in v)) and sum(v) % 4 == 0: V.append(v)
    V = np.array(V, np.int64)
    if pool == 'e7':
        r = V[0]; V = V[(V @ r) == 0]
    elif pool == 'e6':
        r = V[0]; s_ = next(v for v in V if int(v @ r) == -int(r @ r) // 2); V = V[((V @ r) == 0) & ((V @ s_) == 0)]
    G = V @ V.T
else:
    raise SystemExit('unknown pool')
import os as _os
if _os.environ.get('LENSY') is not None:
    # lens of a vertex-transitive pool: WLOG S contains vertex 0 and its diametral neighbour y; keep points compatible with both
    yy = int(_os.environ['LENSY']); assert G[0, yy] == THR
    keep = np.flatnonzero((G[0] >= THR) & (G[yy] >= THR)); V = V[keep]; G = G[np.ix_(keep, keep)]
    FORCE0 = [int(np.flatnonzero(keep == 0)[0]), int(np.flatnonzero(keep == yy)[0])]
N = len(V); nrm = np.diag(G)
# clique pruning (sound): in a (K+1)-critical S every vertex has >= K neighbours in S, pairwise compatible (S is
# non-obtuse); drop v when its THR-neighbourhood in the current pool has no compatible K-set; iterate to a fixpoint
if os.environ.get('PRUNE', '1') == '1' and K >= 3:
    from pysat.card import CardEnc as _CE, EncType as _ET
    alive = np.ones(N, bool); changed = True; t_pr = time.time()
    while changed:
        changed = False
        for v in np.flatnonzero(alive):
            Nv = np.flatnonzero(alive & (G[v] == THR)); Nv = Nv[Nv != v]
            ok = len(Nv) >= K
            if ok:
                sub = G[np.ix_(Nv, Nv)] < THR; ii, jj = np.nonzero(np.triu(sub, 1))
                if len(ii):
                    sv = Cadical153()
                    for i_, j_ in zip(ii.tolist(), jj.tolist()): sv.add_clause([-(i_ + 1), -(j_ + 1)])
                    enc = _CE.atleast(lits=list(range(1, len(Nv) + 1)), bound=K, top_id=len(Nv), encoding=_ET.seqcounter)
                    for cl in enc.clauses: sv.add_clause(cl)
                    ok = sv.solve(); sv.delete()
            if not ok: alive[v] = False; changed = True
    keep = np.flatnonzero(alive)
    print(json.dumps({'prune': int(N), 'kept': int(len(keep)), 's': round(time.time() - t_pr, 1)}), flush=True)
    if FORCE0 is not None and not all(alive[f] for f in FORCE0): keep = keep[:0]
    if FORCE0 is not None and len(keep): FORCE0 = [int(np.flatnonzero(keep == f)[0]) for f in FORCE0]
    if len(keep) == 0:
        print(json.dumps({'result': 'NONE', 'iters': 0, 'best_S': 0, 's': 0.0, 'pruned': 'all'})); sys.exit()
    V = V[keep]; G = G[np.ix_(keep, keep)]; N = len(V); nrm = np.diag(G)
def pairs(mask_fn):
    out = []
    for a in range(0, N if 'N' in dir() else len(G), 512):
        ii, jj = np.nonzero(mask_fn(G[a:a + 512])); k = jj > ii + a; out.append(np.c_[ii[k] + a, jj[k]].astype(np.int32))
    return np.concatenate(out) if out else np.zeros((0, 2), np.int32)
neg = pairs(lambda B: B < THR); orth = pairs(lambda B: B == THR)
print(json.dumps({'pool': pool, 'K': K, 'THR': THR, 'N': N, 'neg_pairs': len(neg), 'orth_pairs': len(orth)}), flush=True)
s1 = Cadical153(); nv = N
for a, b in neg.tolist(): s1.add_clause([-(a + 1), -(b + 1)])
del neg
eid = {}
if FORCE0 is not None:
    for f0 in FORCE0: s1.add_clause([f0 + 1])
for t, (a, b) in enumerate(orth.tolist()):
    e = N + 1 + t; s1.add_clause([-e, a + 1]); s1.add_clause([-e, b + 1])
adj = [[] for _ in range(N)]
for a, b in orth.tolist(): adj[a].append(b); adj[b].append(a)
# a (K+1)-critical subgraph has minimum degree >= K: every chosen vertex needs >= K chosen neighbours (pysat seqcounter);
# skipped when the encoding would be large (memory cap), keeping only the trivial units for vertices of pool degree < K.
from pysat.card import CardEnc, EncType
top = N + len(orth); nmd = 0
est = sum(len(a_) * max(1, len(a_) - K) for a_ in adj); USE_MD = est <= int(os.environ.get('MDCAP', '1100000'))
for v in range(N):
    if len(adj[v]) < K: s1.add_clause([-(v + 1)]); continue
    if not USE_MD: continue
    enc = CardEnc.atleast(lits=[u + 1 for u in adj[v]], bound=K, top_id=top, encoding=EncType.seqcounter)
    top = max(top, enc.nv)
    for cl in enc.clauses: s1.add_clause([-(v + 1)] + cl); nmd += 1
nfree = 0
if FREE >= 3:
    aset = [set(x) for x in adj]
    def ext(cl, cand):
        global nfree
        if nfree >= 300000: return   # forbidding cliques is optional pruning; cap the enumeration
        if len(cl) == FREE:
            s1.add_clause([-(v + 1) for v in cl]); nfree += 1; return
        for w in sorted(cand):
            if w > cl[-1]: ext(cl + [w], cand & aset[w])
    for v in range(N): ext([v], aset[v])
print(json.dumps({'forbidden_cliques': nfree}), flush=True)
def kcolour(S):
    idx = {v: i for i, v in enumerate(S)}; s2 = Cadical153()
    S = [int(v) for v in S]
    for i in range(len(S)): s2.add_clause([K * i + c + 1 for c in range(K)])
    E = [(idx[a], idx[b]) for a in S for b in adj[a] if b in idx and idx[a] < idx[b]]
    for i, j in E:
        for c in range(K): s2.add_clause([-(K * i + c + 1), -(K * j + c + 1)])
    if E: s2.add_clause([K * E[0][0] + 1])
    ok = s2.solve(); col = None
    if ok:
        mdl = s2.get_model(); col = {S[i]: next(c for c in range(K) if mdl[K * i + c] > 0) for i in range(len(S))}
    s2.delete(); return ok, col, len(E)
def extend(col):
    c = -np.ones(N, np.int64)
    for v, k in col.items(): c[v] = k
    order = rng.permutation(N)
    for v in order:
        if c[v] >= 0: continue
        cnt = np.zeros(K)
        for w in adj[v]:
            if c[w] >= 0: cnt[c[w]] += 1
        c[v] = int(np.argmin(cnt + 0.01 * rng.random(K)))
    return c
UO = orth[:, 0].astype(np.int32); VO = orth[:, 1].astype(np.int32)
def tabu_extend(col, S):
    c0 = extend(col); fr = np.zeros(N, np.int32); fr[list(S)] = 1
    if len(UO) == 0: return c0
    c, conf = colour_tabu(N, UO, VO, K, iters=30000, seed=int(rng.integers(1 << 30)), init=c0.astype(np.int32), frozen=fr)
    return np.asarray(c, np.int64)
def add_colouring(c):
    cl = (N + 1 + np.flatnonzero(c[UO] == c[VO])).tolist()
    s1.add_clause(cl); return len(cl)
# seed colourings: random greedy
for r in range(5): add_colouring(tabu_extend({}, []))
t0 = time.time(); best = 0
for it in range(MAXIT):
    if not s1.solve():
        print(json.dumps({'result': 'NONE', 'iters': it, 'best_S': best, 's': round(time.time() - t0, 1)}), flush=True); break
    mdl = s1.get_model(); S = [v for v in range(N) if mdl[v] > 0]
    # lazy minimum-degree cuts (a (K+1)-critical subgraph has minimum degree >= K): v in S with < K neighbours in S
    Sset = set(S); cuts = 0
    for v in S:
        inS = [u for u in adj[v] if u in Sset]
        if len(inS) < K:
            s1.add_clause([-(v + 1)] + [u + 1 for u in adj[v] if u not in Sset]); cuts += 1
    if cuts: continue
    ok, col, ne = kcolour(S)
    if not ok:
        print(json.dumps({'result': 'FOUND', 'iters': it, 'S_size': len(S), 'edges': ne, 's': round(time.time() - t0, 1)}), flush=True)
        np.save((_paths_os.environ.get('RIEMANN_PATH_4D32C5281F', 'input-4d32c5281f-%s-%d-%d')) % (pool.replace(':', '_').replace(',', ''), K, THR), V[S]); break
    best = max(best, len(S)); add_colouring(tabu_extend(col, S))
    if it % 200 == 0: print(json.dumps({'it': it, 'S': len(S), 'edges': ne, 's': round(time.time() - t0, 1)}), flush=True)
else:
    print(json.dumps({'result': 'MAXIT', 'iters': MAXIT, 'best_S': best, 's': round(time.time() - t0, 1)}), flush=True)
