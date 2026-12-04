#!/usr/bin/env python3
"""[edm6 copy of agents/graph/code/k4_sat3.py + Kupavskii–Polyanskii constraints (KP, arXiv:1402.3694): any two K4's of a
diameter graph in R^4 share >= 2 vertices (binary clauses on the k-variables), and Schur: at most N K4's.]
CEGAR SAT search for N-point sets in R^4 with alpha <= 3 that contain a K4 and no K5 (the counting route after K4F).
Encoded (all labellings): alpha <= 3; K5-free; {0,1,2,3} a K4; deg >= N - 11 (Theorem A); Lambda' links: co-matching
4-sets have <= 1 common neighbour, co-matching 3-sets' links have <= 1 edge, pair links have no 4 vertices with >= 5 edges;
vertex links (on S^3, Kupavskii): no two vertex-disjoint odd cycles of lengths (3,3), (3,5), (5,5); symmetry breaking:
rows of consecutive vertices inside {0..3} and inside {4..N-1} lex-ordered (sound: the lex-largest labelling (edge string, row-major) with the K4 on
{0..3} satisfies it).  Each model is screened exactly by comatch_screen.py (all of Lemma Lambda' at n = 4); a violated
labelled structure is blocked and the search continues.  Survivors (models passing the exact screen) go to OUT.
Usage: k4_sat3.py N MAXITER OUT.jsonl"""
import sys, json, itertools, time, runpy, os
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
t0 = time.time()
N, MAXITER, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
argv0 = sys.argv; sys.argv = ['cms', '/dev/null', '4', '/dev/null', '--first']
CMS = runpy.run_path(os.path.join(here, 'comatch_screen.py')); sys.argv = argv0
screen, bipartite, sub_adj = CMS['screen'], CMS['bipartite'], CMS['sub_adj']
pool = IDPool(); cl = []
e = lambda a, b: pool.id(('e', min(a, b), max(a, b)))
V = range(N)
for Q in itertools.combinations(V, 4): cl.append([e(a, b) for a, b in itertools.combinations(Q, 2)])
for Q in itertools.combinations(V, 5): cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)])
for a, b in itertools.combinations(range(4), 2): cl.append([e(a, b)])
for v in V: cl.extend(CardEnc.atleast(lits=[e(v, u) for u in V if u != v], bound=N - 11, vpool=pool, encoding=EncType.seqcounter).clauses)
def mvar(Q, x):
    key = ('m', Q, x)
    if key not in pool.obj2id: cl.append([-e(x, q) for q in Q] + [pool.id(key)])
    return pool.id(key)
for Q in itertools.combinations(V, 4):
    a, b, c, d = Q; outs = [x for x in V if x not in Q]
    for (p1, p2) in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
        pat = [pr for pr in itertools.combinations(Q, 2) if set(pr) != set(p1) and set(pr) != set(p2)]
        for u, w in itertools.combinations(outs, 2):
            cl.append([-e(*pr) for pr in pat] + [-e(u, q) for q in Q] + [-e(w, q) for q in Q])
for Q in itertools.combinations(V, 3):
    outs = [x for x in V if x not in Q]; co = pool.id(('co3', Q)); a, b, c = Q
    for pat in (((a, b), (b, c)), ((a, b), (a, c)), ((a, c), (b, c))): cl.append([-e(*pr) for pr in pat] + [co])
    fl = []
    for x, y in itertools.combinations(outs, 2):
        f = pool.id(('f3', Q, x, y)); cl.append([-mvar(Q, x), -mvar(Q, y), -e(x, y), f]); fl.append(f)
    for c_ in CardEnc.atmost(lits=fl, bound=1, vpool=pool, encoding=EncType.seqcounter).clauses: cl.append(c_ + [-co])
for P in itertools.combinations(V, 2):
    outs = [x for x in V if x not in P]
    for S in itertools.combinations(outs, 4):
        ms = [-mvar(P, x) for x in S]; prs = list(itertools.combinations(S, 2))
        for drop in range(6): cl.append(ms + [-e(*pr) for i, pr in enumerate(prs) if i != drop])
k = {}
for Q in itertools.combinations(V, 4):
    k[Q] = pool.id(('k', Q)); cl.append([-e(a, b) for a, b in itertools.combinations(Q, 2)] + [k[Q]])
# --- edm6: Kupavskii–Polyanskii (two K4's share >= 2 vertices) and Schur (#K4 <= N) ---
nkp = 0
KQ = list(k.keys())
for i, A in enumerate(KQ):
    sA = set(A)
    for B in KQ[i + 1:]:
        if len(sA & set(B)) <= 1: cl.append([-k[A], -k[B]]); nkp += 1
cl.extend(CardEnc.atmost(lits=[k[Q] for Q in KQ], bound=N, vpool=pool, encoding=EncType.seqcounter).clauses)
print(json.dumps({'stage': 'kp', 'kp_clauses': nkp}), flush=True)
x5 = {}
for v in V:
    others = [u for u in V if u != v]
    for S in itertools.combinations(others, 5):
        xv = pool.id(('x5', v, S)); x5[(v, S)] = xv
        s0 = S[0]
        for perm in itertools.permutations(S[1:]):
            if perm[0] > perm[-1]: continue
            cyc = (s0,) + perm
            cl.append([-e(cyc[i], cyc[(i + 1) % 5]) for i in range(5)] + [-e(v, u) for u in S] + [xv])
print(json.dumps({'stage': 'defs', 'vars': pool.top, 'clauses': len(cl), 'sec': round(time.time() - t0, 1)}), flush=True)
nb = 0
for v in V:
    others = [u for u in V if u != v]
    tris = list(itertools.combinations(others, 3)); fives = list(itertools.combinations(others, 5))
    for T1 in tris:
        kv1 = k[tuple(sorted((v,) + T1))]
        for T2 in tris:
            if T2 <= T1 or set(T1) & set(T2): continue
            cl.append([-kv1, -k[tuple(sorted((v,) + T2))]]); nb += 1
        for S in fives:
            if set(S) & set(T1): continue
            cl.append([-kv1, -x5[(v, S)]]); nb += 1
    for i, S1 in enumerate(fives):
        for S2 in fives[i + 1:]:
            if set(S1) & set(S2): continue
            cl.append([-x5[(v, S1)], -x5[(v, S2)]]); nb += 1
# symmetry breaking: rows i, i+1 (same block) lex-ordered: (e(i,k))_k >=lex (e(i+1,k))_k over k not in {i, i+1}
def lex_geq(A, B):
    eq = None
    for a_, b_ in zip(A, B):
        # if all previous equal then a_ >= b_  (i.e. not (not a_ and b_))
        cl.append(([-eq] if eq else []) + [a_, -b_])
        neq = pool.id(('lexeq', a_, b_, eq))
        # neq -> previous equal and a_ == b_
        if eq: cl.append([-neq, eq])
        cl.append([-neq, a_, -b_]); cl.append([-neq, -a_, b_])
        # previous equal and a_ == b_ -> neq
        cl.append(([-eq] if eq else []) + [-a_, -b_, neq]); cl.append(([-eq] if eq else []) + [a_, b_, neq])
        eq = neq
for blk in (range(0, 4), range(4, N)):
    for i in list(blk)[:-1]:
        ks = [kk for kk in V if kk not in (i, i + 1)]
        lex_geq([e(i, kk) for kk in ks], [e(i + 1, kk) for kk in ks])
print(json.dumps({'stage': 'all', 'vars': pool.top, 'clauses': len(cl), 'disjoint_cycle_clauses': nb, 'sec': round(time.time() - t0, 1)}), flush=True)
def odd_cycle(a, mask):
    # shortest odd cycle inside mask (BFS from each vertex), returns list of local indices
    best = None
    verts = [i for i in range(len(a)) if mask >> i & 1]
    for s in verts:
        dist = {s: 0}; par = {s: None}; order = [s]
        for x in order:
            m_ = a[x] & mask
            while m_:
                low = m_ & -m_; y = low.bit_length() - 1; m_ ^= low
                if y not in dist: dist[y] = dist[x] + 1; par[y] = x; order.append(y)
                elif dist[y] == dist[x]:
                    # odd cycle through s via x and y
                    px, py = [x], [y]
                    while par[px[-1]] is not None: px.append(par[px[-1]])
                    while par[py[-1]] is not None: py.append(par[py[-1]])
                    sx, sy = set(px), set(py)
                    # cut at the lowest common ancestor
                    lca = next(z for z in px if z in sy)
                    cyc = px[:px.index(lca) + 1] + list(reversed(py[:py.index(lca)]))
                    if best is None or len(cyc) < len(best): best = cyc
    return best
if '--dump' in sys.argv:
    # edm6: write the base CNF plus one blocking clause per survivor of an earlier run (SURV.jsonl) as DIMACS, for DRAT checking.
    SURV, CNF = sys.argv[sys.argv.index('--dump') + 1], sys.argv[sys.argv.index('--dump') + 2]
    blocks = []
    for line in open(SURV):
        Es = {tuple(e_) for e_ in json.loads(line)['edges']}
        blocks.append([-e(a, b) if (a, b) in Es else e(a, b) for a, b in itertools.combinations(V, 2)])
    with open(CNF, 'w') as fo:
        fo.write('p cnf %d %d\n' % (pool.top, len(cl) + len(blocks)))
        for c_ in cl: fo.write(' '.join(map(str, c_)) + ' 0\n')
        for c_ in blocks: fo.write(' '.join(map(str, c_)) + ' 0\n')
    print(json.dumps({'dump': CNF, 'vars': pool.top, 'clauses': len(cl), 'blocks': len(blocks)}), flush=True)
    sys.exit(0)
out = open(OUT, 'w'); it = 0; surv = 0; types = {}
with Solver(name='cadical153', bootstrap_with=cl) as s:
    del cl
    while it < MAXITER:
        if not s.solve():
            print(json.dumps({'status': 'UNSAT', 'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True); break
        mdl = set(l for l in s.get_model() if l > 0); it += 1
        E = [(a, b) for a, b in itertools.combinations(V, 2) if e(a, b) in mdl]
        adj = [0] * N
        for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
        viols, _ = screen(N, adj)
        if not viols:
            surv += 1; out.write(json.dumps({'nv': N, 'edges': E}) + '\n'); out.flush()
            s.add_clause([-e(a, b) if (a, b) in set(E) else e(a, b) for a, b in itertools.combinations(V, 2)])
            continue
        vv = viols[0]; K = vv['K']; typ = vv['type']; types[typ] = types.get(typ, 0) + 1
        Kedges = [e(a, b) for a, b in itertools.combinations(K, 2) if adj[a] >> b & 1]
        cn = (1 << N) - 1
        for q in K: cn &= adj[q]
        for q in K: cn &= ~(1 << q)
        a_, verts = sub_adj(adj, cn)
        if typ == 'D:two_disjoint_odd_cycles':
            S1 = sum(1 << verts.index(u) for u in vv['cert']); full = (1 << len(verts)) - 1
            C1 = odd_cycle(a_, S1); C2 = odd_cycle(a_, full ^ S1)
            W = [verts[i] for i in C1 + C2]
            lits = [-e(K[0], u) for u in W] + [-e(verts[C[i]], verts[C[(i + 1) % len(C)]]) for C in (C1, C2) for i in range(len(C))]
        else:
            W = vv['cert'] if isinstance(vv['cert'], list) else verts
            W = [u for u in W if isinstance(u, int)]
            lits = [-l for l in Kedges] + [-e(q, u) for q in K for u in W] + [-e(a, b) for a, b in itertools.combinations(W, 2) if adj[a] >> b & 1]
        s.add_clause(lits)
        if it % 50 == 0: print(json.dumps({'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
    else:
        print(json.dumps({'status': 'MAXITER', 'iter': it, 'survivors': surv, 'types': types, 'sec': round(time.time() - t0, 1)}), flush=True)
