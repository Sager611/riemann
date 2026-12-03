#!/usr/bin/env python3
"""crit5: R1-R5 peeling. Repeatedly: R1-R3 core (degree <= 4, nested pair, non-Gallai degree-5 induced component); then for each
remaining vertex run the exact single-swap Kempe SAT test (kempe_sat encoding, full path length); remove the first UNSAT
(Kempe-reducible) vertex and repeat. Ends with an empty set (everything reduced by R1-R5) or a set where every vertex has a
locked colouring (models saved: a certificate that R1-R5 are all absent on that induced subset; check with ksat_check.py).
Usage: kpeel.py set.json T [--sub subset.json] [--out models.json] [--order k]
"""
import json, sys, itertools, time
from fractions import Fraction as F
from pysat.solvers import Cadical153
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from cores import core_gallai

def locked(adj, vi, verts, maxlen=None, cnf_out=None):
    """exact (maxlen=None): is there a proper 5-colouring of G[verts] - vi with five colours on N(vi) and all ten pairs locked?
    Reachability layers R[x,t]: R[x,0] -> x in N(vi) and colour a; R[x,t] -> colour of x in {a,b}; R[x,t] -> R[x,t-1] or
    OR_{y ~ x, y != vi} R[y,t-1]; lock(a,b): some b-coloured y in N(vi) with R[y,L-1]. Clauses go straight into CaDiCaL."""
    others = sorted(x for x in verts if x != vi)
    Nv = sorted(adj[vi] & verts)
    if len(Nv) < 5:
        return False, None
    nv = [0]
    def new():
        nv[0] += 1
        return nv[0]
    s = Cadical153()
    out = [] if cnf_out else None
    cls = [0]
    def add(c):
        s.add_clause(c); cls[0] += 1
        if out is not None:
            out.append(" ".join(map(str, c)) + " 0")
    col = {(x, c): new() for x in others for c in range(5)}
    for x in others:
        add([col[x, c] for c in range(5)])
        for c in range(5):
            for d in range(c + 1, 5):
                add([-col[x, c], -col[x, d]])
        for y in adj[x] & verts:
            if y != vi and y > x:
                for c in range(5):
                    add([-col[x, c], -col[y, c]])
    for c in range(5):
        add([col[x, c] for x in Nv])
    L = len(others) if maxlen is None else min(maxlen, len(others))
    nb = {x: [y for y in adj[x] & verts if y != vi] for x in others}
    for a, b in itertools.combinations(range(5), 2):
        prev = {}
        for x in others:
            z = new(); prev[x] = z
            if x in adj[vi]:
                add([-z, col[x, a]])
            else:
                add([-z])
        for t in range(1, L):
            cur = {}
            for x in others:
                z = new(); cur[x] = z
                add([-z, col[x, a], col[x, b]])
                add([-z, prev[x]] + [prev[y] for y in nb[x]])
            prev = cur
        ends = []
        for x in Nv:
            e = new()
            add([-e, col[x, b]]); add([-e, prev[x]])
            ends.append(e)
        add(ends)
    if out is not None:
        with open(cnf_out, "w") as fh:
            fh.write("c crit5 Kempe lock test v=%d |Y|=%d\np cnf %d %d\n" % (vi, len(verts), nv[0], cls[0]))
            fh.write("\n".join(out) + "\n")
    res = s.solve()
    model = None
    if res:
        m = set(l for l in s.get_model() if l > 0)
        model = {x: next(c for c in range(5) if col[x, c] in m) for x in others}
    s.delete()
    return res, model

def main():
    path, Ts = sys.argv[1], sys.argv[2]
    D = json.load(open(path))
    P = [[F(t) for t in p] for p in D["points"]]
    n = len(P)
    S = json.load(open(sys.argv[sys.argv.index("--sub") + 1]))["indices"] if "--sub" in sys.argv else list(range(n))
    T2 = F(Ts) ** 2
    Ss = set(S)
    adj = {i: frozenset(j for j in S if j != i and sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2) for i in S}
    Nfull = [adj.get(i, frozenset()) for i in range(n)]
    t0 = time.time()
    alive = core_gallai(n, Nfull) & Ss
    removed_k = []
    models = {}
    while alive:
        Nsub = [frozenset(Nfull[i] & alive) if i in alive else frozenset() for i in range(n)]
        alive = core_gallai(n, Nsub) & alive
        if not alive:
            break
        hit = None
        models = {}
        for v in sorted(alive):
            ok, m = locked(adj, v, alive)
            if not ok:
                hit = v; break
            models[v] = m
        if hit is None:
            break
        removed_k.append(hit)
        if "--dump" in sys.argv:
            dd = sys.argv[sys.argv.index("--dump") + 1]
            locked(adj, hit, alive, cnf_out="%s/kempe_%d_%d.cnf" % (dd, len(removed_k), hit))
            json.dump({"step": len(removed_k), "v": hit, "Y": sorted(alive)}, open("%s/kempe_%d_%d.json" % (dd, len(removed_k), hit), "w"))
        alive = alive - {hit}
        print("  Kempe-reducible:", hit, " remaining", len(alive), " elapsed", round(time.time() - t0), flush=True)
    print("T", Ts, "start", len(S), "Kempe removals", len(removed_k), "final", len(alive), "time", round(time.time() - t0), flush=True)
    if alive:
        print("LOCK-EVERYTHING induced subset of size", len(alive), "(every vertex has a locked colouring)")
        if "--out" in sys.argv:
            json.dump({"indices": sorted(alive), "T": Ts, "models": {str(v): {str(k): c for k, c in models[v].items()} for v in alive}},
                      open(sys.argv[sys.argv.index("--out") + 1], "w"))
    else:
        print("EMPTY: R1-R5 reduce the whole set at this T")

if __name__ == "__main__":
    main()
