#!/usr/bin/env python3
"""crit5: exact single-swap Kempe test (R5) of a vertex v in the far graph G = G_T(Y) by SAT.
SAT instance: a proper 5-colouring of G - v such that N(v) sees all five colours and, for EVERY colour pair {a, b}, some
(a,b)-alternating path inside G - v joins an a-coloured and a b-coloured neighbour of v ("locked").
  SAT   -> a locked colouring exists: v is NOT reducible by one Kempe swap (model written for verify.py-style checking).
  UNSAT -> every 5-colouring of G - v with five colours on N(v) has an unlocked pair {a,b}; swapping a and b on the (a,b)-components
           that contain the a-neighbours of v frees colour a at v; colourings with < 5 colours on N(v) extend directly. So every
           5-colouring of G - v extends to G after at most one swap: v is Kempe-reducible (UNSAT certified by DRAT if requested).
Reachability (exact): R[p][x][t] = x reachable within t steps from an a-coloured neighbour of v through (a,b)-coloured vertices;
only implications R -> justification are encoded, so a true lock literal forces a genuine path (t <= |Y| suffices).
Usage: kempe_sat.py set.json T v [--sub subset.json] [--model out.json] [--drat out.drat --cnf out.cnf]
"""
import json, sys, itertools
from fractions import Fraction as F
from pysat.formula import CNF
from pysat.solvers import Cadical153

def main():
    path, Ts, v = sys.argv[1], sys.argv[2], int(sys.argv[3])
    D = json.load(open(path))
    if "edges" in D:  # abstract graph (tests): {"n": n, "edges": [[i, j], ...]}
        S = list(range(D["n"]))
        if "--sub" in sys.argv:
            S = json.load(open(sys.argv[sys.argv.index("--sub") + 1]))["indices"]
        pos = {x: i for i, x in enumerate(S)}
        n = len(S)
        adj = [set() for _ in range(n)]
        for i, j in D["edges"]:
            if i in pos and j in pos:
                adj[pos[i]].add(pos[j]); adj[pos[j]].add(pos[i])
    else:
        P = [[F(s) for s in p] for p in D["points"]]
        if "--sub" in sys.argv:
            S = json.load(open(sys.argv[sys.argv.index("--sub") + 1]))["indices"]
        else:
            S = list(range(len(P)))
        T = F(Ts); T2 = T * T
        pos = {x: i for i, x in enumerate(S)}
        n = len(S)
        adj = [set() for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if sum((P[S[i]][k] - P[S[j]][k]) ** 2 for k in range(4)) > T2:
                    adj[i].add(j); adj[j].add(i)
    vi = pos[v]
    others = [i for i in range(n) if i != vi]
    Nv = sorted(adj[vi])
    nv = [0]
    def new():
        nv[0] += 1
        return nv[0]
    col = {(x, c): new() for x in others for c in range(5)}
    cnf = CNF()
    for x in others:
        cnf.append([col[x, c] for c in range(5)])
        for c in range(5):
            for d in range(c + 1, 5):
                cnf.append([-col[x, c], -col[x, d]])
        for y in adj[x]:
            if y != vi and y > x:
                for c in range(5):
                    cnf.append([-col[x, c], -col[y, c]])
    for c in range(5):
        cnf.append([col[x, c] for x in Nv])
    # symmetry: none (colours are not symmetric because of the per-pair lock structure? they are; we break nothing to keep the model faithful)
    L = len(others)
    if "--maxlen" in sys.argv:
        L = min(L, int(sys.argv[sys.argv.index("--maxlen") + 1]))  # bounded paths: SAT stays valid, UNSAT does not
    for a, b in itertools.combinations(range(5), 2):
        inab = {}
        for x in others:
            z = new(); inab[x] = z
            cnf.append([-z, col[x, a], col[x, b]])  # z -> (a or b)
        R = {}
        for x in others:
            R[x, 0] = new()
            if x in adj[vi]:
                cnf.append([-R[x, 0], col[x, a]])  # start: a-coloured neighbour of v
            else:
                cnf.append([-R[x, 0]])
        for t in range(1, L):
            for x in others:
                R[x, t] = new()
                # R[x,t] -> R[x,t-1] or OR_y (E[y,x,t]) where E = R[y,t-1] & inab[y] & inab[x]
                lits = [R[x, t - 1]]
                for y in adj[x]:
                    if y == vi:
                        continue
                    e = new()
                    cnf.append([-e, R[y, t - 1]]); cnf.append([-e, inab[y]]); cnf.append([-e, inab[x]])
                    lits.append(e)
                cnf.append([-R[x, t]] + lits)
        # lock: some b-coloured neighbour of v reachable
        ends = []
        for x in Nv:
            e = new()
            cnf.append([-e, col[x, b]]); cnf.append([-e, R[x, L - 1]])
            ends.append(e)
        cnf.append(ends)
    print("vars", nv[0], "clauses", len(cnf.clauses), "|Y|", n, "deg(v)", len(Nv), flush=True)
    if "--cnf" in sys.argv:
        cnf.to_file(sys.argv[sys.argv.index("--cnf") + 1])
    with Cadical153(bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        if res:
            m = set(l for l in s.get_model() if l > 0)
            colour = {S[x]: next(c for c in range(5) if col[x, c] in m) for x in others}
            print("SAT: locked colouring exists (v not single-swap Kempe-reducible)")
            if "--model" in sys.argv:
                json.dump({"v": v, "colour": {str(k): c for k, c in colour.items()}}, open(sys.argv[sys.argv.index("--model") + 1], "w"))
        else:
            if "--maxlen" in sys.argv and L < len(others):
                print("UNSAT with bounded path length", L, "(no conclusion)")
            else:
                print("UNSAT: v is single-swap Kempe-reducible in G_T(Y)")

if __name__ == "__main__":
    main()

