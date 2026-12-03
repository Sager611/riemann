#!/usr/bin/env python3
"""crit5: colouring certificates for verify.py (search only; verify.py re-checks everything exactly).
For the far graph G_T of the set: a proper colouring with few colours, and for every vertex v a proper 5-colouring
of G_T - v with all five colours on N(v); local search then tries to Kempe-lock all 10 colour pairs at v.
Usage: colour.py set.json out.json [seconds_per_vertex] [seed] [sample_size]
"""
import json, random, sys, time
from fractions import Fraction as F

def far_graph(path):
    with open(path) as fh:
        d = json.load(fh)
    P = [[F(s) for s in p] for p in d["points"]]
    T = F(d["T"]); T2 = T * T
    n = len(P)
    N = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2:
                N[i].add(j); N[j].add(i)
    return n, N

def dsatur(n, N, verts, pre, k, rng):
    """extend precolouring pre (dict) to verts with colours < k by DSATUR backtracking; None if impossible"""
    col = dict(pre)
    order = [u for u in verts if u not in col]
    sys.setrecursionlimit(10000)
    nodes = [0]
    def rec():
        nodes[0] += 1
        if nodes[0] > 200000:
            return False
        un = [u for u in order if u not in col]
        if not un:
            return True
        def sat(u):
            return len({col[w] for w in N[u] if w in col})
        u = max(un, key=lambda x: (sat(x), len(N[x]), rng.random()))
        used = {col[w] for w in N[u] if w in col}
        cs = [c for c in range(k) if c not in used]
        rng.shuffle(cs)
        for c in cs:
            col[u] = c
            if rec():
                return True
            del col[u]
        return False
    return col if rec() else None

def lock_count(n, N, col, v):
    cnt = 0
    nbr = N[v]
    for a in range(5):
        for b in range(a + 1, 5):
            verts = {i for i in col if col[i] in (a, b)}
            seen = set(); lock = False
            for s in verts:
                if s in seen:
                    continue
                comp = {s}; stack = [s]; seen.add(s)
                while stack:
                    x = stack.pop()
                    for y in N[x]:
                        if y in verts and y not in seen:
                            seen.add(y); comp.add(y); stack.append(y)
                cs = {col[j] for j in comp & nbr}
                if a in cs and b in cs:
                    lock = True; break
            cnt += lock
    return cnt

def full5(col, N, v):
    return {col[j] for j in N[v]} == set(range(5))

def improve(n, N, col, v, secs, rng):
    best = lock_count(n, N, col, v)
    t0 = time.time()
    verts = [i for i in range(n) if i != v]
    while best < 10 and time.time() - t0 < secs:
        new = dict(col)
        if rng.random() < 0.5:
            u = rng.choice(verts)
            used = {new[w] for w in N[u] if w != v}
            cs = [c for c in range(5) if c not in used and c != new[u]]
            if not cs:
                continue
            new[u] = rng.choice(cs)
        else:
            u = rng.choice(verts)
            a = new[u]; b = rng.choice([c for c in range(5) if c != a])
            comp = {u}; stack = [u]
            while stack:
                x = stack.pop()
                for y in N[x]:
                    if y != v and y not in comp and new[y] in (a, b):
                        comp.add(y); stack.append(y)
            for x in comp:
                new[x] = b if new[x] == a else a
        if not full5(new, N, v):
            continue
        c = lock_count(n, N, new, v)
        if c >= best:
            col, best = new, c
    return col, best

def main():
    path, out = sys.argv[1], sys.argv[2]
    secs = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    n, N = far_graph(path)
    allv = list(range(n))
    base = None
    for k in range(1, 6):
        base = dsatur(n, N, allv, {}, k, rng)
        if base is not None:
            break
    cert = {"colouring": [base[i] for i in range(n)], "blocking": {}}
    locked = 0
    t0 = time.time()
    vlist = list(range(n))
    if len(sys.argv) > 5:
        rng2 = random.Random(7); vlist = sorted(rng2.sample(vlist, min(n, int(sys.argv[5]))))
    for v in vlist:
        col = None
        for attempt in range(50):
            nb = list(N[v]); rng.shuffle(nb)
            pre = {nb[i]: i for i in range(5)}
            if any(b in N[a] and pre[a] == pre[b] for a in pre for b in pre):
                continue
            col = dsatur(n, N, [i for i in range(n) if i != v], pre, 5, rng)
            if col is not None:
                break
        if col is None:
            print("no blocking colouring found for", v)
            cert["blocking"][str(v)] = None
            continue
        col, best = improve(n, N, col, v, secs, rng)
        locked += best == 10
        cert["blocking"][str(v)] = [None if i == v else col[i] for i in range(n)]
    print("base colours", len(set(base.values())), "fully Kempe-locked", locked, "/", len(vlist), "time", round(time.time() - t0, 1))
    with open(out, "w") as fh:
        json.dump(cert, fh)

if __name__ == "__main__":
    main()


