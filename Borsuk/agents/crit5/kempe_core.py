#!/usr/bin/env python3
"""crit5: search a subset Y of a core on which EVERY vertex has a Kempe-locked blocking colouring.
Pass: for each v in Y search (colour.py routines) a proper 5-colouring of G_T(Y) - v with all five colours on N(v) and
all 10 colour pairs Kempe-locked at v; drop the vertices where none is found (search failure, NOT a reducibility proof),
re-peel (degree <= 4, nesting, non-Gallai low components) and repeat. Writes the final Y and its certificates.
Usage: kempe_core.py core.json T out.json secs_per_vertex total_secs seed
"""
import json, random, sys, time
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from colour import dsatur, lock_count

def score(n0, N, col, v):
    k = len({col[j] for j in N[v]})
    return (100 + lock_count(n0, N, col, v)) if k == 5 else 10 * k

def search(n0, N, base, v, secs, rng):
    col = {i: base[i] for i in base if i != v}
    cur = score(n0, N, col, v)
    verts = [i for i in col]
    t0 = time.time()
    while cur < 110 and time.time() - t0 < secs:
        new = dict(col)
        u = rng.choice(verts)
        if rng.random() < 0.3:
            used = {new[w] for w in N[u] if w != v}
            cs = [c for c in range(5) if c not in used and c != new[u]]
            if not cs:
                continue
            new[u] = rng.choice(cs)
        else:
            a = new[u]; b = rng.choice([c for c in range(5) if c != a])
            comp = {u}; stack = [u]
            while stack:
                x = stack.pop()
                for y in N[x]:
                    if y != v and y not in comp and new[y] in (a, b):
                        comp.add(y); stack.append(y)
            for x in comp:
                new[x] = b if new[x] == a else a
        sc = score(n0, N, new, v)
        if sc >= cur:
            col, cur = new, sc
    return col, cur
from cores import core_gallai

def main():
    path, Ts, out = sys.argv[1], sys.argv[2], sys.argv[3]
    secs, total, seed = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
    rng = random.Random(seed)
    D = json.load(open(path))
    P = [[F(s) for s in p] for p in D["points"]]
    T = F(Ts); T2 = T * T
    n0 = len(P)
    D2 = [[sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) for j in range(n0)] for i in range(n0)]
    Nfull = [frozenset(j for j in range(n0) if j != i and D2[i][j] > T2) for i in range(n0)]
    Y = sorted(core_gallai(n0, Nfull))
    t0 = time.time(); npass = 0
    while Y and time.time() - t0 < total:
        npass += 1
        Ys = set(Y)
        N = {i: set(Nfull[i] & Ys) for i in Y}
        certs = {}; bad = []
        base = None
        for k in (range(1, 6) if "--k5" not in sys.argv else [5]):
            base = dsatur(n0, N, list(Y), {}, k, rng)
            if base is not None:
                break
        if base is None:
            print("no 5-colouring found by DSATUR for Y", flush=True); break
        for v in Y:
            if time.time() - t0 > total:
                bad = None; break
            col, sc = search(n0, N, base, v, secs, rng)
            got = col if sc == 110 else None
            if got is None:
                bad.append(v)
            else:
                certs[v] = got
            if (len(certs) + len(bad)) % 25 == 0:
                print("  progress", len(certs) + len(bad), "/", len(Y), "unlocked so far", len(bad), "elapsed", round(time.time() - t0), flush=True)
        if bad is None:
            print("time limit inside pass", npass, flush=True); break
        print("pass", npass, "Y", len(Y), "unlocked", len(bad), "elapsed", round(time.time() - t0), flush=True)
        if not bad:
            json.dump({"T": Ts, "Y": Y, "certs": {str(v): [certs[v].get(i) for i in Y] for v in Y}}, open(out, "w"))
            print("ALL LOCKED: |Y| =", len(Y), flush=True)
            return
        Ys -= set(bad)
        sub = sorted(Ys)
        Nsub = [frozenset(Nfull[i] & Ys) if i in Ys else frozenset() for i in range(n0)]
        alive = core_gallai(n0, Nsub)
        Y = sorted(alive & Ys)
    print("stopped: Y", len(Y), flush=True)

if __name__ == "__main__":
    main()




