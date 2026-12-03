#!/usr/bin/env python3
"""crit5: try to Kempe-lock EVERY vertex of a fixed induced subset (no removals): for each v, up to R restarts from fresh random
DSATUR 5-colourings, local search (kempe_core.search) for a proper 5-colouring of G_T(Y) - v with all five colours on N(v) and all
ten colour pairs locked. Writes a --sub file (full-set indices) and a certificate for verify.py when every vertex is locked.
Usage: kempe_all.py core.json T secs restarts seed out_sub.json out_cert.json
"""
import json, random, sys, time
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from colour import dsatur
from kempe_core import search

def main():
    path, Ts = sys.argv[1], sys.argv[2]
    secs, R, seed = float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    out_sub, out_cert = sys.argv[6], sys.argv[7]
    rng = random.Random(seed)
    D = json.load(open(path))
    P = [[F(s) for s in p] for p in D["points"]]
    T = F(Ts); T2 = T * T
    n = len(P)
    N = {i: set(j for j in range(n) if j != i and sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2) for i in range(n)}
    Y = list(range(n))
    certs = {}; bad = []
    t0 = time.time()
    todo = Y if len(sys.argv) <= 8 else [int(x) for x in sys.argv[8].split(",")]
    for v in todo:
        got = None
        for att in range(R):
            base = dsatur(n, N, Y, {}, 5, rng)
            if base is None:
                continue
            col, sc = search(n, N, base, v, secs, rng)
            if sc == 110:
                got = col; break
        if got is None:
            bad.append(v)
        else:
            certs[v] = got
    print("T", Ts, "|Y|", n, "locked", len(certs), "unlocked", len(bad), bad[:20], "time", round(time.time() - t0), flush=True)
    if not bad and todo == Y:
        json.dump({"indices": D["indices"], "points": D["points"], "note": "all vertices Kempe-locked; positions = blocking keys"},
                  open(out_sub, "w"))
        json.dump({"blocking": {str(v): [certs[v].get(i) for i in Y] for v in Y}}, open(out_cert, "w"))
        print("ALL LOCKED; wrote", out_sub, out_cert)

if __name__ == "__main__":
    main()


