#!/usr/bin/env python3
"""crit5: convert a low5/exact set to crit5 JSON (contacts first) and write its peeling core (deg <= 4, nesting,
non-Gallai low components) at threshold T as a separate points file for colour.py.
Usage: convert_core.py low5.json T out_full.json out_core.json
"""
import json, sys
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from cores import load, core_gallai

def main():
    src, Ts, out_full, out_core = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    R, P = load(src)
    n = len(P)
    T = F(Ts); T2 = T * T
    D2 = [[sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) for j in range(n)] for i in range(n)]
    N = [frozenset(j for j in range(n) if j != i and D2[i][j] > T2) for i in range(n)]
    A = sorted(core_gallai(n, N))
    # barycentric weights of the five contacts (exact): sum lam p = 0, sum lam = 1
    C = P[:5]
    m = [[C[c][i] for c in range(5)] + [F(0)] for i in range(4)] + [[F(1)] * 5 + [F(1)]]
    for col in range(5):
        piv = next(i for i in range(col, 5) if m[i][col] != 0)
        m[col], m[piv] = m[piv], m[col]
        for i in range(5):
            if i != col and m[i][col] != 0:
                f = m[i][col] / m[col][col]
                m[i] = [m[i][j] - f * m[col][j] for j in range(6)]
    lam = [m[i][5] / m[i][i] for i in range(5)]
    full = {"r": str(R), "T": Ts, "contacts": [0, 1, 2, 3, 4], "lambda": [str(x) for x in lam],
            "points": [[str(x) for x in p] for p in P], "core": A, "src": src}
    json.dump(full, open(out_full, "w"))
    json.dump({"r": str(R), "T": Ts, "points": [[str(x) for x in P[i]] for i in A], "core_of": src, "indices": A},
              open(out_core, "w"))
    print("n", n, "core", len(A), "lambda>0", all(x > 0 for x in lam))

if __name__ == "__main__":
    main()

