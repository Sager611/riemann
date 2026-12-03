#!/usr/bin/env python3
"""crit5: search a lock-everything induced subset with bounded-length SAT locks (sound for locks: a found colouring is checked
solver-free by klock_check.py). Loop: R1-R3 core; for each v find a locked colouring with Kempe paths of length <= L; drop the
vertices without one (no claim about them), re-core, repeat until every vertex is locked (certificate) or the set is empty.
Usage: klock_search.py full.json T core_sub.json L out.json [time_limit_s]"""
import json, sys, time
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from kpeel import locked
from cores import core_gallai

def main():
    path, Ts, subp, L, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
    tl = float(sys.argv[6]) if len(sys.argv) > 6 else 3000
    D = json.load(open(path)); P = [[F(t) for t in p] for p in D["points"]]; n = len(P)
    S = json.load(open(subp))["indices"]; T2 = F(Ts) ** 2
    adj = {i: frozenset(j for j in S if j != i and sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) > T2) for i in S}
    Nfull = [adj.get(i, frozenset()) for i in range(n)]
    alive = core_gallai(n, Nfull) & set(S)
    t0 = time.time(); rnd = 0
    while alive and time.time() - t0 < tl:
        rnd += 1
        models = {}; bad = []
        for v in sorted(alive):
            ok, m = locked(adj, v, alive, maxlen=L)
            if ok:
                models[v] = m
            else:
                bad.append(v)
            if time.time() - t0 > tl:
                break
        print("round", rnd, "|Y|", len(alive), "locked", len(models), "no bounded lock", len(bad), "elapsed", round(time.time() - t0), flush=True)
        if not bad and len(models) == len(alive):
            json.dump({"indices": sorted(alive), "T": Ts, "maxlen": L,
                       "models": {str(v): {str(k): c for k, c in models[v].items()} for v in alive}}, open(out, "w"))
            print("LOCK-EVERYTHING subset of size", len(alive), "written to", out, flush=True)
            return
        alive -= set(bad)
        Nsub = [frozenset(Nfull[i] & alive) if i in alive else frozenset() for i in range(n)]
        alive = core_gallai(n, Nsub) & alive
    print("ended: |Y|", len(alive), "elapsed", round(time.time() - t0), flush=True)

if __name__ == "__main__":
    main()
