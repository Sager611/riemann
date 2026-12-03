#!/usr/bin/env python3
"""crit5 exact verifier (independent of build.py). Fails closed (AssertionError / nonzero exit) on any violation.

Checks, all in exact rational arithmetic (fractions.Fraction, inputs are strings 'p/q'):
 A  admissibility in the Open5Fin domain at the centre o = 0:  all |x|^2 <= r, contacts on |x|^2 = r,
    all pairwise d^2 <= 1 and some d^2 = 1 (diam = 1), ContactRep 5 (affinely independent, weights > 0,
    recomputed), no ContactRep 3 and no ContactRep 4 among ALL sphere points (exhaustive over 3- and 4-subsets),
    3/10 <= r < 3/8 and r inside the open residual (0.3042, r_B) below 77/208 and 0.369.
 B  far graph G_T: edges d > T (MarginCol convention: col x = col y -> d <= T); no pair with d = T exactly.
 C  local reducibility: minimum degree, nested non-adjacent pairs N(u) <= N(v), iterated peeling core,
    vertices of degree <= 5 (Gallai / Erdos-Rubin-Taylor configurations live only there).
 D  optional colouring certificates (second argument): a proper colouring of G_T with <= 5 colours, and for
    every vertex v a proper 5-colouring of G_T - v with all five colours on N(v) (v not reducible), plus
    whether every one of the 10 colour pairs is Kempe-locked at v.
Usage: verify.py set.json [colour_cert.json] [--sub subset.json] [--diam-le-1]
  --sub: parts B-D on the induced far graph of the listed indices (a subset of an admissible set: hereditary form)
  --diam-le-1: accept max distance <= 1 (Open5Fin quantifies over diam F <= 1) instead of requiring a unit pair
"""
import json, sys
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

def check(cond, msg):
    """explicit check (survives python -O); fail closed"""
    if not cond:
        print("FAIL:", msg)
        sys.exit(2)

def reject_float(s):
    check(False, "float literal in json: " + s)

def frac(s):
    check(isinstance(s, str), "numbers must be strings p/q")
    x = F(s)
    return x

def low_components_are_gallai_trees(lowset, adj):
    """every connected component of the graph (lowset, adj) is a Gallai tree: each block complete or an odd cycle"""
    sys.setrecursionlimit(100000)
    idx = {}; lowpt = {}; st = []; c = [0]; good = [True]
    def dfs(u, parent):
        idx[u] = lowpt[u] = c[0]; c[0] += 1
        for w in adj[u]:
            if w == parent:
                continue
            if w not in idx:
                st.append((u, w)); dfs(w, u)
                lowpt[u] = min(lowpt[u], lowpt[w])
                if lowpt[w] >= idx[u]:
                    comp = []
                    while True:
                        e = st.pop(); comp.append(e)
                        if e == (u, w):
                            break
                    B = {x for e in comp for x in e}
                    ne = len(comp); nb = len(B)
                    if not (ne == nb * (nb - 1) // 2 or (ne == nb and nb % 2 == 1)):
                        good[0] = False
            elif idx[w] < idx[u]:
                st.append((u, w)); lowpt[u] = min(lowpt[u], idx[w])
    for u in lowset:
        if u not in idx:
            dfs(u, None)
    return good[0]

def solve_aff(Q):
    """columns (q_i, 1); return unique mu with sum mu_i q_i = 0, sum mu_i = 1, or None if the columns are dependent
    (affinely dependent points) or the system is inconsistent."""
    m = len(Q)
    rows = [[Q[c][i] for c in range(m)] + [F(0)] for i in range(4)] + [[F(1)] * m + [F(1)]]
    R = len(rows)
    piv_cols = []
    ri = 0
    for c in range(m):
        p = next((i for i in range(ri, R) if rows[i][c] != 0), None)
        if p is None:
            return None  # dependent columns: affinely dependent points
        rows[ri], rows[p] = rows[p], rows[ri]
        for i in range(R):
            if i != ri and rows[i][c] != 0:
                f = rows[i][c] / rows[ri][c]
                rows[i] = [rows[i][j] - f * rows[ri][j] for j in range(m + 1)]
        piv_cols.append(c)
        ri += 1
    for i in range(ri, R):
        if rows[i][m] != 0:
            return None  # inconsistent: o not in the affine hull
    return [rows[i][m] / rows[i][i] for i in range(m)]

def main():
    with open(sys.argv[1]) as fh:
        data = json.load(fh, parse_float=reject_float)
    r = frac(data["r"]); T = frac(data["T"]); T2 = T * T
    P = [[frac(s) for s in p] for p in data["points"]]
    n = len(P)
    check(n >= 5 and all(len(p) == 4 for p in P), "check failed")
    contacts = data["contacts"]
    check(len(contacts) == 5 and len(set(contacts)) == 5 and all(isinstance(c, int) and 0 <= c < n for c in contacts), "check failed")
    check(0 < T < 1, "check failed")
    # ---- A: admissibility ----
    nrm = [sum(x * x for x in p) for p in P]
    check(all(q <= r for q in nrm), "point outside the ball")
    check(all(nrm[c] == r for c in contacts), "contact not on the sphere")
    D2 = [[sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) for j in range(n)] for i in range(n)]
    mx = max(D2[i][j] for i in range(n) for j in range(i + 1, n))
    need_unit = "--diam-le-1" not in sys.argv
    check(mx == 1 if need_unit else mx <= 1, "diameter is not exactly 1" if need_unit else "a distance exceeds 1")
    nunit = sum(1 for i in range(n) for j in range(i + 1, n) if D2[i][j] == 1)
    lam = solve_aff([P[c] for c in contacts])
    check(lam is not None and all(x > 0 for x in lam) and sum(lam) == 1, "ContactRep 5 fails")
    given = [frac(s) for s in data["lambda"]]
    check(given == lam, "stored lambda differs from recomputed")
    sph = [i for i in range(n) if nrm[i] == r]
    sgn = [[(x > 0) - (x < 0) for x in P[i]] for i in range(n)]
    # group sphere points by sign vector; a subset whose sign multiset is one-signed in some coordinate
    # (pos without neg, or neg without pos) admits no positive combination equal to o = 0 (sign argument)
    groups = {}
    for i in sph:
        groups.setdefault(tuple(sgn[i]), []).append(i)
    pats = sorted(groups)
    nsurv = {3: 0, 4: 0}
    for m in (3, 4):
        for ms in combinations_with_replacement(pats, m):
            bal = all(any(p[k] > 0 for p in ms) == any(p[k] < 0 for p in ms) for k in range(4))
            if not bal:
                continue
            mult = {}
            for p in ms:
                mult[p] = mult.get(p, 0) + 1
            parts = [list(combinations(groups[p], c)) for p, c in mult.items()]
            for choice in product(*parts):
                S = [i for part in choice for i in part]
                nsurv[m] += 1
                mu = solve_aff([P[i] for i in S])
                check(not (mu is not None and all(x > 0 for x in mu)), "ContactRep %d found: %s" % (m, S))
    rB = F(3256431, 8695552)
    check(F(3, 10) <= r < F(3, 8) and F(3042, 10000) < r < rB and r <= F(77, 208) and r < F(369, 1000), "check failed")
    # ---- B: far graph on the vertex set V (all points, or a subset given by --sub) ----
    sub = None
    if "--sub" in sys.argv:
        sub = json.load(open(sys.argv[sys.argv.index("--sub") + 1]))
    V = list(range(n))
    if sub is not None:
        V = sub["indices"]
        check(all(isinstance(i, int) and 0 <= i < n for i in V) and len(set(V)) == len(V), "bad subset indices")
        if "points" in sub:
            check([[frac(t) for t in p] for p in sub["points"]] == [P[i] for i in V], "subset points differ from the set")
    check(all(D2[i][j] != T2 for i in V for j in V if i < j), "a pair at distance exactly T")
    Vs = set(V)
    N = {i: frozenset(j for j in V if j != i and D2[i][j] > T2) for i in V}
    deg = {i: len(N[i]) for i in V}
    # ---- C: local reducibility inside G_T[V] ----
    nested = [(u, v) for u in V for v in V if u != v and v not in N[u] and N[u] <= N[v]]
    alive = set(V)
    changed = True
    while changed:
        changed = False
        for u in sorted(alive):
            Nu = N[u] & alive
            if len(Nu) <= 4 or any(v != u and v not in Nu and Nu <= (N[v] & alive) for v in alive):
                alive.discard(u); changed = True
    low = [i for i in V if deg[i] <= 5]
    lowset = set(low)
    gallai_ok = all(deg[i] >= 5 for i in V) and low_components_are_gallai_trees(lowset, {u: N[u] & lowset for u in lowset})
    dl = sorted(deg.values())
    print("n =", n, " r =", r, " T =", T, " sphere points =", len(sph), " unit pairs =", nunit,
          " |V| =", len(V), "(subset)" if sub is not None else "(all points)")
    print("A: ball, sphere contacts, " + ("diam = 1" if need_unit else "diam <= 1") + ", ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 "
          "(exhaustive; subsets surviving sign pruning: 3 -> %d, 4 -> %d), residual radius: OK" % (nsurv[3], nsurv[4]))
    print("B: far edges =", sum(deg.values()) // 2, " min degree =", dl[0], " max degree =", dl[-1],
          " degree histogram =", sorted({d: dl.count(d) for d in set(dl)}.items()))
    print("C: nested non-adjacent pairs =", len(nested), " vertices of degree <= 5 =", len(low),
          " low components all Gallai trees =", gallai_ok, " peeling core size =", len(alive))
    ok = len(nested) == 0 and dl[0] >= 5 and gallai_ok and len(alive) == len(V)
    # ---- D: colouring certificates ----
    certfile = None
    for a in sys.argv[2:]:
        if a.endswith(".json") and (sub is None or a != sys.argv[sys.argv.index("--sub") + 1]):
            certfile = a
    if certfile is not None:
        with open(certfile) as fh:
            cert = json.load(fh)
        if "colouring" in cert:
            col = cert["colouring"]
            check(len(col) == len(V) and all(isinstance(c, int) and 0 <= c < 5 for c in col), "bad colouring")
            cmap = dict(zip(V, col))
            check(all(cmap[i] != cmap[j] for i in V for j in N[i]), "colouring not proper")
            print("D: proper colouring of G_T[V] with", len(set(col)), "colours")
        blk = cert.get("blocking", cert.get("certs"))
        locked_all = 0; nblk = 0
        for pos, v in enumerate(V):
            c = blk.get(str(pos), blk.get(str(v))) if "certs" in cert else blk.get(str(pos))
            check(c is not None and len(c) == len(V), "missing blocking colouring for vertex %d" % v)
            cm = dict(zip(V, c))
            check(cm[v] is None and all(isinstance(cm[i], int) and 0 <= cm[i] < 5 for i in V if i != v), "bad blocking colouring")
            check(all(cm[i] != cm[j] for i in V if i != v for j in N[i] if j != v), "blocking colouring not proper")
            check({cm[j] for j in N[v]} == set(range(5)), "N(v) misses a colour")
            nblk += 1
            lockedpairs = 0
            for a in range(5):
                for b in range(a + 1, 5):
                    verts = {i for i in V if i != v and cm[i] in (a, b)}
                    seen = set(); lock = False
                    for s0 in verts:
                        if s0 in seen:
                            continue
                        comp = {s0}; stack = [s0]; seen.add(s0)
                        while stack:
                            x = stack.pop()
                            for y in N[x]:
                                if y in verts and y not in seen:
                                    seen.add(y); comp.add(y); stack.append(y)
                        cols = {cm[j] for j in comp & N[v]}
                        if a in cols and b in cols:
                            lock = True; break
                    lockedpairs += lock
            locked_all += (lockedpairs == 10)
        print("D: blocking colourings checked for", nblk, "/", len(V), "vertices (proper 5-colouring of G_T[V] - v, all five "
              "colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at", locked_all, "/", nblk)
    print("VERDICT:", "NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)" if ok
          else "reducible configuration present in G_T[V]")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()





