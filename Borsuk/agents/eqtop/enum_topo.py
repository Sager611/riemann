#!/usr/bin/env python3
"""Enumerate support complexes of a GSS shape (mode T of shapes_sat.py) and compute topology (agent eqtop).

  uv run --no-project --with python-sat python Borsuk/agents/eqtop/enum_topo.py --shape 0,1,2 [--cap 20000]

For the top-level complex K (facets = (n_k+1)-sets) of every solution: number of labeled solutions,
|Aut| of the first, Betti numbers over F2 and Q, and the cup-product pairing
<a u b, [K]> (a in H^p, b in H^(n-p), F2) with the facet cycle [K] = sum of facets.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from fractions import Fraction

from pysat.solvers import Cadical153

import shapes_sat as S


def closure(facets: list[frozenset[int]]) -> list[set[frozenset[int]]]:
    top = max(len(f) for f in facets)
    by_dim: list[set[frozenset[int]]] = [set() for _ in range(top)]
    for f in facets:
        for r in range(1, len(f) + 1):
            for c in itertools.combinations(sorted(f), r):
                by_dim[r - 1].add(frozenset(c))
    return by_dim


def rank_mod2(rows: list[int]) -> int:
    basis: dict[int, int] = {}
    r = 0
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                r += 1
                break
    return r


def rank_q(mat: list[list[int]]) -> int:
    m = [[Fraction(x) for x in row] for row in mat]
    rk, col = 0, 0
    ncol = len(m[0]) if m else 0
    while rk < len(m) and col < ncol:
        piv = next((i for i in range(rk, len(m)) if m[i][col] != 0), None)
        if piv is None:
            col += 1
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for i in range(len(m)):
            if i != rk and m[i][col] != 0:
                fac = m[i][col] / m[rk][col]
                m[i] = [a - fac * b for a, b in zip(m[i], m[rk])]
        rk += 1
        col += 1
    return rk


def topology(facets: list[frozenset[int]]) -> dict[str, object]:
    cells = [sorted(sorted(c) for c in layer) for layer in closure(facets)]
    idx = [{tuple(c): i for i, c in enumerate(layer)} for layer in cells]
    n = len(cells) - 1
    # boundary d_p : C_p -> C_{p-1} as rows indexed by p-cells (bitmask over (p-1)-cells), mod 2 and signed
    b2: list[int] = [0]
    bq: list[int] = [0]
    for p in range(1, n + 1):
        rows2 = []
        rowsq = []
        for c in cells[p]:
            mask = 0
            row = [0] * len(cells[p - 1])
            for k in range(len(c)):
                j = idx[p - 1][tuple(c[:k] + c[k + 1:])]
                mask |= 1 << j
                row[j] = (-1) ** k
            rows2.append(mask)
            rowsq.append(row)
        b2.append(rank_mod2(rows2))
        bq.append(rank_q(rowsq) if len(rowsq) * max(1, len(cells[p - 1])) <= 400000 else -1)
    betti2 = [len(cells[p]) - b2[p] - (b2[p + 1] if p + 1 <= n else 0) for p in range(n + 1)]
    bettiq = [len(cells[p]) - bq[p] - (bq[p + 1] if p + 1 <= n else 0) if bq[p] >= 0 and (p + 1 > n or bq[p + 1] >= 0) else -1
              for p in range(n + 1)]
    # cohomology mod 2: cocycles of degree p as bitmasks over p-cells; coboundary of (p-1)-cell
    def cobound(p: int) -> list[int]:
        out = []
        for j, c in enumerate(cells[p - 1]):
            mask = 0
            for i, cc in enumerate(cells[p]):
                if set(c) <= set(cc):
                    mask |= 1 << i
            out.append(mask)
        return out

    def null_space_mod2(rows: list[int], ncols: int) -> list[int]:
        # rows: images of basis vectors e_i (i over domain), find kernel vectors (as bitmask over domain)
        aug = [(r, 1 << i) for i, r in enumerate(rows)]
        basis: list[tuple[int, int]] = []
        kern: list[int] = []
        for r, tag in aug:
            for br, bt in basis:
                if r & (1 << (br.bit_length() - 1)):
                    r ^= br
                    tag ^= bt
            if r:
                basis.append((r, tag))
                basis.sort(key=lambda t: -t[0].bit_length())
            else:
                kern.append(tag)
        return kern

    def coh_basis(p: int) -> list[int]:
        # cocycles: phi on p-cells with delta phi = 0; delta phi(c') = sum over faces
        if p > n:
            return []
        rows = []  # for each p-cell i, its coboundary as mask over (p+1)-cells
        for i, c in enumerate(cells[p]):
            mask = 0
            if p + 1 <= n:
                for k, cc in enumerate(cells[p + 1]):
                    if set(c) <= set(cc):
                        mask |= 1 << k
            rows.append(mask)
        z = null_space_mod2(rows, len(cells[p]))
        bnd = cobound(p) if p >= 1 else []
        # quotient Z / B: greedy extension of a basis of B by elements of Z
        basis: list[int] = []
        piv: dict[int, int] = {}

        def reduce(v: int) -> int:
            while v:
                h = v.bit_length() - 1
                if h in piv:
                    v ^= piv[h]
                else:
                    return v
            return 0

        for bvec in bnd:
            r = reduce(bvec)
            if r:
                piv[r.bit_length() - 1] = r
        for zv in z:
            r = reduce(zv)
            if r:
                piv[r.bit_length() - 1] = r
                basis.append(zv)
        return basis

    fac = [tuple(sorted(f)) for f in facets]

    def cup_pair(a: int, p: int, b: int, q: int) -> int:
        tot = 0
        for f in fac:
            front = tuple(f[: p + 1])
            back = tuple(f[p:])
            ia = idx[p].get(front)
            ib = idx[q].get(back)
            if ia is not None and ib is not None and (a >> ia) & 1 and (b >> ib) & 1:
                tot ^= 1
        return tot

    pairing: dict[str, list[list[int]]] = {}
    for p in range(1, n):
        A, B = coh_basis(p), coh_basis(n - p)
        pairing[f"H{p}xH{n - p}"] = [[cup_pair(a, p, b, n - p) for b in B] for a in A]
    cyc = all(sum(1 for f in facets if c <= f) % 2 == 0 for c in closure(facets)[n - 1])
    return {"fvector": [len(c) for c in cells], "betti_F2": betti2, "betti_Q": bettiq,
            "facet_sum_is_cycle": cyc, "pairing": pairing}


def automorphisms(facets: list[frozenset[int]], m: int) -> int:
    fs = set(facets)
    deg = [sum(1 for f in facets if v in f) for v in range(m)]
    count = 0
    perm: list[int] = [-1] * m
    used = [False] * m

    def rec(i: int) -> None:
        nonlocal count
        if i == m:
            if all(frozenset(perm[v] for v in f) in fs for f in facets):
                count += 1
            return
        for w in range(m):
            if not used[w] and deg[w] == deg[i]:
                perm[i] = w
                used[w] = True
                ok = all(frozenset(perm[v] for v in f) in fs for f in facets if max(f) <= i)
                if ok:
                    rec(i + 1)
                used[w] = False
        perm[i] = -1

    rec(0)
    return count


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shape", required=True)
    ap.add_argument("--mode", default="T")
    ap.add_argument("--cap", type=int, default=20000)
    a = ap.parse_args()
    shape = tuple(int(t) for t in a.shape.split(","))
    fl = S.flags_for(shape, a.mode)
    m = sum(x + 1 for x in shape)
    full = (1 << m) - 1
    s = shape[-1] + 1
    with Cadical153() as sol:
        enc = S.Enc(sol, None)
        top = S.Node(full, len(shape), {x: enc.new() for x in S.submasks(full)}, [])
        S.encode(enc, top, shape, fl)
        fvars = {x: v for x, v in top.var.items() if S.popcount(x) == s}
        sols: list[list[frozenset[int]]] = []
        while len(sols) < a.cap and sol.solve():
            model = set(x for x in sol.get_model() if x > 0)
            errs = S.check_tree(top, model, shape, fl, None)
            if errs:
                raise SystemExit(f"checker failed: {errs[:3]}")
            facets = [frozenset(S.bits(x)) for x, v in fvars.items() if v in model]
            sols.append(facets)
            sol.add_clause([-v if v in model else v for v in fvars.values()])
    first = sols[0]
    aut = automorphisms(first, m)
    orbit = math.factorial(m) // aut
    out = {"shape": list(shape), "mode": a.mode, "labeled_solutions": len(sols), "capped": len(sols) >= a.cap,
           "aut_first": aut, "orbit_first": orbit, "all_isomorphic_to_first": (len(sols) == orbit and len(sols) < a.cap),
           "first_facets": sorted(sorted(f) for f in first)}
    fvecs: dict[str, int] = {}
    for f in sols:
        key = json.dumps(closure_fvec(f))
        fvecs[key] = fvecs.get(key, 0) + 1
    out["fvector_census"] = fvecs
    out["topology_first"] = topology(first)
    print(json.dumps(out))


def closure_fvec(facets: list[frozenset[int]]) -> list[int]:
    return [len(layer) for layer in closure(facets)]


if __name__ == "__main__":
    main()
