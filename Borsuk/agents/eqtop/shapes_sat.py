#!/usr/bin/env python3
"""SAT census of external #156-type support-complex systems by GSS shape (agent eqtop).

  uv run --no-project --with python-sat python Borsuk/agents/eqtop/shapes_sat.py \
      [--min-m 2 --max-m 10] [--shapes "0,1,2,3;0,2,4"] [--modes W,N,NC,NCS,MAX] \
      [--out F.jsonl] [--dimacs-dir DIR]

Shape n = (n_1, ..., n_k): n_1 = 0, non-decreasing, positive entries strictly increasing
(schema.md Lemma 2); m = sum (n_j + 1) labels = d + 1.  Level-j complex K on label set C,
|C| = m_j = sum_{i<=j} (n_i + 1):
  F0 faces have size <= n_j + 1, downward closed, every label of C is a vertex
  F1 purity; F2 (n_j >= 1) every n_j-set lies in an even number of (n_j+1)-faces
  F3 (j >= 2) each facet I: C minus I carries a level-(j-1) complex K' with K' <= K|(C-I);
     with S at level j: K' = K|(C-I)
  N  (j >= 2) every subset of size <= n_2 + 1 is a face
  C  (level j >= 3) no A with A and C-A both faces          [needs 2 n_{j-1} >= n_j]
  S  (level j >= 3) strong heredity                          [needs 3 n_{j-1} >= 2 n_j]
  X  (level j >= 3, with C) exactly one of A, C-A is a face  [barrier strengthening]
  T3 (level j >= 4) no three facets with union C   [needs 3 n_{j-1} >= 2 n_j and C at level j-1]
  T4 (level j >= 5) no four facets with union C    [needs 4 n_{j-1} >= 3 n_j and T3 at level j-1]
  (T_r: any r points of X_j have a common partner; C = T2.  T_r at level j restricted to r-1
   points of one partner set R(x) is T_{r-1} at level j-1, and C fails at level 2: schema.md.)
Levels with all of n_1..n_j = 0 are discrete (all labels, no edges).
Modes: W = F0-F3; N; NC = N + C where the dimension count allows; NCS = NC + S where allowed;
MAX = NCS + X wherever C is imposed; T = N + C + T3 + T4 where the counts allow (weak heredity);
TX = T + X wherever C is imposed; Tn = T without N; U<flags> = flags at every level >= 3 (ignores counts).
Every SAT model is re-checked by check_tree (independent of the encoder) before reporting.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from dataclasses import dataclass, field
from typing import TextIO

from pysat.solvers import Cadical153

MAX_CLAUSES = int(os.environ.get("EQTOP_MAX_CLAUSES", "6000000"))


def popcount(x: int) -> int:
    return bin(x).count("1")


def bits(x: int) -> list[int]:
    return [i for i in range(x.bit_length()) if x >> i & 1]


def submasks(c: int) -> list[int]:
    out: list[int] = []
    s = c
    while True:
        out.append(s)
        if s == 0:
            return out
        s = (s - 1) & c


@dataclass(frozen=True)
class Flags:
    neigh: bool
    comp: frozenset[int]
    strong: frozenset[int]
    exact: frozenset[int]
    t3: frozenset[int] = frozenset()
    t4: frozenset[int] = frozenset()


def flags_for(shape: tuple[int, ...], mode: str) -> Flags:
    k = len(shape)
    lv = range(3, k + 1)
    if mode.startswith("U"):
        f = mode[1:]
        allv = frozenset(lv)
        return Flags("N" in f, allv if "C" in f else frozenset(), allv if "S" in f else frozenset(),
                     allv if "X" in f else frozenset())
    n = shape
    if mode in ("T", "TX", "Tn"):
        comp = frozenset(j for j in lv if 2 * n[j - 2] >= n[j - 1])
        t3 = frozenset(j for j in lv if 3 * n[j - 2] >= 2 * n[j - 1] and j - 1 in comp)
        t4 = frozenset(j for j in lv if 4 * n[j - 2] >= 3 * n[j - 1] and j - 1 in t3)
        return Flags(mode != "Tn", comp, frozenset(), comp if mode == "TX" else frozenset(), t3, t4)
    comp = frozenset(j for j in lv if 2 * n[j - 2] >= n[j - 1]) if mode in ("NC", "NCS", "MAX") else frozenset()
    strong = frozenset(j for j in comp if 3 * n[j - 2] >= 2 * n[j - 1]) if mode in ("NCS", "MAX") else frozenset()
    exact = comp if mode == "MAX" else frozenset()
    return Flags(mode != "W", comp, strong, exact)


@dataclass
class Node:
    cmask: int
    level: int
    var: dict[int, int]
    guard: list[int]
    children: list[tuple[int, "Node"]] = field(default_factory=list)


class Enc:
    def __init__(self, solver: Cadical153, sink: TextIO | None) -> None:
        self.nv = 0
        self.nc = 0
        self.solver = solver
        self.sink = sink

    def new(self) -> int:
        self.nv += 1
        return self.nv

    def raw(self, cl: list[int]) -> None:
        self.nc += 1
        if self.nc > MAX_CLAUSES:
            raise RuntimeError("clause budget exceeded")
        self.solver.add_clause(cl)
        if self.sink:
            self.sink.write(" ".join(map(str, cl)) + " 0\n")

    def add(self, guard: list[int], lits: list[int]) -> None:
        self.raw([-g for g in guard] + lits)

    def xor_zero(self, guard: list[int], lits: list[int]) -> None:
        if not lits:
            return
        t = lits[0]
        for lit in lits[1:]:
            u = self.new()
            self.raw([-u, t, lit])
            self.raw([-u, -t, -lit])
            self.raw([u, -t, lit])
            self.raw([u, t, -lit])
            t = u
        self.add(guard, [-t])


def zero_prefix(shape: tuple[int, ...], j: int) -> bool:
    return all(x == 0 for x in shape[:j])


def encode(enc: Enc, node: Node, shape: tuple[int, ...], fl: Flags) -> None:
    v, cm, j, g = node.var, node.cmask, node.level, node.guard
    n = shape[j - 1]
    s = n + 1
    subs = submasks(cm)
    enc.add(g, [v[0]])
    for c in bits(cm):
        enc.add(g, [v[1 << c]])
    if zero_prefix(shape, j):
        # discrete level: exactly the singletons; children need no clauses (reviewer 2026-12-02)
        for a in subs:
            if popcount(a) > 1:
                enc.add(g, [-v[a]])
        encode_cover_rules(enc, v, cm, j, 1, g, fl)
        return
    for a in subs:
        pa = popcount(a)
        if pa > s:
            enc.add(g, [-v[a]])
            continue
        for c in bits(a):
            enc.add(g, [-v[a], v[a & ~(1 << c)]])
        if pa <= n:
            enc.add(g, [-v[a]] + [v[a | (1 << c)] for c in bits(cm & ~a)])
        if n >= 1 and pa == n:
            enc.xor_zero(g, [v[a | (1 << c)] for c in bits(cm & ~a)])
    if fl.neigh and j >= 2:
        for a in subs:
            if popcount(a) <= shape[1] + 1:
                enc.add(g, [v[a]])
    encode_cover_rules(enc, v, cm, j, s, g, fl)
    if j >= 2:
        for i in subs:
            if popcount(i) != s:
                continue
            sub = cm & ~i
            g2 = g + [v[i]]
            if j in fl.strong:
                child = Node(sub, j - 1, v, g2)
            else:
                w = {b: enc.new() for b in submasks(sub)}
                for b, wb in w.items():
                    enc.add(g2, [-wb, v[b]])
                child = Node(sub, j - 1, w, g2)
            node.children.append((i, child))
            encode(enc, child, shape, fl)


def encode_cover_rules(enc: Enc, v: dict[int, int], cm: int, j: int, s: int, g: list[int], fl: Flags) -> None:
    """C (and X) on all subsets; T3/T4 on facets (faces of size s)."""
    subs = submasks(cm)
    if j in fl.comp:
        for a in subs:
            b = cm & ~a
            if a < b:
                enc.add(g, [-v[a], -v[b]])
                if j in fl.exact:
                    enc.add(g, [v[a], v[b]])
    if j in fl.t3 or j in fl.t4:
        fs = [a for a in subs if popcount(a) == s]
        for x1 in range(len(fs)):
            for x2 in range(x1 + 1, len(fs)):
                u2 = fs[x1] | fs[x2]
                for x3 in range(x2 + 1, len(fs)):
                    u3 = u2 | fs[x3]
                    if j in fl.t3 and u3 == cm:
                        enc.add(g, [-v[fs[x1]], -v[fs[x2]], -v[fs[x3]]])
                    elif j in fl.t4 and popcount(cm & ~u3) <= s:
                        for x4 in range(x3 + 1, len(fs)):
                            if u3 | fs[x4] == cm:
                                enc.add(g, [-v[fs[x1]], -v[fs[x2]], -v[fs[x3]], -v[fs[x4]]])


def faces_of(node: Node, model: set[int]) -> set[int]:
    return {a for a, var in node.var.items() if var in model and a & ~node.cmask == 0}


def check_tree(node: Node, model: set[int], shape: tuple[int, ...], fl: Flags, parent: set[int] | None) -> list[str]:
    """Independent re-check of F0-F3, N, C, S, X on the extracted complexes."""
    errs: list[str] = []
    cm, j = node.cmask, node.level
    n = shape[j - 1]
    s = n + 1
    K = faces_of(node, model)
    tag = f"level {j} on {bits(cm)}"
    if parent is not None:
        restr = {a for a in parent if a & ~cm == 0}
        if not K <= restr:
            errs.append(f"{tag}: child not inside parent")
        if j + 1 in fl.strong and K != restr:
            errs.append(f"{tag}: strong child is not the restriction")
    if 0 not in K or any((1 << c) not in K for c in bits(cm)):
        errs.append(f"{tag}: unused label")
    if any(a & ~(1 << c) not in K for a in K for c in bits(a)):
        errs.append(f"{tag}: not closed")
    if zero_prefix(shape, j):
        if any(popcount(a) > 1 for a in K):
            errs.append(f"{tag}: discrete level has edges")
        return errs + check_cover_rules(K, [a for a in K if popcount(a) == 1], cm, j, fl, tag)
    if any(popcount(a) > s for a in K):
        errs.append(f"{tag}: face too large")
    facets = [a for a in K if popcount(a) == s]
    if any(popcount(a) < s and not any(f & a == a for f in facets) for a in K):
        errs.append(f"{tag}: impure")
    if n >= 1 and any(popcount(a) == n and sum(f & a == a for f in facets) % 2 for a in K):
        errs.append(f"{tag}: not a cycle")
    if fl.neigh and j >= 2 and any(popcount(a) <= shape[1] + 1 and a not in K for a in submasks(cm)):
        errs.append(f"{tag}: N fails")
    errs += check_cover_rules(K, facets, cm, j, fl, tag)
    if j >= 2:
        kids = dict(node.children)
        for f in facets:
            if f not in kids:
                errs.append(f"{tag}: facet without child")
                continue
            kid = kids[f]
            if kid.cmask != cm & ~f or kid.level != j - 1:
                errs.append(f"{tag}: child has wrong label set or level")
                continue
            errs += check_tree(kid, model, shape, fl, K)
    return errs


def check_cover_rules(K: set[int], facets: list[int], cm: int, j: int, fl: Flags, tag: str) -> list[str]:
    errs: list[str] = []
    if j in fl.comp and any((cm & ~a) in K for a in K):
        errs.append(f"{tag}: C fails")
    if j in fl.exact and any(a not in K and (cm & ~a) not in K for a in submasks(cm)):
        errs.append(f"{tag}: X fails")
    for r, lvls in ((3, fl.t3), (4, fl.t4)):
        if j in lvls and r_cover(facets, cm, r):
            errs.append(f"{tag}: T{r} fails")
    return errs


def r_cover(facets: list[int], cm: int, r: int) -> bool:
    """True iff some r facets (repetition allowed) have union cm (checker side)."""
    reach = {0}
    for _ in range(r):
        reach = reach | {u | f for u in reach for f in facets}
    return cm in reach


def valid(shape: tuple[int, ...]) -> bool:
    """GSS shape (schema.md Lemma 2): n_1 = 0; all zero, or 1 <= n_2 < n_3 < ... with n_j <= 2 n_{j-1}."""
    if not shape or shape[0] != 0:
        return False
    if all(x == 0 for x in shape):
        return True
    rest = shape[1:]
    return (rest[0] >= 1 and all(x < y for x, y in zip(rest, rest[1:]))
            and all(y <= 2 * x for x, y in zip(rest, rest[1:])))


def shapes_with_m(m: int, every: bool = False) -> list[tuple[int, ...]]:
    """Admissible shapes with sum (n_j + 1) = m; every=True: all non-decreasing shapes with n_1 = 0."""
    out: list[tuple[int, ...]] = []

    def rec(rest: int, minpart: int, acc: list[int]) -> None:
        if rest == 0:
            out.append(tuple([0] + [p - 1 for p in acc]))
            return
        for p in range(minpart, rest + 1):
            rec(rest - p, p, acc + [p])

    rec(m - 1, 1, [])
    return out if every else [s for s in out if valid(s)]


def run(shape: tuple[int, ...], mode: str, dimacs_dir: str) -> dict[str, object]:
    fl = flags_for(shape, mode)
    m = sum(x + 1 for x in shape)
    full = (1 << m) - 1
    rec: dict[str, object] = {"shape": list(shape), "m": m, "d": m - 1, "mode": mode,
                              "C_levels": sorted(fl.comp), "S_levels": sorted(fl.strong), "X_levels": sorted(fl.exact),
                              "T3_levels": sorted(fl.t3), "T4_levels": sorted(fl.t4)}
    t0 = time.time()
    path = os.path.join(dimacs_dir, f"s{'_'.join(map(str, shape))}_{mode}.body") if dimacs_dir else ""
    sink = open(path, "w") if path else None
    with Cadical153() as sol:
        enc = Enc(sol, sink)
        top = Node(full, len(shape), {a: enc.new() for a in submasks(full)}, [])
        try:
            encode(enc, top, shape, fl)
        except RuntimeError as e:
            rec.update({"result": "SKIP", "why": str(e)})
            return rec
        finally:
            if sink:
                sink.close()
        rec.update({"vars": enc.nv, "clauses": enc.nc})
        ok = sol.solve()
        model = set(x for x in (sol.get_model() or []) if x > 0)
    rec["time_s"] = round(time.time() - t0, 2)
    if path:
        cnf = path[: -len(".body")] + ".cnf"
        with open(cnf, "w") as fh, open(path) as body:
            fh.write(f"p cnf {enc.nv} {enc.nc}\n")
            for line in body:
                fh.write(line)
        os.remove(path)
        rec["cnf"] = cnf
    if not ok:
        rec["result"] = "UNSAT"
        return rec
    errs = check_tree(top, model, shape, fl, None)
    if errs:
        rec.update({"result": "CHECKFAIL", "errors": errs[:8]})
        return rec
    K = faces_of(top, model)
    s = shape[-1] + 1
    rec.update({"result": "SAT", "fvector": [sum(popcount(a) == i for a in K) for i in range(1, s + 1)],
                "facets": sorted(bits(a) for a in K if popcount(a) == s)})
    return rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-m", type=int, default=2)
    ap.add_argument("--max-m", type=int, default=10)
    ap.add_argument("--shapes", default="")
    ap.add_argument("--modes", default="W,N,NC,NCS,MAX")
    ap.add_argument("--out", default="")
    ap.add_argument("--dimacs-dir", default="")
    ap.add_argument("--every", action="store_true", help="also non-admissible non-decreasing shapes")
    a = ap.parse_args()
    if a.shapes:
        shapes = [tuple(int(t) for t in s.split(",")) for s in a.shapes.split(";")]
    else:
        shapes = [sh for m in range(a.min_m, a.max_m + 1) for sh in shapes_with_m(m, a.every)]
    for sh in shapes:
        if not valid(sh):
            print(json.dumps({"shape": list(sh), "note": "not a GSS shape (schema.md Lemma 2); run anyway"}), flush=True)
        for mode in a.modes.split(","):
            r = run(sh, mode, a.dimacs_dir)
            print(json.dumps({k: r[k] for k in r if k != "facets"}), flush=True)
            if a.out:
                with open(a.out, "a") as fh:
                    fh.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
