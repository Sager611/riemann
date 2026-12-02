"""Certify that the forced support complexes are closed manifolds (agent eqtop, 2026-12-02).

For a shape, take the first SAT solution of the mode-T rules (same encoder as enum_topo.py; every solution is isomorphic to
it, see enum_topo.py) and check
- integral reduced homology of K and of the link of every nonempty non-facet face (diagonalisation over Z);
- for dim K >= 3: every vertex link is reduced to the boundary of a simplex by bistellar moves; the move list is replayed
  with all preconditions re-checked (PL sphere certificate);
- whether K contains the full 2-skeleton of the simplex (then |K| is simply connected).
Run from Borsuk/agents/eqtop: uv run --no-project --with python-sat python manifold_check.py --shape 0,2,4
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import random

from pysat.solvers import Cadical153

import shapes_sat as S

Face = frozenset[int]
Move = tuple[list[int], list[int]]


def first_solution(shape: tuple[int, ...], mode: str) -> list[Face]:
    fl = S.flags_for(shape, mode)
    m = sum(x + 1 for x in shape)
    full = (1 << m) - 1
    s = shape[-1] + 1
    with Cadical153() as sol:
        enc = S.Enc(sol, None)
        top = S.Node(full, len(shape), {x: enc.new() for x in S.submasks(full)}, [])
        S.encode(enc, top, shape, fl)
        if not sol.solve():
            raise SystemExit("UNSAT")
        model = set(x for x in sol.get_model() if x > 0)
        errs = S.check_tree(top, model, shape, fl, None)
        if errs:
            raise SystemExit(f"checker failed: {errs[:3]}")
        return [frozenset(S.bits(x)) for x, v in top.var.items() if S.popcount(x) == s and v in model]


def all_faces(facets: list[Face]) -> dict[int, list[tuple[int, ...]]]:
    out: dict[int, set[tuple[int, ...]]] = {}
    for f in facets:
        fs = sorted(f)
        for k in range(1, len(fs) + 1):
            for c in itertools.combinations(fs, k):
                out.setdefault(k - 1, set()).add(c)
    return {p: sorted(v) for p, v in out.items()}


def diag_invariants(mat: list[list[int]]) -> list[int]:
    """Absolute diagonal entries of a diagonal form reached by unimodular row and column operations."""
    a = [row[:] for row in mat]
    nr = len(a)
    nc = len(a[0]) if nr else 0
    out: list[int] = []
    t = 0
    while t < nr and t < nc:
        best: tuple[int, int, int] | None = None
        for i in range(t, nr):
            for j in range(t, nc):
                v = a[i][j]
                if v and (best is None or abs(v) < best[0]):
                    best = (abs(v), i, j)
        if best is None:
            break
        _, bi, bj = best
        a[t], a[bi] = a[bi], a[t]
        for row in a:
            row[t], row[bj] = row[bj], row[t]
        while True:
            p = a[t][t]
            changed = False
            for i in range(t + 1, nr):
                if a[i][t]:
                    q = a[i][t] // p
                    if q:
                        ri = a[i]
                        rt = a[t]
                        for j in range(t, nc):
                            ri[j] -= q * rt[j]
                    if a[i][t]:
                        changed = True
            for j in range(t + 1, nc):
                if a[t][j]:
                    q = a[t][j] // p
                    if q:
                        for i in range(t, nr):
                            a[i][j] -= q * a[i][t]
                    if a[t][j]:
                        changed = True
            if not changed:
                break
            best = (abs(a[t][t]), t, t)
            for i in range(t + 1, nr):
                if a[i][t] and abs(a[i][t]) < best[0]:
                    best = (abs(a[i][t]), i, t)
            for j in range(t + 1, nc):
                if a[t][j] and abs(a[t][j]) < best[0]:
                    best = (abs(a[t][j]), t, j)
            _, bi, bj = best
            if bi != t:
                a[t], a[bi] = a[bi], a[t]
            if bj != t:
                for row in a:
                    row[t], row[bj] = row[bj], row[t]
        out.append(abs(a[t][t]))
        t += 1
    return out


def reduced_homology(facets: list[Face]) -> list[tuple[int, list[int]]]:
    """[(rank, torsion)] of reduced integral homology in degrees -1 .. dim."""
    faces = all_faces(facets)
    top = max(faces) if faces else -1
    chains: dict[int, list[tuple[int, ...]]] = {-1: [()]}
    chains.update(faces)
    index = {p: {f: i for i, f in enumerate(chains[p])} for p in chains}
    inv: dict[int, list[int]] = {}
    for p in range(0, top + 1):
        rows = [[0] * len(chains[p]) for _ in chains[p - 1]]
        for j, f in enumerate(chains[p]):
            for k in range(len(f)):
                g = f[:k] + f[k + 1:]
                rows[index[p - 1][g]][j] += -1 if k % 2 else 1
        inv[p] = diag_invariants(rows)
    res: list[tuple[int, list[int]]] = []
    for p in range(-1, top + 1):
        rk_out = len(inv.get(p, []))
        rk_in = len(inv.get(p + 1, []))
        tors = [d for d in inv.get(p + 1, []) if d > 1]
        res.append((len(chains[p]) - rk_out - rk_in, tors))
    return res


def is_homology_sphere(facets: list[Face], dim: int) -> bool:
    h = reduced_homology(facets)
    return all((r, t) == ((1, []) if p == dim else (0, [])) for p, (r, t) in zip(range(-1, dim + 1), h)) and len(h) == dim + 2


def link(facets: list[Face], sigma: Face) -> list[Face]:
    return [f - sigma for f in facets if sigma <= f]


def try_move(cur: set[Face], a: Face, b: Face) -> set[Face] | None:
    """Bistellar move A*dB -> dA*B on a closed pseudomanifold; None if the preconditions fail."""
    d = len(next(iter(cur))) - 1
    if len(a) + len(b) != d + 2 or not a:
        return None
    lk = [f - a for f in cur if a <= f]
    want = {b - {v} for v in b} if b else set()
    if len(b) == 1:
        if any(v in f for f in cur for v in b):
            return None
        want = {frozenset()}
    if set(lk) != want or len(lk) != len(want):
        return None
    if len(b) > 1 and any(b <= f for f in cur):
        return None
    new = set(cur)
    for c in lk:
        new.discard(a | c)
    for v in a:
        new.add((a - {v}) | b)
    return new


def is_simplex_boundary(cur: set[Face]) -> bool:
    d = len(next(iter(cur))) - 1
    verts = frozenset().union(*cur)
    return len(verts) == d + 2 and cur == {verts - {v} for v in verts}


def candidate_moves(cur: set[Face], fresh: int) -> list[tuple[Face, Face]]:
    d = len(next(iter(cur))) - 1
    out: list[tuple[Face, Face]] = []
    seen: set[Face] = set()
    for f in cur:
        for k in range(1, d + 2):
            for c in itertools.combinations(sorted(f), k):
                a = frozenset(c)
                if a in seen:
                    continue
                seen.add(a)
                if k == d + 1:
                    out.append((a, frozenset([fresh])))
                    continue
                lk = [g - a for g in cur if a <= g]
                b = frozenset().union(*lk)
                if len(a) + len(b) == d + 2 and try_move(cur, a, b) is not None:
                    out.append((a, b))
    return out


def reduce_to_boundary(facets: list[Face], seed: int, max_steps: int) -> list[tuple[Face, Face]] | None:
    rng = random.Random(seed)
    cur = set(facets)
    moves: list[tuple[Face, Face]] = []
    fresh = max(v for f in cur for v in f) + 1
    for _ in range(max_steps):
        if is_simplex_boundary(cur):
            return moves
        cands = candidate_moves(cur, fresh)
        down = [mv for mv in cands if len(mv[0]) < len(mv[1])]
        flat = [mv for mv in cands if len(mv[0]) == len(mv[1])]
        up = [mv for mv in cands if len(mv[0]) > len(mv[1]) and len(mv[1]) > 1]
        new_v = [mv for mv in cands if len(mv[1]) == 1]
        if down and rng.random() < 0.9:
            best = min(len(mv[0]) for mv in down)
            pool = [mv for mv in down if len(mv[0]) == best] if rng.random() < 0.7 else down
        elif flat:
            pool = flat
        elif up:
            pool = up
        else:
            pool = new_v
        a, b = rng.choice(pool)
        nxt = try_move(cur, a, b)
        if nxt is None:
            raise RuntimeError("candidate move failed")
        cur = nxt
        moves.append((a, b))
        if len(b) == 1 and fresh in b:
            fresh += 1
    return None


def replay(facets: list[Face], moves: list[tuple[Face, Face]]) -> bool:
    cur = set(facets)
    for a, b in moves:
        nxt = try_move(cur, a, b)
        if nxt is None:
            return False
        cur = nxt
    return is_simplex_boundary(cur)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shape", required=True)
    ap.add_argument("--mode", default="T")
    ap.add_argument("--tries", type=int, default=200)
    ap.add_argument("--steps", type=int, default=400)
    a = ap.parse_args()
    shape = tuple(int(t) for t in a.shape.split(","))
    facets = first_solution(shape, a.mode)
    m = sum(x + 1 for x in shape)
    dim = shape[-1]
    faces = all_faces(facets)
    out: dict[str, object] = {"shape": list(shape), "facets": sorted(sorted(f) for f in facets),
                              "fvector": [len(faces[p]) for p in sorted(faces)]}
    h = reduced_homology(facets)
    out["reduced_homology_Z"] = {str(p): {"rank": r, "torsion": t} for p, (r, t) in zip(range(-1, dim + 1), h)}
    bad: list[list[int]] = []
    nchecked = 0
    for p in range(0, dim):
        for sig in faces[p]:
            nchecked += 1
            if not is_homology_sphere(link(facets, frozenset(sig)), dim - len(sig)):
                bad.append(list(sig))
    out["links_checked"] = nchecked
    out["homology_manifold"] = not bad
    out["bad_links"] = bad[:10]
    out["full_2_skeleton"] = dim >= 2 and len(faces.get(2, [])) == math.comb(m, 3)
    if dim >= 3:
        certs: dict[str, int] = {}
        ok = True
        for v in range(m):
            lk = link(facets, frozenset([v]))
            found = None
            for seed in range(a.tries):
                found = reduce_to_boundary(lk, seed, a.steps)
                if found is not None:
                    break
            if found is None or not replay(lk, found):
                ok = False
                certs[str(v)] = -1
            else:
                certs[str(v)] = len(found)
        out["vertex_links_PL_spheres"] = ok
        out["bistellar_moves_per_vertex_link"] = certs
    print(json.dumps(out))


if __name__ == "__main__":
    main()
