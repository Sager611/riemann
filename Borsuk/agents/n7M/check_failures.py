"""Find and verify exact probes for the recorded frozen cut failures."""

from fractions import Fraction as Q
from functools import reduce
from itertools import combinations
from math import isqrt
from operator import or_
from pathlib import Path

from check_restricted import (
    ALL,
    SCALE,
    C,
    N,
    Ray,
    UnverifiedCut,
    check_caps,
    dot,
    load,
    neg,
    outside_ball,
    shared_ok,
    solve,
)

ROOT = Path(__file__).parent
Row = tuple[Ray, int]


def outward(r: list[Ray]) -> tuple[list[tuple[Q, ...]], list[list[Q]]]:
    v = [tuple(Q(x * SCALE, isqrt(dot(t, t)*SCALE**2)) for x in t) for t in r]
    return v, [[sum(x*y for x, y in zip(u,w,strict=True)) + Q(0) for w in v] for u in v]


def probe(rows: list[Row]) -> Ray:
    masks = [m for _, m in rows]
    if reduce(or_, masks, 0) != ALL or any(reduce(or_, r, 0) == ALL for r in combinations(masks, len(masks)-1)):
        raise ValueError("not a minimal forbidden union")
    r = [neg(u) for u, _ in rows]
    v, g = outward(r)
    for k in range(1, len(r)+1):
        for i, *js in combinations(range(len(r)), k):
            a = [[g[j][t]-g[i][t]-g[j][i]+g[i][i] for t in js] for j in js]
            p = solve(a, [g[i][i]-g[i][j] for j in js])
            if p is None or sum(p) > 1 or any(x < 0 for x in p):
                continue
            b = [v[i][s] + sum(t*(v[j][s]-v[i][s]) for j, t in zip(js,p,strict=True)) for s in range(N)]
            scale = max(abs(t) for t in b)
            if not scale:
                continue
            z = tuple(round(t * 10**8 / scale) for t in b[:-1])
            q = (*z, -sum(z))
            if all(dot(q,t) > 0 and dot(q,t)**2 > C**2*dot(q,q)*dot(t,t) for t in r):
                return q
    raise ValueError(f"no strict probe found for {masks}")


def main() -> None:
    base = load(ROOT / "frozen_completion.json", {2,3,4,5}, set())
    bm = {m:r for r,m in base}
    if shared_ok(bm[7],bm[121]):
        raise ValueError("expected the frozen shared-colour pair to fail")
    print("Frozen completion: mandatory pair 7/121 fails, shared mask 1.")
    try:
        check_caps([(neg(r),m) for r,m in base])
    except UnverifiedCut as err:
        print(f"Frozen completion: forbid {err.masks}, probe {probe([(bm[m],m) for m in err.masks])}")
    else:
        raise ValueError("expected a frozen multiway conflict")
    partial = {m:r for r,m in load(ROOT/".badcut.json", {3}, set())}
    for a,b in combinations(range(N),2):
        rays = [partial[(1<<a) | (1<<b) | (1<<k)] for k in range(N) if k not in (a,b)]
        _, g = outward(rays)
        if outside_ball(g, tuple(range(N-2))):
            raise ValueError("coface-only control fails")
    print("Coface-only start passes all 21 five-coface cuts.")
    ms = (14,21,44,76)
    print(f"Coface-only start: forbid {ms}, probe {probe([(partial[m],m) for m in ms])}")
    boolean = {m:r for r,m in load(ROOT/"joint_free_rejected.json", {2,3,4,5}, {2,3})[:126]}
    ms = (27,29,57,89)
    print(f"Full numerical iterate: forbid {ms}, probe {probe([(boolean[m],m) for m in ms])}")
    skel = load(ROOT/"joint_free_skeleton.json", {2,3,4,5}, {2,3})
    boolean = {m:r for r,m in skel[:126]}
    radial = {m:r for r,m in skel[126:]}
    mixed = [(boolean[39],39), (boolean[85],85), (radial[45],45)]
    print(f"Skeleton: forbid (z39,z85,w45), probe {probe(mixed)}")
    orbit = load(ROOT/"joint_free_skeleton_orbit.json", {2,3,4,5}, {2,3})
    for name, rows in [("Skeleton",skel),("Skeleton + orbit",orbit)]:
        try:
            check_caps([(neg(r),m) for r,m in rows])
        except UnverifiedCut as err:
            types = [('z' if i < 126 else 'w', rows[i][1]) for i in err.indices]
            print(f"{name}: forbid {types}, probe {probe([rows[i] for i in err.indices])}")
        else:
            raise ValueError(f"expected a multiway conflict for {name}")


if __name__ == "__main__":
    main()
