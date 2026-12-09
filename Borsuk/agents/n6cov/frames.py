#!/usr/bin/env python3
"""Exact frame formula and contact-preserving rotation-union replay."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from random import Random
from sys import argv

from hubs import H, Vec, dot, rotate
from loans import ONE, Q, dist, points, require, winners

type Perm = tuple[int, ...]
type Edge = tuple[int, int]
type Mask = frozenset[int]
type Frame = tuple[Vec, ...]
type Masks = dict[str, Mask]
type Good = set[tuple[int, Perm]]
type Profile = tuple[int, int]
type Copy = tuple[Profile, Profile, Profile]

EDGES: tuple[Edge, ...] = tuple(combinations(range(4), 2))
AXIS = {e: i for i, pair in enumerate((((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))) for e in pair}
SIGNS = tuple(permutations(range(4)))
BASE: Copy = ((0, 1), (2, 3), (2, 3))


def m(e: Edge) -> str:
    return f"m{e[0]}{e[1]}"


def masks(fan: Frame) -> Masks:
    rays = {f"q{i}": h for i, h in enumerate(H)}
    for i, j in EDGES:
        rays[m((i, j))] = tuple(a+b for a, b in zip(H[i], H[j], strict=True))
    result: Masks = {}
    for name, ray in rays.items():
        scores = tuple(dot(ray, f) for f in fan)
        result[name] = frozenset(j for j, score in enumerate(scores) if score == max(scores))
    return result


def good(js: Masks, *, mutate: bool = False) -> Good:
    out: Good = set()
    for k in range(4):
        ks = tuple(i for i in range(4) if i != k)
        face = tuple(e for e in EDGES if k not in e)
        for p in permutations((1, 2, 3)):
            labels = dict(zip(ks, p, strict=True))
            if any(js[f"q{i}"] != {labels[i]} for i in ks):
                continue
            if any(not js[m(e)] <= {labels[e[0]], labels[e[1]]} for e in face):
                continue
            if not mutate and any(
                (AXIS[e] == 0) != (AXIS[f] == 0) and js[m(e)] & js[m(f)]
                for e, f in combinations(face, 2)
            ):
                continue
            out.add((k, p))
    return out


def raw(js: Masks) -> bool:
    """Independent Boolean search from the actual exact distances, all branches."""
    ps = points(False)
    dom = { (name, j, i): ({i, 4+j} if j else {i})
            for name, cone in js.items() for j in cone for i in winners(ps[name].axial) }
    keys = tuple(dom)
    edges = {(a, b) for a, b in combinations(range(len(keys)), 2)
             if dom[keys[a]] & dom[keys[b]] and dist(ps[keys[a][0]], ps[keys[b][0]]) == ONE}
    adj = tuple({b for a, b in edges if a == i} | {a for a, b in edges if b == i} for i in range(len(keys)))

    def search(ds: list[set[int]]) -> bool:
        todo = [i for i, cs in enumerate(ds) if len(cs) == 1]
        while todo:
            a = todo.pop()
            for b in adj[a]:
                if not ds[a] & ds[b]:
                    continue
                ds[b] = ds[b]-ds[a]
                if not ds[b]:
                    return False
                if len(ds[b]) == 1:
                    todo.append(b)
        for i, cs in enumerate(ds):
            if len(cs) > 1:
                return any(search(ds[:i]+[{c}]+ds[i+1:]) for c in cs)
        return True

    return search(list(dom.values()))


def adots(p: Profile, q: Profile) -> Q:
    vals = (Q(F(1, 2), F(1, 4)), Q(F(1, 2), F(-1, 4)))
    res = Q(F(0))
    for i, j in product(range(2), repeat=2):
        if p[i] == q[j]:
            res += vals[i]*vals[j]
    return res


def copies() -> set[Copy]:
    out: set[Copy] = set()
    for p, special in product(SIGNS, range(3)):
        a, b = (p[0], p[1]), (p[2], p[3])
        vals = [a if i == special else b for i in range(3)]
        out.add((vals[0], vals[1], vals[2]))
    return out


def compatible(a: Copy, b: Copy) -> bool:
    return all((adots(p, q)-Q(F(1, 4))).sign() >= 0 for p, q in zip(a, b, strict=True))


def main() -> None:
    mutate = "--mutate" in argv
    require(not good(masks(H), mutate=mutate), "aligned fork lost")
    require(good(masks(rotate(10, 1, 1, 1)), mutate=mutate) == {(0, (1, 2, 3))}, "rolled frame lost")
    rng = Random(602)
    quats = list(product((0, 1), repeat=4))[1:]
    quats += [tuple(rng.randint(-30, 30) for _ in range(4)) for _ in range(96)]
    for q in quats:
        js = masks(rotate(*q))
        require(bool(good(js, mutate=mutate)) == raw(js), f"Boolean mismatch at {q}")
    all_copies = copies()
    local = {c for c in all_copies if compatible(BASE, c)}
    require(len(all_copies) == 72 and len(local) == 5, "compatible copy count")
    require(all(c[1] == c[2] and set(c[0]).isdisjoint(c[1]) for c in local), "axis assignment moved")
    good_pairs = [(a, b) for a, b in combinations(sorted(local), 2) if compatible(a, b)]
    for a, b in good_pairs+[(c, c) for c in local]:
        require(a[0][0] != b[1][0] and a[1][0] != b[0][0], "contact grouping crossed")
        require((adots(a[1], b[2])-Q(F(1, 4))).sign() >= 0, "rolled B pair too far")
    print(f"exact: aligned rejects, roll survives; formula matches raw branches on {len(quats)} rational frames")
    print(f"exact: {len(local)}/{len(all_copies)} compatible profiles relative to the base; {len(good_pairs)} further compatible pairs")


if __name__ == "__main__":
    main()
