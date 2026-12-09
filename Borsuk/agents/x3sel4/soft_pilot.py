"""Integer-angle pilot for abstract soft-owner cores; never a geometry certificate."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations, product
from math import acos, asin, cos, degrees, radians, sqrt
from random import Random
from sys import stdout


def angle(a: int, b: int) -> int:
    x = (a-b) % 360
    return min(x, 360-x)


def masks(groups: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    out = []
    for i, bearings in enumerate(groups):
        options = {
            tuple(p[(a-s) % 360 // 120] for a in bearings)
            for s in bearings
            for p in permutations((i, 3, 4))
        }
        out.append(sorted(options))
    return tuple(tuple(sum(c, ())) for c in product(*out))


def _gap_rows() -> tuple[tuple[float, ...], ...]:
    rows: list[tuple[float, ...]] = []
    for i in range(81):
        r = .3042+(.329-.3042)*i/80
        c = sqrt(r-.0625)
        psi = asin((1-2*r)/(2*sqrt(r)*c))
        m = acos(1-1/(2*r))
        row = []
        for angle_deg in range(91):
            q = (.998001-2*r+.125*cos(radians(angle_deg)))/(2*c*c)
            row.append(-1e3 if q > 1.001 else degrees(min(m, 2*psi+acos(min(1., q)))))
        row += [degrees(m)]
        rows.append(tuple(row))
    return tuple(rows)


def _run(m: int, *, trials: int, no_universal: bool, moderate: int, minimum: int, gaps: bool) -> None:
    rows = _gap_rows() if gaps else ()

    @lru_cache(maxsize=50_000)
    def gap_possible(a: int, b: int, c: int) -> bool:
        return not gaps or any(row[a]+row[b]+row[c] >= 359.9 for row in rows)
    rand = Random(17)
    for _ in range(trials):
        b = rand.randrange(61)
        c = tuple(sorted(rand.sample(range(360), m)))
        g = ((0, 120, 240), (b, b+120, b+240), c)
        rays = sum(g, ())
        owner = (0,)*3+(1,)*3+(2,)*m
        all_es = tuple((i,j) for i,j in combinations(range(6+m), 2) if owner[i] != owner[j] and angle(rays[i], rays[j]) >= minimum)
        options = masks(g)
        if any(o[6:] == (2,)*m for o in options):
            continue
        ec = {ij: sum(1 << k for k, v in enumerate(options) if v[ij[0]] == v[ij[1]]) for ij in all_es}
        pair_forbid = set()
        triple_forbid = set()
        for e, f in combinations(all_es, 2):
            ei, ej = e
            fi, fj = f
            ed, fd = angle(rays[ei], rays[ej]), angle(rays[fi], rays[fj])
            owners_e, owners_f = (owner[ei], owner[ej]), (owner[fi], owner[fj])
            if (ed <= 60 and fd <= 60 and (owners_e != owners_f or
                    (angle(rays[ei], rays[fi]) >= 120 and angle(rays[ej], rays[fj]) >= 120))) or (
                    ed <= moderate and fd <= moderate and owners_e != owners_f and set(e) & set(f)):
                pair_forbid.add(frozenset((e, f)))
        es = set(all_es)
        for i, j, k in product(range(3), range(3, 6), range(6, 6+m)):
            tri = frozenset(((i, j), (i, k), (j, k)))
            if tri <= es:
                triple_forbid.add(tri)
        if no_universal:
            for j, hard in product(range(6, 6+m), (range(3), range(3, 6))):
                star = frozenset((i, j) for i in hard)
                if star <= es:
                    triple_forbid.add(star)
        if b >= 37:
            for i in range(3):
                chain = frozenset(((i, 3+i), (i, 3+(i-1)%3), ((i+1)%3, 3+i)))
                if chain <= es:
                    triple_forbid.add(chain)
        angle_of = {e: min(angle(rays[e[0]], rays[e[1]]), 91) for e in all_es}
        pair_of = {e: owner[e[0]]+owner[e[1]]-1 for e in all_es}
        for _ in range(3):
            free = list(all_es)
            rand.shuffle(free)
            far: set[tuple[int, int]] = set()
            bounds = [91]*3
            surviving = (1 << len(options))-1
            while free:
                e = max(free, key=lambda v: (surviving & ec[v]).bit_count() + rand.randrange(10))
                free.remove(e)
                candidate = bounds.copy()
                pair = pair_of[e]
                candidate[pair] = min(candidate[pair], angle_of[e])
                if not gap_possible(*sorted(candidate)):
                    continue
                bounds = candidate
                free = [v for v in free if frozenset((v, e)) not in pair_forbid and
                        all(frozenset((v, e, f)) not in triple_forbid for f in far)]
                far.add(e)
                surviving &= ~ec[e]
                if surviving:
                    continue
                for f in sorted(far):
                    test = (1 << len(options))-1
                    for v in far-{f}:
                        test &= ~ec[v]
                    if not test:
                        far.remove(f)
                stdout.write(f"abstract block, {g=} edges={sorted(far)}\n")
                for f in sorted(far):
                    test = (1 << len(options))-1
                    for v in far-{f}:
                        test &= ~ec[v]
                    stdout.write(f"delete {f}: {options[(test & -test).bit_length()-1]}\n")
                return
    stdout.write(f"no abstract block in {trials} samples\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, choices=(2, 3))
    parser.add_argument("--trials", type=int, default=4000)
    parser.add_argument("--no-universal", action="store_true")
    parser.add_argument("--moderate", type=int, default=90)
    parser.add_argument("--minimum", type=int, default=37)
    parser.add_argument("--gaps", action="store_true")
    args = parser.parse_args()
    _run(args.m, trials=args.trials, no_universal=args.no_universal, moderate=args.moderate, minimum=args.minimum, gaps=args.gaps)
