#!/usr/bin/env python3
"""Exact omitted-anchor screens for 2+2 rank-two block partitions."""
# /// script
# dependencies = ["numpy"]
# ///
from fractions import Fraction as F
from itertools import product
from sys import argv

from unions import LIFTS, Edge, Poly, bounds, diff_profile, require

type Row = tuple[F, ...]
type Partition = tuple[Edge, Edge]
PARTS: tuple[Partition, ...] = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
ZERO = (F(0), F(0), F(0), F(0))


def mul(a: int, p: Poly) -> Poly:
    x, y, z, w = p
    return a*x, a*y, a*z, a*w


def feasible(rows: set[Row], dim: int) -> bool:
    """Fourier-Motzkin, with nonnegative unknowns; rows mean c + a·x >= 0."""
    for j in range(dim, 0, -1):
        if any(r[0] < 0 and all(a <= 0 for a in r[1:]) for r in rows):
            return False
        lo, hi = [], []
        cut: set[Row] = set()
        for r in rows:
            a = r[j]
            if a == 0:
                cut.add(r[:j])
            elif a > 0:
                lo.append(r)
            else:
                hi.append(r)
        for r, s in product(lo, hi):
            cut.add(tuple(r[i]/r[j]-s[i]/s[j] for i in range(j)))
        rows = cut
    return all(r[0] >= 0 for r in rows)


def any_sign_feasible(
    rows: set[tuple[Poly, ...]], dim: int, floor: F,
    axes: tuple[tuple[int, ...], ...],
) -> bool:
    # Rounding every coefficient upwards is valid after x_i >= 0.
    for ss in product((-1, 1), repeat=dim):
        cuts = {tuple(bounds(mul(s, p))[1] for s, p in zip((1, *ss), row, strict=True)) for row in rows}
        cuts.update(tuple(F(i == j) for i in range(dim+1)) for j in range(1, dim+1))
        for ax, s in product(axes, (-1, 1)):
            motion = (-floor, *(F(s*a*q) for a, q in zip(ax, ss, strict=True)))
            if feasible(cuts | {motion}, dim):
                return True
    return False


def equal_test(al: Partition, tr: Partition, eta: int, *, mutate: bool) -> bool:
    tests: set[tuple[Poly, ...]] = set()
    for e, f in LIFTS:
        a0, a1 = (diff_profile(f, ax, is_a=True, s=1) for ax in al)
        c0, c1 = (diff_profile(e, ax, is_a=False, s=1) for ax in tr)
        axial = ((mul(-1, a0), c0, c1), (mul(-1, a1), mul(eta, c1), mul(-eta, c0)))
        transverse = ((mul(-1, c0), mul(-1, a0), mul(eta, a1)),
                      (mul(-1, c1), mul(-eta, a1), mul(-1, a0)))
        for group, prof, exprs in ((al, f, axial), (tr, e, transverse)):
            for axis, row in zip(group, exprs, strict=True):
                for i, j in enumerate(axis):
                    if j not in prof:
                        tests.add(tuple(mul(1-2*i, p) for p in row))
    if mutate:
        tests = {(r[0], ZERO, ZERO) for r in tests if r[0] == ZERO}
    return any_sign_feasible(tests, 2, F(17, 10), ((1, 0), (0, 1)))


def edge_to_face(axis: Edge, singleton: int, *, axial: bool) -> bool:
    # Off-block vector supported on a three-component and summing to zero.
    j0, j1, j2 = [i for i in range(4) if i != singleton]
    tests: set[tuple[Poly, ...]] = set()
    for e, f in LIFTS:
        p, q = (f, e) if axial else (e, f)
        for i, j in enumerate(axis):
            if j not in p:
                s = 1-2*i
                tests.add((diff_profile(p, axis, is_a=axial, s=-s), *(
                    diff_profile(q, (k, j2), is_a=not axial, s=s) for k in (j0, j1)
                )))
    return any_sign_feasible(tests, 2, F(37, 10), ((1, 0), (0, 1), (1, 1)))


def main() -> None:
    for axial in (True, False):
        label = 'axial' if axial else 'transverse'
        surv = [(part, j) for part, j in product(PARTS, range(4)) if all(
            edge_to_face(e, j, axial=axial) for e in part
        )]
        print(f"{label} pair-partition / face singleton survivors: {surv}")
    bad = [(a, c, eta) for a, c, eta in product(PARTS, PARTS, (-1, 1))
           if equal_test(a, c, eta, mutate="--mutate" in argv)]
    require(not bad, f"equal conditioning survivors: {bad}")
    print("exact: all 18 2+2/2+2 equal-singular cases excluded")


if __name__ == "__main__":
    main()
