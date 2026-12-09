#!/usr/bin/env python3
"""Exact transport inequality and scalar data for the off-sphere fork."""
from fractions import Fraction as F
from itertools import combinations, product
from sys import argv

from hubs import H, dot, rotate
from loans import require

# Favoured transverse vertex, other vertex, large axial entry, small entry.
LIFTS = ((0, 1, 0, 1), (0, 1, 2, 3), (0, 2, 0, 1), (0, 3, 2, 3), (1, 2, 2, 1), (1, 3, 0, 3))
FORKS = ((4, 5), (2, 3), (0, 3), (1, 2))


def transport(limit: int) -> int:
    rows = [(a, b, 3-a-b) for a in range(4) for b in range(4-a)]
    count = 0
    for mat in product(rows, repeat=4):
        if any(sum(row[j] for row in mat) != 4 for j in range(3)):
            continue
        count += 1
        # t=(v,w,-v-w); PSD of limit*|t|²-|M t|².
        m = tuple((a-c, b-c) for a, b, c in mat)
        p = 2*limit-sum(x*x for x, _ in m)
        q = limit-sum(x*y for x, y in m)
        r = 2*limit-sum(y*y for _, y in m)
        require(p >= 0 and r >= 0 and p*r >= q*q, f"transport inequality at {mat}")
    return count


def fork() -> None:
    delta = F(1, 40)
    scale = 1+4*delta
    sq_t = F(61, 242)
    require(F(1, 4) < sq_t < F(51, 100)**2, "face weight interval")
    # |A|²=2t-103/242, |C|²=1+2t²-2t; radicals cancel in the sum.
    require((F(1, 5)**2+1)/2 < 1-F(103, 242) < F(102, 100)-F(103, 242) < F(5, 8), "large weight in (3/5,3/4)")
    summed = 1+2*sq_t-F(103, 242)
    raw = scale*scale*summed-4*delta-8*delta*delta
    require((raw-F(1, 2))/2 == F(3, 8)-delta, "sphere deficit")
    require(F(5, 4)+2*delta+8*delta*delta-scale*scale*sq_t == 1, "borrower edge")
    height_floor = (scale*scale/2-2*delta-4*delta*delta-F(1, 4))/2
    require(height_floor == F(121, 800) and height_floor > F(5, 32)**2, "high fork")
    require(F(1, 4)**2+F(49, 100)**2 > sq_t and F(3, 5)**2 > sq_t, "cross-pair bounds")
    for (i, j, a, b), (k, other, c, d) in combinations(LIFTS, 2):
        if {a, b}.isdisjoint((c, d)):
            require(i == k, "disjoint axial supports lack a common favoured vertex")
        elif {i, j}.isdisjoint((k, other)):
            require(a == c, "opposite transverse edges have insufficient axial overlap")
    for k, (x, y) in enumerate(FORKS):
        i, j, a, b = LIFTS[x]
        ii, jj, aa, bb = LIFTS[y]
        require(i == ii and j != jj and k not in (i, j, jj) and {a, b}.isdisjoint((aa, bb)), f"lost strict fork {k}")
    fan = rotate(10, 1, 1, 1)
    require(all(dot(H[i], fan[i]) > dot(H[i], f) for i in range(4) for j, f in enumerate(fan) if j != i), "rolled hub")
    picked: list[int] = []
    for i, j, _, _ in LIFTS:
        for t_end in (F(1, 2), F(51, 100)):
            ray = tuple(t_end*a+(1-t_end)*b for a, b in zip(H[i], H[j], strict=True))
            scores = tuple(dot(ray, f) for f in fan)
            winners = [k for k, score in enumerate(scores) if score == max(scores)]
            require(len(winners) == 1, "rolled tie")
            if t_end == F(1, 2):
                picked.append(winners[0])
            else:
                require(winners[0] == picked[-1], "winner changes within t interval")
        require(picked[-1] == 0 if i == 0 else picked[-1] in (i, j), "rolled cone")
    require(picked[-1] != picked[-2], "rolled borrowers still collide")


def main() -> None:
    count = transport(9 if "--mutate" in argv else 10)
    fork()
    print(f"exact: {count} integer transports; off-sphere union, all four strict forks, and rolled escape pass")


if __name__ == "__main__":
    main()
