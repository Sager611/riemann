"""Exact constants for independent nonanchor contacts on the retained hull."""

from fractions import Fraction as Q
from itertools import combinations
from sys import argv

from chain_check import T2, B, C, H, old_unit, require, sites
from chain_check import I as Interval


def main() -> None:
    """Reject every type of nonanchor triangle with an old unit edge."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    k = Q(3, 16) + C*C/2 - C/4
    gate = Q(1, 2) + k + C
    require(2*C < 1 < 6*C, "gate inequalities require both coefficient signs")
    require(0 < H.lo <= H.hi < B < 1, "wrong gate/layer height order")
    ratio = H / Interval.p(B)
    slope = Interval.p(1) - ratio * Interval.p(1+2*C)
    require(slope.lo >= 0, "complementary-layer slack monotonicity failed")
    layer = (Interval.p(Q(1, 2) + Q(3, 16)) + H.square() + ratio * Interval.p(Q(1, 2)-k)
             + slope * Interval.p(Q(1, 8))).hi
    p = sites()
    legs = B-H.lo
    matched = Q(0)
    old = set(range(8, 28))
    edges = {(i, j) for i, j in combinations(sorted(old), 2) if old_unit(p, i, j)}
    gates = {8, 13, 18, 23}
    for i, j in edges:
        if (i in gates) == (j in gates):
            continue
        mu = tuple((a.lo + b.lo)/2 for a, b in zip(p[i][:8], p[j][:8], strict=True))
        require(sum(mu) == 1 and min(mu) > 0, "matched midpoint outside the anchor simplex")
        cap = Q(3, 4) + sum(x*x for x in mu)/2 + legs**2/4 + (1-B)*legs
        matched = max(matched, cap)
    targets = (Q(984, 1000), Q(939, 1000), Q(991, 1000)) if not argv[1:] else (Q(49, 50),) * 3
    require(all(value < cap < T2 for value, cap in zip((gate, layer, matched), targets, strict=True)),
            "cannot certify the common-neighbour exclusion")
    alpha = max(len(s) for n in range(1, 11) for s in combinations(sorted(old), n)
                if all((i, j) not in edges for i, j in combinations(s, 2)))
    require(alpha == 9, "unexpected old independent-set size")
    print(f"Squared caps gate/gate {float(gate):.8f}, layer/layer {float(layer):.8f}, matched {float(matched):.8f}")
    print("Each outside point has at most nine nonanchor parent neighbours, pairwise independent")


if __name__ == "__main__":
    main()
