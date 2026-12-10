"""Exact rational box exclusion of a far K4 on two monochromatic pairs."""

from fractions import Fraction as Q
from sys import argv
from typing import TypeAlias

from chain_check import GAP, B, C, require

Bounds: TypeAlias = tuple[Q, Q]
Box: TypeAlias = tuple[Bounds, ...]
K = Q(3, 16) + C**2 / 2 - C / 4
A0, A1 = Q(-1, 50), Q(7, 16)
G0, G1 = Q(1, 2) - K, 1 + 2 * C


def height(a: Q) -> Q:
    """Upper bound on absolute height from the two opposite gates."""
    return min(1 - B, (G0 + G1 * a) / (2 * B))


def smin(x: Bounds) -> Q:
    """Exact minimum of the square over one closed interval."""
    a, b = x
    return 0 * a if a <= 0 <= b else min(a*a, b*b)


def prodmax(x: Bounds, y: Bounds) -> Q:
    """Exact maximum of a bilinear product over two closed intervals."""
    return max(a * b for a in x for b in y)


def initial_box() -> Box:
    """Use anchor-slack ℓ² ≤ ℓ¹² to exclude a ≤ −1/50."""
    lo, hi = -A0, Q(1, 8)
    require(0 < height(A0) and height(A0)**2 < min(8*t - 28*t*t for t in (lo, hi)), "bad negative-slack cut")
    return ((A0, A1),) * 4


def tighten(box: Box, total: Q) -> Box | None:
    """Clamp upper endpoints using the sum bound, or reject a contradictory box."""
    excess = total - sum(a for a, _ in box)
    if excess < 0:
        return None
    return tuple((a, min(b, a + excess)) for a, b in box)


def excludes(box: Box, deficit: Q) -> bool:
    """Disprove necessary product constraints without branching on the heights."""
    cap = tuple(height(b) for _, b in box)
    peak = tuple((1 - 2*h*h + 8*smin(x)) / (1 + 8*x[1]) for h, x in zip(cap, box, strict=True))
    if min(peak) <= 0:
        raise ValueError("nonpositive peak bound")

    def slack(i: int, j: int) -> Q:
        return deficit + 8 * prodmax(box[i], box[j])

    def demand(i: int, j: int) -> Q:
        return max(Q(0), peak[i] * peak[j] - slack(i, j))

    w, z = slack(0, 1), slack(2, 3)
    if min(w, z) < 0:
        return True
    p, q = demand(0, 2), demand(1, 3)
    return p > 2 * cap[0] * cap[2] or q > 2 * cap[1] * cap[3] or p*q > w*z


def check(deficit: Q, budget: int = 60000) -> int:
    """Verify a deterministic closed cover; reaching the limit is never success."""
    total = Q(1, 4) + 3*deficit/2
    todo = [initial_box()]
    visited = 0
    while todo:
        vertices = todo.pop()
        visited += 1
        require(visited <= budget, "box budget exhausted without exclusion")
        box = tighten(vertices, total)
        if box is None or excludes(box, deficit):
            continue
        i = max(range(4), key=lambda j: box[j][1] - box[j][0])
        a, b = box[i]
        require(b - a > Q(1, 4096), "unexcluded box at mesh floor")
        m = (a + b)/2
        todo.extend(((*box[:i], (a, m), *box[i+1:]), (*box[:i], (m, b), *box[i+1:])))
    return visited


def main() -> None:
    """Replay at the common cutoff floor; lower-cap mutation must not certify."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    delta = Q(1, 10) if argv[1:] else 1 - GAP
    n = check(delta)
    print(f"No paired K4 at squared cutoff ≥ {1-delta} ({n} exact slack boxes)")


if __name__ == "__main__":
    main()
