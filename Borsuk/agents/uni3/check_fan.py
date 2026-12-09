"""Check the exact constants in REVIEW_REQUEST.md, not its geometric arguments."""

import argparse
from fractions import Fraction as Q
from itertools import combinations

Pair = tuple[Q, Q]


def require(label: str, *, condition: bool) -> None:
    """Fail closed, including under python -O."""
    if not condition:
        raise SystemExit(label)


def sq(a: Pair, b: Pair) -> Q:
    """Squared W-distance in the convention (a√3,b)."""
    return 3 * (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def fixed_phase() -> None:
    """Check admissibility of generators and the two endpoint score gaps."""
    zero = (Q(0), Q(0))
    contacts = [(Q(1, 3), Q(0)), (Q(-1, 6), Q(1, 2)), (Q(-1, 6), Q(-1, 2))]
    x, y = (Q(1, 12), Q(1, 4)), (Q(7, 30), Q(-1, 10))
    r, s = Q(1, 2), Q(2, 5)
    radius2 = Q(1, 3)
    edges = {sq(a, b) for a, b in combinations(contacts, 2)}
    require("contact edges", condition=edges == {1})
    require("contact radii", condition=all(sq(p, zero) == radius2 for p in contacts))
    require("orbit radii", condition=sq(x, zero) + r*r == sq(y, zero) + s*s == radius2)
    require("x at 60 degrees", condition=x[1] == 3*x[0] > 0)
    require("x contact bound", condition=sq(x, zero) == radius2 / 4)
    require("y contact boundary", condition=max(sq(y, p) + s*s for p in contacts) == 1)
    require("cross-orbit diameter", condition=sq(x, y) + (r + s)**2 == 1)
    require("same-orbit diameters", condition=0 < s < r == Q(1, 2))
    tan_d = -y[1] / (3 * y[0])  # tan δ / √3.
    denom = 1 + 3 * tan_d**2
    c2, s2 = (1 - 3 * tan_d**2) / denom, 2 * tan_d / denom
    require("delta in (0, 30 degrees)", condition=0 < tan_d < Q(1, 3))
    ac, bs = x[0] / r + y[0] / s, x[1] / r + y[1] / s
    lambda2, h02 = Q(7, 2), Q(21, 16)
    for cosine, sine_scaled in ((Q(1), Q(0)), ((c2 + 3 * s2) / 2, (c2 - s2) / 2)):
        z = ac * cosine + bs * sine_scaled
        require("phase endpoint score", condition=z > 0 and lambda2 * 3 * z*z > 4 * h02)
    h2_max = lambda2 * max(sq(x, zero) / r**2, sq(y, zero) / s**2)
    require("tilt bound", condition=h2_max < 4)


def adaptive_phase(weight: Q) -> None:
    """Check the arc construction and its strict score gap at the minimum weight."""
    s, u2, radius2 = Q(4, 9), Q(35, 324), Q(1, 3)
    cos_theta = Q(3, 4)
    require("arc radius", condition=u2 + s**2 == Q(11, 36) < radius2 and s < Q(1, 2))
    require("central-arc edge", condition=u2 + (Q(1, 2) + s)**2 == 1)
    require("cross-arc bound", condition=4*u2*(1 - cos_theta**2) + 4*s**2 == Q(47, 48))
    sqrt21_lower, sqrt21_upper = Q(32, 7), Q(23, 5)
    require("surds bracketed", condition=sqrt21_lower**2 < 21 < sqrt21_upper**2)
    c2_lower, c2_upper = (30 + 6 * sqrt21_lower) / 64, (30 + 6 * sqrt21_upper) / 64
    gap = 1 - radius2 - u2 - s**2
    require("arc contact bound", condition=gap > 0 and gap**2 > 4*radius2*u2*c2_upper)
    score_ok = weight**2 * u2 * c2_lower > (Q(7, 4) * s)**2
    require("arc score gap", condition=weight > 0 and score_ok)


def main() -> None:
    """Check fixed and adaptive phase arguments (default lower weight 5/2)."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weight", type=Q, default=Q(5, 2))
    args = parser.parse_args()
    fixed_phase()
    adaptive_phase(args.weight)
    print("Exact generator geometry and score bounds: OK")


if __name__ == "__main__":
    main()
