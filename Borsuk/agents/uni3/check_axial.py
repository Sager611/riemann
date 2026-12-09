"""Exact dyadic cover for the invariant shifted regular seven-fan."""

# ruff: noqa: INP001
import argparse
from fractions import Fraction as Q
from sys import exit as cli_exit

Interval = tuple[int, int]
Orbit = tuple[Interval, Interval, Interval]
Pair = tuple[Interval, Interval, Interval, Interval, Interval, Interval]

S = 1 << 12
DEN = 1000
P_LO, P_HI = 1069, 1070  # sqrt(8/7)
R_LO, R_HI = 1732, 1733  # sqrt(3)
BINS = 16
BUDGET = 1_000_000
ROOT_TOP: Orbit = ((0, S), (0, S // 2), (0, S // 2))
ROOT_BOTTOM: Orbit = ((-3 * S // 4, S), (-S // 2, S // 2), (0, S // 2))
CENTRES = (
    (0, 0, S*S), (S, 0, 3*S*S),
    (-S // 2, -S // 2, 3*S*S), (-S // 2, S // 2, 3*S*S),
)
WEIGHTS = (1, 2, 2, 1, 2, 2)


def minabs(interval: Interval, centre: int = 0) -> int:
    """Lower bound distance to a centre in grid units."""
    return max(0, interval[0] - centre, centre - interval[1])


def geometry(orbit: Orbit) -> bool:
    """Reject only if a ball constraint fails throughout this box."""
    s, h, k = orbit
    return any(
        minabs(s, x)**2 + 3*(minabs(h, y)**2 + k[0]**2) > lim
        for x, y, lim in CENTRES
    )


def top_cut(x: Orbit, y: Orbit, bin_index: int, shift: Q) -> bool:
    """Check necessary top-score inequalities at opposite directions."""
    s, h, k = x
    t, j, r = y
    if s[1] < h[0] or t[1] < j[0]:
        return True
    a, b = shift.as_integer_ratio()
    scale = b * DEN * BINS
    u = b*(P_HI*BINS*s[1] + R_HI*(bin_index + 1)*k[1]) - a*S*DEN*BINS
    v = b*(P_HI*BINS*t[1] - R_LO*bin_index*r[0]) - a*S*DEN*BINS
    if min(u, v) < 0:
        return True
    # u/scale, v/scale enclose S times the available scores U,V.
    # Multiply through by 7*BINS^2. Product uses the joint tetrahedron variance.
    tr = (BINS**2 - (bin_index + 1)**2) * scale**2
    return (7*BINS**2*u*u < 3*k[0]**2*tr
            or 7*BINS**2*v*v < 3*r[0]**2*tr
            or 7*BINS**2*u*v < 9*k[0]*r[0]*tr)


def bottom_cut(x: Orbit, y: Orbit, shift: Q) -> bool:
    """Check lower bounds for available top scores at opposite poles."""
    a, b = shift.as_integer_ratio()
    for sign, (s, h, k) in ((1, x), (-1, y)):
        ll = max(0, 2*s[0], -s[1] + 3*minabs(h))  # lower bound on 2SL
        term = R_LO*k[0] if sign > 0 else -R_HI*k[1]
        if b*(P_LO*ll + 2*term) > 2*a*S*DEN:
            return True
    return False


def diff(a: Interval, b: Interval) -> int:
    """Upper bound for absolute difference in grid units."""
    return max(abs(a[0] - b[1]), abs(a[1] - b[0]))


def split(box: Pair, idx: int, child: Interval) -> Pair:
    """Return one closed subdivision box."""
    a, b, c, d, e, f = (child if j == idx else v for j, v in enumerate(box))
    return a, b, c, d, e, f


def cover(shift: Q, bin_index: int) -> tuple[int, int]:
    """Return box count and strict squared maximum in normalized grid units."""
    top = bin_index >= 0
    root = ROOT_TOP if top else ROOT_BOTTOM
    stack: list[Pair] = [(*root, *root)]
    visits = bound = 0
    while stack:
        box = stack.pop()
        visits += 1
        if visits > BUDGET:
            cli_exit(f"box budget: {bin_index}")
        x, y = (box[0], box[1], box[2]), (box[3], box[4], box[5])
        dh = x[1][1] + y[1][1] if top else diff(x[1], y[1])
        d2 = diff(x[0], y[0])**2 + 3*(dh**2 + (x[2][1] + y[2][1])**2)
        if d2 < 3*S*S:
            bound = max(bound, d2)
            continue
        score_cut = top_cut(x, y, bin_index, shift) if top else bottom_cut(x, y, shift)
        if score_cut or geometry(x) or geometry(y):
            continue
        idx = max(range(6), key=lambda j: (box[j][1] - box[j][0]) * WEIGHTS[j])
        a, b = box[idx]
        m = (a + b) // 2
        if not a < m < b:
            cli_exit(f"unresolved at shift {shift}, bin {bin_index}: {box}")
        stack.extend(split(box, idx, v) for v in ((a, m), (m, b)))
    return visits, bound


def main() -> None:
    """Run the closed-box proof for both types of labels."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shift", type=Q, default=Q(2, 5))
    parser.add_argument("--case", choices=("top", "bottom", "both"), default="both")
    args = parser.parse_args()
    if not (7*P_LO**2 < 8*DEN**2 < 7*P_HI**2 and R_LO**2 < 3*DEN**2 < R_HI**2):
        cli_exit("invalid radical brackets")
    for j in range(-1, BINS):
        if (args.case == "top" and j < 0) or (args.case == "bottom" and j >= 0):
            continue
        count, bound = cover(args.shift, j)
        print(f"bin {j:2}: {count:7} boxes, D²≤{Q(bound, S*S)}", flush=True)


if __name__ == "__main__":
    main()
