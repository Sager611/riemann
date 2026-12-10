"""Exact strict verifier: 238 caps, all pairs, 441 old and ten folded cuts."""

# ruff: noqa: INP001
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "n7M"
sys.path.insert(0, str(SOURCE))
from check_restricted import (  # noqa: E402
    ALL,
    C,
    N,
    dot,
    le_dot,
    load,
    mixed_orbit_masks,
    outside_ball,
    outward_gram,
)

Cap = tuple[str, int]
Cut = tuple[Cap, ...]
BASE: Cut = (("z", 3), ("z", 5), ("z", 25), ("z", 81), ("w", 49))
STRICT = C - Fraction(1, 10**6)
TETRA = 4
CAP_COUNT = 238
CUT_COUNT = 451


def folded() -> list[Cut]:
    """Replace each pair in BASE with its Boolean union cap."""
    return [
        (*(cap for k, cap in enumerate(BASE) if k not in (i, j)), ("z", a | b))
        for (i, (_, a)), (j, (_, b)) in combinations(enumerate(BASE), 2)
    ]


def cuts() -> list[Cut]:
    """Generate the 441 specified cuts followed by the ten folded cuts."""
    ids = [1 << i for i in range(N)]
    old = [
        tuple(("w", a | i) for i in ids if not a & i)
        for a in range(1, ALL)
        if a.bit_count() in (2, 3, 4)
    ]
    old.extend(
        tuple(("z", ALL ^ (a ^ i)) for i in ids if a & i)
        for a in range(1, ALL)
        if a.bit_count() == TETRA
    )
    old.extend(tuple(("z", m) for m in row) for row in mixed_orbit_masks())
    return old + folded()


def verify(path: Path) -> None:
    """Reject unless all bounds hold at STRICT < C."""
    mandatory = load(path, {2, 3, 4, 5}, {2, 3})
    rays = {("z", m): r for r, m in mandatory[:126]}
    rays.update({("w", m): r for r, m in mandatory[126:]})
    selected = cuts()
    unique = {frozenset(cut) for cut in selected}
    if len(rays) != CAP_COUNT or len(selected) != CUT_COUNT or len(unique) != CUT_COUNT:
        sys.exit("bad cap or cut inventory")
    sq = STRICT**2
    for (r, a), (s, b) in combinations(mandatory, 2):
        d = dot(r, s)
        if a & b and d < 0 and d*d > sq*dot(r, r)*dot(s, s):
            sys.exit(f"shared pair not certified: {a},{b}")
        if a | b == ALL and not le_dot(r, s, 2*sq - 1):
            sys.exit(f"disjoint pair not certified: {a},{b}")
    scale = (C / STRICT)**2
    for cut in selected:
        g = outward_gram([rays[key] for key in cut])
        scaled = [[x * scale for x in row] for row in g]
        if outside_ball(scaled, tuple(range(len(cut)))):
            sys.exit(f"hull not certified: {cut}")
    sys.stdout.write(f"{CAP_COUNT} caps; all pairs + {CUT_COUNT} cuts at c={STRICT}\n")


if __name__ == "__main__":
    if len(sys.argv[1:]) != 1:
        sys.exit("usage: verify_strong.py ASSIGNMENT.json")
    verify(Path(sys.argv[1]))
