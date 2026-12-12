"""Replay the three-class certificate and its exact full-scope residual."""

# ruff: noqa: INP001
import argparse
import sys
from fractions import Fraction
from functools import reduce
from math import isqrt
from operator import or_
from pathlib import Path
from typing import Final

from audit import (
    FRONTIER,
    STRICT,
    TARGET,
    Ray,
    enlarged,
    ids_for,
    private_family,
    probe,
)
from families import FULL, LABELS, TRIPLE, Cut, triangle
from replay import use_local_library

# isort: split
from check_coupled import Coverage
from check_restricted import dot
from cut_family import private_bits
from verify_family import Replay

PRIVATE: Final = (7, 11, 67)
OPTIONAL: Final = 112
SCALE: Final = 1 << 32
OLD_MIXED: Final[Cut] = (("z", 116), ("z", 62), ("w", 29))
FAILED: Final[Cut] = (("z", 124), ("z", 110), ("z", 109))
PROBE: Final[Ray] = (567111, 1653770, -890509, -984110, 1536260, -827653, -1054869)
HULLS: Final = (
    ("T(112)", triangle(OPTIONAL), (287381, 1945380, 1961543)),
    ("old Boolean hit", FRONTIER, (1464625, 1456038, 1273640)),
    ("old mixed hit", OLD_MIXED, (1669675, 1003021, 1521608)),
)


def exact_hit(r: Replay, cut: Cut, q: Ray, c: Fraction) -> int:
    """Verify minimality and signed strict squared inequalities directly."""
    masks = [m for _, m in cut]
    privates = private_bits(masks)
    if reduce(or_, masks) != FULL or not all(m & privates for m in masks):
        sys.exit(f"not a minimal cut: {cut}")
    if len(q) != len(LABELS) or not any(q) or sum(q) != 0:
        sys.exit("invalid probe ray")
    norm = dot(q, q)
    for j in ids_for(r, cut):
        ray = r.rays[j]
        d = dot(ray, q)
        if d <= 0 or (c.denominator * d) ** 2 <= c.numerator**2 * norm * dot(ray, ray):
            sys.exit(f"no strict common hit on {cut}")
    return privates


def hull_control(r: Replay, cut: Cut, weights: tuple[int, ...]) -> None:
    """Check a rational convex combination of outward-scaled rays."""
    ids = ids_for(r, cut)
    mass = sum(weights)
    if len(weights) != len(ids) or mass <= 0 or min(weights) < 0:
        sys.exit(f"invalid hull weights on {cut}")
    scales = [Fraction(SCALE * w, mass * isqrt(SCALE**2 * r.norms[j]))
              for j, w in zip(ids, weights, strict=True)]
    norm = sum((sum(a * r.rays[j][i] for j, a in zip(ids, scales, strict=True))) ** 2
               for i in range(len(LABELS)))
    if norm > r.t**2:
        sys.exit(f"rational hull control failed on {cut}")


def target(path: Path) -> None:
    """Traverse all cuts at target, including mixed cuts, without early exit."""
    r = Coverage(path, TARGET, "full")
    bad = r.collect()
    mask = exact_hit(r, FAILED, PROBE, TARGET)
    if frozenset(FAILED) not in bad:
        sys.exit("full separator missed the pinned strict hit")
    sys.stdout.write(f"full target scan: {r.prefixes} prefixes, {len(bad)} unverified; "
                     f"strict hit {FAILED}, private mask {mask}, Q={PROBE}\n")
    for cut in sorted(tuple(sorted(c)) for c in bad):
        if len(cut) == TRIPLE and {kind for kind, _ in cut} == {"z", "w"}:
            q = probe(r, ids_for(r, cut))
            if q is not None:
                mask = exact_hit(r, cut, q, TARGET)
                sys.stdout.write(f"strict mixed hit {cut}, "
                                 f"private mask {mask}, Q={q}\n")
                return
    sys.exit("no exact mixed failure found")


def main() -> None:
    """Check the proposed table, or reject the sign-reversed target probe."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("--opposite", action="store_true")
    args = cli.parse_args()
    use_local_library()
    if args.opposite:
        exact_hit(Replay(args.path, TARGET, "full"), FAILED,
                  tuple(-x for x in PROBE), TARGET)
        return
    extra = tuple(cut for m in PRIVATE for cut in private_family(m))
    enlarged(args.path, STRICT, extra)
    r = Replay(args.path, STRICT, "full")
    for name, cut, weights in HULLS:
        hull_control(r, cut, weights)
        sys.stdout.write(f"separate hull certificate for {name} at {STRICT}: "
                         f"{cut}\n")
    target(args.path)


if __name__ == "__main__":
    main()
