"""Exact constants and the upper-row single-reserve obstruction F9."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import floor
from sys import stdout

from adaptive import census
from fans import Point, _orbit, require
from packed import colours, options, triangles
from skew import CUT
from stars import spin
from third import Instance

T = Q(999, 1000)
THIRD = Q(1, 3)
LAMBDA = Q(993, 1000)
DRIFT = Q(1, 240)


def constants() -> None:
    """Check all strict rational margins in the transport and triangle arguments."""
    delta = Q(1, 180)
    pm, pp = Q(157, 50), Q(22, 7)
    require(Q(57, 100) ** 2 < CUT < THIRD < Q(7, 12) ** 2, "rational radius brackets")
    cos_m_bound = -Q(1, 2) + delta**2 / 4 - Q(43, 50) * (delta - delta**3 / 6)
    require(Q(43, 50) ** 2 < Q(3, 4), "sqrt(3)/2 lower bound")
    require(cos_m_bound < 1 - 1 / (2 * CUT), "gap delta")
    require(Q(7, 12) * delta + (THIRD - CUT) / Q(114, 100) < DRIFT, "contact drift")
    alpha = LAMBDA
    margin = (1 - alpha) / 3 - (THIRD - CUT) - alpha**2 * DRIFT**2 / (1 - alpha**2)
    require(margin > 0, "transport clears polar constraints")
    cos83_lower = 7 * pm / 180 - (7 * pp / 180) ** 3 / 6
    require(cos83_lower / 8 > 1 - alpha**2, "angular compensation")
    triad = (1 - (pp / 12) ** 2 / 2) / 4 - Q(7, 6) * (8 * pp / 180)
    require(
        triad > Q(39, 500) and Q(39, 500) ** 2 > 3 - 3 * T * T, "triangle projection",
    )
    require(Q(1, 8) > 4 * (3 - 3 * T * T), "far twin exclusion")
    require(CUT < T * T / 3, "triangle-free lower band")
    stdout.write(f"Margins: transport {float(margin):.7f}; triad {float(triad):.7f}\n")


def sample() -> tuple[Point, ...]:
    """Three pole plus short-safe-pair orbits, in the code's Gram-1/3 frame."""
    b = Q(99_902_000)
    u = Q(1, 10_000)
    a, c = spin((Q(0), b), u)
    d, e = spin((-b, -b), -u)
    return (
        *_orbit((1000, 0, 99_970_000, 0)),
        *_orbit((1000, 0, floor(a), floor(c))),
        *_orbit((1000, 0, floor(d), floor(e))),
    )


def _restricted(ins: Instance) -> bool:
    _, opts = options(ins.points, ins.owners, ins.adj)
    for fs in opts:
        for fan in tuple(fs):
            require(not fan.active, "all fans loan-free on F9")
            if fan.r3 and fan.r4:
                del fs[fan]
    return next(triangles(opts, ins.adj), None) is not None


def _main(*, mutate: bool) -> None:
    constants()
    pts = sample()
    ins = Instance.from_points(pts)
    require(ins.owners == (0, 1, 2) * 3, "strict owners")
    require(all(a == frozenset(range(5)) for a in ins.lists), "actual lists full")
    require(not _restricted(ins), "single-reserve selector fails")
    _, opts = options(ins.points, ins.owners, ins.adj)
    split = next(
        (
            fs
            for fs in triangles(opts, ins.adj)
            if sum(bool(f.r3 and f.r4) for f in fs) == 1
        ),
        None,
    )
    require(split is not None and not any(f.active for f in split), "one split repairs")
    if split is not None:
        stdout.write(
            f"F9 {dict(census(ins))}; single split={colours(split, ins.owners, 0)}\n",
        )
    if mutate:
        for i in range(len(pts)):
            sub = Instance.from_points(pts[:i] + pts[i + 1 :])
            require(_restricted(sub), "one patch deletion repairs the restriction")
        stdout.write("All nine deletions repair the single-reserve restriction.\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="test patch deletions")
    _main(mutate=parser.parse_args().mutate)
