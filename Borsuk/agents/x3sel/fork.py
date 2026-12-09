"""Exact reserve-only trap for arbitrary first pair, below the loan cutoff."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from collections.abc import Sequence
from fractions import Fraction as Q
from sys import stdout

from adaptive import census, first_extension
from fans import require
from packed import colours, options, touches
from skew import ZERO, Position, certify, orbit
from stars import PHI, X_B, X_U, Y_B, Y_U, R, spin
from third import Instance


def fork(*, phi: Q = PHI, centre_u: Q = Y_U) -> tuple[Position, ...]:
    """Leaves at ±phi, opposed centres slightly to either side of the bisector."""
    contacts = tuple((a, b, ZERO, ZERO) for a, b in orbit((R, ZERO)))
    u, v = (-centre_u, ZERO), (X_B, ZERO)
    twins = tuple((*spin(u, t), Y_B, ZERO) for t in (Q(1, 1000), Q(-1, 1000)))
    leaves = tuple((X_U, ZERO, *spin(v, t)) for t in (-phi, phi))
    return contacts + twins + leaves


def no_window(ins: Instance, members: Sequence[int]) -> bool:
    """Keep the first patterns: twin owners 2 and 1 use reserves 3 and 4."""
    _, opts = options(ins.points, ins.owners, ins.adj)
    a, b = (sum(1 << i for i, j in enumerate(members) if j == k) for k in (0, 1))
    require(any(f.r3 == a and not f.r4 for f in opts[2]), "first-order realizability")
    require(any(f.r4 == b and not f.r3 for f in opts[1]), "second-order realizability")
    require(not touches(a, b, ins.adj), "independent first pair")
    return not any(
        not (touches(a, f.r3, ins.adj) or touches(b, f.r4, ins.adj)) for f in opts[0]
    )


def _main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="check all patch deletions",
    )
    mutate = parser.parse_args().mutate
    pts = fork()
    ins, r = certify(pts, gram_den=1)
    require(ins.owners == (2, 1, 0, 0), "strict owners")
    require(ins.edges == {(a, b) for a in (0, 1) for b in (2, 3)}, "the exact fork")
    require(no_window(ins, range(4)), "no compatible third axis at fixed first pair")
    win = first_extension(ins)
    require(win is not None, "unfrozen repair")
    if win is None:
        return
    assignment = colours(win, ins.owners, 0)
    stats = census(ins)
    deletions = tuple(tuple(sorted(set(range(5)) - a)) for a in ins.lists)
    stdout.write(
        f"fork: r={r}; deletions={deletions}; {dict(stats)}; repair={assignment}\n",
    )
    if mutate:
        for k in range(4):
            sub, _ = certify(pts[: k + 3] + pts[k + 4 :], gram_den=1)
            require(
                not no_window(sub, tuple(j for j in range(4) if j != k)),
                "deleting any one patch vertex restores the third window",
            )
        stdout.write("All four patch deletions restore the third reserve window.\n")


if __name__ == "__main__":
    _main()
