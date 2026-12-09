"""Exact lower-band obstruction to a pure common 120-degree b partition."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from sys import stdout

from adaptive import census, pure_axis
from fans import require
from loans import common_axis
from skew import ZERO, Plane, Position, certify, orbit

R = Q(5657, 10000)
X_U, X_B, Y_U, Y_B = Q(5069, 10000), Q(251, 1000), Q(318, 1000), Q(467, 1000)
ETA, PHI = Q(21, 100), Q(17, 25)


def spin(p: Plane, t: Q) -> Plane:
    """Rotate by 2 arctan(sqrt(3)*t) in the equilateral basis."""
    a, b = p
    c, d = (1 - 3 * t * t) / (1 + 3 * t * t), 2 * t / (1 + 3 * t * t)
    return c * a + d * (a - 2 * b), c * b + d * (2 * a - b)


def _mul(c: Q, p: Plane) -> Plane:
    return c * p[0], c * p[1]


def stars() -> tuple[Position, ...]:
    """Return the three contacts, then ordered triples (centre, leaf-, leaf+)."""
    dirs = orbit((Q(1), ZERO))
    contacts = tuple((*_mul(R, p), ZERO, ZERO) for p in dirs)
    centre = Q(1), ZERO
    out: list[Position] = list(contacts)
    for w, shift in zip(dirs, (Q(1, 80), Q(1, 10**6), Q(-1, 80)), strict=True):
        v = spin(w, shift)
        out.append((*_mul(-Y_U, v), *_mul(Y_B, centre)))
        out.extend((*_mul(X_U, v), *_mul(X_B, spin(centre, t))) for t in (-PHI, PHI))
        centre = spin(centre, ETA)
    return tuple(out)


def _main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="check all patch deletions",
    )
    mutate = parser.parse_args().mutate
    points = stars()
    ins, r = certify(points, gram_den=1)
    expected = {(i, i + k) for i in (0, 3, 6) for k in (1, 2)}
    require(ins.edges == expected, "exact three disjoint two-leaf stars")
    deleted = tuple(tuple(sorted(set(range(5)) - a)) for a in ins.lists)
    require(not pure_axis(ins), "pure common axis blocked")
    require(common_axis(ins.points, ins.owners, ins.adj), "relabelled shared repair")
    passes = census(ins)
    require(passes["extensions"] > 0, "independent repair")
    stdout.write(
        f"stars: r={float(r):.9f} (exact ratio {r}); "
        f"{dict(passes)}, owners={ins.owners}, deleted={deleted}\n",
    )
    if mutate:
        for i in range(3, len(points)):
            sub, _ = certify(points[:i] + points[i + 1 :], gram_den=1)
            require(pure_axis(sub), "single deletion restores a pure common axis")
        stdout.write("All nine patch deletions restore a pure common axis.\n")


if __name__ == "__main__":
    _main()
