"""Exact lower-band candidate from a tilted two-harmonic curve."""

# ruff: noqa: INP001
from fractions import Fraction as Q
from sys import stdout

from adaptive import first_extension, pure_axis
from fans import require
from loans import common_axis, loan_signs
from packed import colours
from skew import ZERO, Position, _owner, certify, orbit
from third import Instance

A, B, R = Q(800, 2041), Q(840, 2041), Q(1160, 2041)
TILTS = ((Q(7, 25), Q(24, 25)), (Q(8, 17), Q(15, 17)))
STRETCH = (Q(3, 5), Q(4, 5))
type Tilt = tuple[Q, Q]
STEPS = 60


def _curve(t: Q) -> Position:
    c, d = (1 - 3 * t * t) / (1 + 3 * t * t), 2 * t / (1 + 3 * t * t)
    c2, d2 = c * c - 3 * d * d, -2 * c * d
    return A * (c2 + d2), A * 2 * d2, B * (c + d), B * 2 * d


def _tilt(p: Position, x: Tilt, y: Tilt) -> Position:
    a, b, c, d = p
    ax, cx = a - b / 2, c - d / 2
    h, k = x
    h2, k2 = y
    uy, by = h2 * b + k2 * d, k2 * b - h2 * d
    return h * ax + k * cx + uy / 2, uy, k * ax - h * cx + by / 2, by


def points(x: Tilt, y: Tilt) -> tuple[Position, ...]:
    """Place one exact finite sample and the proposed supporting triangle."""
    require(
        all(h * h + k * k == 1 for h, k in (x, y)) and A * A + B * B == R * R,
        "normalization",
    )
    contacts = tuple((a, b, ZERO, ZERO) for a, b in orbit((R, ZERO)))
    pool: set[Position] = set()
    for j in range(STEPS):
        a, b, c, d = _curve(Q(j, STEPS))
        pool.update(
            _tilt((*u, *v), x, y)
            for u, v in zip(orbit((a, b)), orbit((c, d)), strict=True)
        )
    extras = (z for z in pool - set(contacts) if _owner(z) is not None)
    return contacts + tuple(sorted(extras))


def short_count(ins: Instance) -> int:
    """Count far edges with shorter b angle strictly less than 120 degrees."""
    out = 0
    for i, j in ins.edges:
        a, b = ins.points[i][2:]
        c, d = ins.points[j][2:]
        dp = 2 * a * c + 2 * b * d - a * d - b * c
        if dp >= 0 or dp * dp < (a * a - a * b + b * b) * (c * c - c * d + d * d):
            out += 1
    return out


def _main() -> None:
    low = TILTS[0]
    profiles = (*((t, t) for t in TILTS), (STRETCH, low), (low, STRETCH))
    for x, y in profiles:
        try:
            ins, r = certify(points(x, y), gram_den=1)
        except ValueError as e:
            if x == y or str(e) != "diameter":
                raise
            stdout.write(f"harmonic {x[0]}/{y[0]}: contact cap fails\n")
            continue
        ans = first_extension(ins)
        if ans is not None:
            require(loan_signs(ans, ins.owners, ins.adj, ins.lists) == 0, "no loans")
            cs = colours(ans, ins.owners, 0)
            require(all(cs[i] != cs[j] for i, j in ins.edges), "proper")
            require(all(c in a for c, a in zip(cs, ins.lists, strict=True)), "lists")
        stdout.write(
            f"harmonic {x[0]}/{y[0]}: r={float(r):.9f}, patch={len(ins.points)}, "
            f"far={len(ins.edges)}, short={short_count(ins)}, "
            f"independent={ans is not None}, "
            f"shared={common_axis(ins.points, ins.owners, ins.adj)}, "
            f"pure common={pure_axis(ins)}\n",
        )


if __name__ == "__main__":
    _main()
