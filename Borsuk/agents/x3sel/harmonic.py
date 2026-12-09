"""Exact lower-band candidate from a tilted two-harmonic curve."""
# ruff: noqa: INP001
from fractions import Fraction as Q
from sys import stdout

from fans import require
from loans import common_axis, loan_signs
from packed import colours

from adaptive import first_extension, pure_axis
from skew import ZERO, Position, _owner, certify, orbit
from third import Instance

A, B, R = Q(800, 2041), Q(840, 2041), Q(1160, 2041)
TILTS = ((Q(7, 25), Q(24, 25)), (Q(8, 17), Q(15, 17)))
STEPS = 60


def _curve(t: Q, h: Q, k: Q) -> Position:
    c, d = (1-3*t*t)/(1+3*t*t), 2*t/(1+3*t*t)
    c2, d2 = c*c-3*d*d, -2*c*d
    a, b = A*(c2+d2), A*2*d2
    e, f = B*(c+d), B*2*d
    return h*a+k*e, h*b+k*f, k*a-h*e, k*b-h*f


def points(h: Q, k: Q) -> tuple[Position, ...]:
    """Place one exact finite sample and the actual supporting triangle."""
    require(h*h+k*k == 1 and A*A+B*B == R*R, "normalization")
    # Min over t of h*A*cos(2t)+k*B*cos(t), where the quadratic vertex is interior.
    require(k*B <= 4*h*A and 2*R*R+2*R*(h*A+(k*B)**2/(8*h*A)) <= 1,
            "polar contact cap")
    contacts = tuple((x, y, ZERO, ZERO) for x, y in orbit((R, ZERO)))
    pool: set[Position] = set()
    for j in range(STEPS):
        a, b, c, d = _curve(Q(j, STEPS), h, k)
        pool.update((*u, *v) for u, v in zip(orbit((a, b)), orbit((c, d)), strict=True))
    return contacts + tuple(sorted(x for x in pool - set(contacts) if _owner(x) is not None))


def short_count(ins: Instance) -> int:
    """Count far edges with shorter b angle strictly less than 120 degrees."""
    out = 0
    for i, j in ins.edges:
        a, b = ins.points[i][2:]
        c, d = ins.points[j][2:]
        dp = 2*a*c+2*b*d-a*d-b*c
        if dp >= 0 or dp*dp < (a*a-a*b+b*b)*(c*c-c*d+d*d):
            out += 1
    return out


def _main() -> None:
    for h, k in TILTS:
        ins, r = certify(points(h, k), gram_den=1)
        ans = first_extension(ins)
        if ans is not None:
            require(loan_signs(ans, ins.owners, ins.adj, ins.lists) == 0, "no loans")
            cs = colours(ans, ins.owners, 0)
            require(all(cs[i] != cs[j] for i, j in ins.edges), "proper")
            require(all(c in a for c, a in zip(cs, ins.lists, strict=True)), "lists")
        stdout.write(f"harmonic {h}: r={float(r):.9f}, patch={len(ins.points)}, "
                     f"far={len(ins.edges)}, short={short_count(ins)}, "
                     f"independent={ans is not None}, "
                     f"shared={common_axis(ins.points, ins.owners, ins.adj)}, "
                     f"pure common={pure_axis(ins)}\n")


if __name__ == "__main__":
    _main()
