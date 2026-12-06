"""R105: exact two-orbit and six-score checks; see rounds/R105.md for the rule."""

from fractions import Fraction
from itertools import combinations_with_replacement
from sys import stdout

F = Fraction
Plane = tuple[F, F]  # (s, t) represents (sqrt(3)*s, t) in the contact plane
Ring = tuple[Plane, F]
_CONTACTS: tuple[Plane, ...] = (
    (F(1, 3), F(0)),
    (F(-1, 6), F(1, 2)),
    (F(-1, 6), F(-1, 2)),
)
_W: Plane = (F(1, 12), F(1, 4))
_V: Plane = (F(7, 30), F(-1, 10))


def _dot(p: Plane, q: Plane) -> F:
    return 3 * p[0] * q[0] + p[1] * q[1]


def _d2(a: Ring, b: Ring) -> F:
    """Maximum squared distance over both transverse spheres (also for a=b)."""
    (s, t), r = a
    (u, v), h = b
    return 3 * (s - u) ** 2 + (t - v) ** 2 + (r + h) ** 2


def _sign(x: F) -> int:
    return int(x > 0) - int(x < 0)


def _surd(x: F, y: F) -> int:
    """Sign of x+y*sqrt(3); square only after checking signs."""
    if x * y >= 0:
        return _sign(x) or _sign(y)
    return _sign(x) * _sign(x * x - 3 * y * y)


def _gaps(w: Plane, k: F, z: F, h: F) -> tuple[int, ...]:
    """Signs of A0 minus (A1,A2,B0,B1,B2) at b=k*(z*c+h*f0)."""
    a = 2 * _dot(_CONTACTS[0], w)
    top = tuple(_sign(a - 2 * _dot(p, w)) for p in _CONTACTS[1:])
    bottom = tuple(_surd(2 * k * (z - h * f), a) for f in (F(1), F(-1, 2), F(-1, 2)))
    return top + bottom


def checks(r: F, s: F, z: F, h: F) -> dict[str, bool]:
    """Check admissibility, equality and score signs without floating point."""
    a, b = (_W, r), (_V, s)
    contacts = tuple((p, F(0)) for p in _CONTACTS)
    rings = (*contacts, a, b)
    return {
        "radii and direction": min(r, s) >= 0 and z * z + h * h == 1,
        "ball": all(_dot(w, w) + k * k == F(1, 3) for w, k in rings),
        "diameter": max(_d2(i, j) for i, j in combinations_with_replacement(rings, 2))
        == 1,
        "first contact distances": tuple(_d2(a, p) for p in contacts)
        == (F(1, 2), F(1, 2), 1),
        "second contact distances": tuple(_d2(b, p) for p in contacts)
        == (F(1, 5), 1, F(4, 5)),
        "opposite directions attain one": _d2(a, b) == 1,
        "A0 ties A1 only": _gaps(_W, r, z, h) == (0, 1, 1, 1, 1),
        "A0 strictly wins at second point": _gaps(_V, -s, z, h) == (1,) * 5,
        "A0 strictly wins at p0": _gaps(_CONTACTS[0], F(0), z, h) == (1,) * 5,
    }


if __name__ == "__main__":
    for label, valid in checks(F(1, 2), F(2, 5), F(3, 5), F(4, 5)).items():
        if not valid:
            raise SystemExit(label)
    stdout.write(
        "PASS: 5 rings, 15 orbit pairs; unit pair; exact A0 gaps (0++++), (+++++).\n",
    )
