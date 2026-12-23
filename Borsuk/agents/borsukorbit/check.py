"""Rational interval replay of three simultaneous strict Open3 conflicts."""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from sys import stdout

_SCALE = 10**28


@dataclass(frozen=True)
class Interval:
    """Closed rational interval."""

    lo: Q
    hi: Q

    def __add__(self, y: "Interval") -> "Interval":
        """Add endpoints."""
        return Interval(self.lo + y.lo, self.hi + y.hi)

    def __neg__(self) -> "Interval":
        """Reflect the interval."""
        return Interval(-self.hi, -self.lo)

    def __sub__(self, y: "Interval") -> "Interval":
        """Add the reflected interval."""
        return self + -y

    def __mul__(self, y: "Interval") -> "Interval":
        """Multiply with endpoint signs."""
        p = self.lo * y.lo, self.lo * y.hi, self.hi * y.lo, self.hi * y.hi
        return Interval(min(p), max(p))

    def __truediv__(self, y: "Interval") -> "Interval":
        """Divide by a positive interval."""
        _need(y.lo > 0, "nonpositive interval denominator")
        return self * Interval(1 / y.hi, 1 / y.lo)

    def sqrt(self) -> "Interval":
        """Outward-rounded square root, with no floating point."""
        _need(self.lo >= 0, "negative square-root interval")
        lo = isqrt(self.lo.numerator * _SCALE**2 // self.lo.denominator)
        hi = isqrt(self.hi.numerator * _SCALE**2 // self.hi.denominator) + 1
        return Interval(Q(lo, _SCALE), Q(hi, _SCALE))


def _need(ok: bool, reason: str) -> None:  # noqa: FBT001
    if not ok:
        raise SystemExit(reason)


def _i(n: int, d: int = 1) -> Interval:
    q = Q(n, d)
    return Interval(q, q)


@dataclass(frozen=True)
class Z:
    """Complex interval."""

    r: Interval
    j: Interval

    def __mul__(self, y: "Z") -> "Z":
        """Complex product."""
        return Z(self.r * y.r - self.j * y.j, self.r * y.j + self.j * y.r)

    def __neg__(self) -> "Z":
        """Reverse the direction."""
        return Z(-self.r, -self.j)

    def conj(self) -> "Z":
        """Conjugate."""
        return Z(self.r, -self.j)

    def scale(self, x: Interval) -> "Z":
        """Multiply by a real interval."""
        return Z(self.r * x, self.j * x)


@dataclass(frozen=True)
class Site:
    """Unit-normalized row site with a marked owner and a bearing."""

    w: Z
    b: Z
    owner: int
    bearing: Z


_ONE = Z(_i(1), _i(0))
_ZERO = Z(_i(0), _i(0))
_ROOT = Z(_i(1, 2), _i(3).sqrt() / _i(2))
_L = _ROOT * _ROOT
_L2 = _L * _L
_FAN = (_ONE, _L, _L2, _ONE)
_OWNERS = (2, 2, 0, 0)
_LOCAL_EDGES = ((0, 1), (0, 2), (2, 3))
_RETURNS = frozenset((3, 9))


def _dot(x: Site, y: Site) -> Interval:
    return (x.w.conj() * y.w).r + (x.b.conj() * y.b).r


def _unit_cos(c: Interval) -> Z:
    return Z(c, (_i(1) - c * c).sqrt())


def _turn(n: int) -> Z:
    return Z(_i(n * n - 1, n * n + 1), _i(2 * n, n * n + 1))


def _path(a: Interval, w: Z, z: Z, turn: Z) -> tuple[Site, ...]:
    b2 = _i(1) - a * a
    b = b2.sqrt()

    def sep(h: Z) -> Z:
        return _unit_cos((-_i(1, 2) - a * a * h.r) / b2)

    u, u_y, v = sep(_L * (w * w).conj()), sep(_L * (z * z).conj()), sep(_L * w * z)
    delta = _L * v.conj()
    _need(delta.r.lo > 0 and delta.j.lo > 0, "strict short middle bearing")
    if w == z:
        excess = u * v * _L2.conj()
        _need(excess.r.lo > 0 and excess.j.lo > 0, "outer-return slack U-L > L-V")
    e = ((_i(1) + delta.r) / _i(2)).sqrt()
    half = Z(e, delta.j / (_i(2) * e))
    q = turn * half
    bearings = q, q * u.conj(), q * v, q * v * u_y.conj()
    horizontal = -w, _ROOT.conj() * w.conj(), _ROOT * z.conj(), _ROOT.conj() * z
    return tuple(
        Site(w.scale(a), k.scale(b), m, k)
        for w, k, m in zip(horizontal, bearings, _OWNERS, strict=True)
    )


def _slot(k: Z) -> int:
    matches = [
        i
        for i in range(3)
        if (_FAN[i].conj() * k).j.lo > 0 and (k.conj() * _FAN[i + 1]).j.lo > 0
    ]
    _need(len(matches) == 1, "expected strict phase incidence")
    return matches[0]


def _owner(x: Site) -> None:
    scores = [(x.w.conj() * w).r for w in _FAN[:3]]
    _need(
        all(
            scores[x.owner].lo > score.hi
            for i, score in enumerate(scores)
            if i != x.owner
        ),
        "expected one strictly eligible owner",
    )


def _closed_seam() -> None:
    # Exactly b directions 0 and 2L; both lie in [2L,3L].
    a = _i(1, 4)
    b = (_i(1) - a * a).sqrt()
    x = Site((-_ONE).scale(a), _ONE.scale(b), 2, _ONE)
    y = Site(_ROOT.conj().scale(a), _L2.scale(b), 2, _L2)
    d = _dot(x, y)
    _need(d.lo <= Q(-1, 2) <= d.hi, "closed-seam unit witness")
    for s in (x, y):
        scores = [(s.w.conj() * w).r for w in _FAN[:3]]
        _need(
            scores[2].lo <= scores[(1 if s == x else 0)].hi
            and scores[2].hi >= scores[(1 if s == x else 0)].lo,
            "closed-seam owner tie",
        )


def _compat(sites: dict[int, Site], edges: set[tuple[int, int]]) -> None:
    for (i, x), (j, y) in combinations(sites.items(), 2):
        d = _dot(x, y)
        if (i, j) in edges:
            # Unit equalities follow algebraically from the construction, not overlap.
            _need(d.lo <= Q(-1, 2) <= d.hi, f"unit encoding: {i}/{j}")
        else:
            _need(d.lo > Q(-1, 2), f"strict compatibility: {i}/{j}")
    for i, x in sites.items():
        norm = _dot(x, x)
        _need(norm.lo <= 1 <= norm.hi, f"unit sphere encoding: {i}")
        if i >= 3:
            _owner(x)
            bb = (x.b * x.b.conj()).r
            _need(bb.lo > Q(3, 16), "physical transverse norm > 1/4")


def _conflicts(
    sites: dict[int, Site], edges: set[tuple[int, int]], slots: dict[int, int]
) -> None:
    for k in range(3):
        i, j = 3 + 4 * k, 5 + 4 * k
        for end, w in ((i, i + 1), (j, j + 1)):
            _need(
                w in sites and sites[end].owner == sites[w].owner and (end, w) in edges,
                f"missing actual same-owner witness: {end}/{w}",
            )
        _need(slots[i] == slots[j] == k, f"bad slot {k}")
        y = sites[j]
        rotated_y = Site(y.w, y.b * _L, y.owner, y.bearing * _L)
        _need(_dot(sites[i], rotated_y).hi < Q(-1, 2), f"orbit incompatibility: {k}")


def _check(mutation: str, *, hinge: bool) -> None:
    z = _turn(2000)
    depths = (_i(1, 2), _i(1, 3), _i(1, 6))
    if mutation == "equal-depth":
        depths = (_i(1, 2),) * 3
    sites = {i: Site(w, _ZERO, i, _ZERO) for i, w in enumerate(_FAN[:3])}
    edges = {(0, 1), (0, 2), (1, 2)}
    for k, a in enumerate(depths):
        base = 3 + 4 * k
        w = _turn(20000) if hinge and k == 0 else z
        sites.update(enumerate(_path(a, w, z, _FAN[k]), base))
        edges.update((base + i, base + j) for i, j in _LOCAL_EDGES)
    if mutation == "drop-witness":
        del sites[4]

    _compat(sites, edges)
    slots = {i: _slot(x.bearing) for i, x in sites.items() if i >= 3}
    colors = {i: x.owner for i, x in sites.items()}
    for i, k in slots.items():
        if k < 2:
            colors[i] = 3 + k
    _conflicts(sites, edges, slots)

    _need(
        colors[3] == colors[5] == 3 and colors[7] == colors[9] == 4,
        "both reserves fail",
    )
    if hinge:
        _need(slots[4] == slots[6] == 2, "both witnesses must pin direct own returns")
    if mutation != "force-fan":
        for i in _RETURNS:
            colors[i] = (
                4 if hinge and i == 3 and mutation != "own-only" else sites[i].owner
            )
    _need(
        all(colors[i] != colors[j] for i, j in edges), "joint coloring has a collision"
    )
    cut_dot = 1 - Q(3, 2) * Q(999, 1000) ** 2
    _need(
        all(
            _dot(x, y).lo > cut_dot
            for (i, x), (j, y) in combinations(sites.items(), 2)
            if colors[i] == colors[j]
        ),
        "joint coloring misses cutoff .999",
    )
    _closed_seam()
    changes = "one return + one reserve switch" if hinge else "two outward returns"
    stdout.write(
        f"15 sites: 3 occupied bad slots, {changes}, joint 5-cover at .999\n"
        "Both real witnesses per short chord; strict owners; closed-seam control\n"
    )


def main() -> None:
    """Run the baseline or one rejection control."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate",
        choices=("drop-witness", "force-fan", "equal-depth", "own-only"),
        default="",
    )
    parser.add_argument("--hinge", action="store_true")
    mode = parser.parse_args()
    _check(mode.mutate, hinge=mode.hinge)


if __name__ == "__main__":
    main()
