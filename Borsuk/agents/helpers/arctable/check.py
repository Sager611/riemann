"""Generate or replay TABLE.md, using only exact rational arithmetic."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import floor, ceil, isqrt
from pathlib import Path
import sys


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ArithmeticError(message)


@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q

    @staticmethod
    def point(v: Q | int) -> "I":
        return I(Q(v), Q(v))

    def __add__(a, b: "I") -> "I":
        return I(a.lo + b.lo, a.hi + b.hi)

    def __neg__(a) -> "I":
        return I(-a.hi, -a.lo)

    def __sub__(a, b: "I") -> "I":
        return a + -b

    def __mul__(a, b: "I") -> "I":
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(min(p), max(p))

    def __truediv__(a, b: "I") -> "I":
        require(b.lo > 0, f"nonpositive divisor: {b}")
        return a * I(1 / b.hi, 1 / b.lo)

    def sqrt(a) -> "I":
        require(a.lo >= 0, f"negative radicand: {a}")
        s = 10**18
        return I(Q(isqrt(floor(a.lo * s * s)), s),
                 Q(isqrt(floor(a.hi * s * s)) + 1, s))


ONE, TWO, THREE, FOUR = (I.point(i) for i in range(1, 5))
HALF = I.point(Q(1, 2))
T = I.point(Q(".9999"))


def cosines(r: I, g: I) -> tuple[I, I]:
    t = HALF / r - ONE
    t2, g2 = t * t, g * g
    q2 = r * t2
    m2 = r - q2 - g2
    cb = ONE - TWO * t2
    sb = TWO * t * (ONE - t2).sqrt()
    c = (r - HALF * T * T + (q2 - m2) * cb + TWO * (q2 * m2).sqrt() * sb) / g2
    l2 = (ONE - FOUR * t2 * t + THREE * t) / TWO
    k2 = r - q2 / l2
    return c, -t + (ONE - T * T) * HALF / k2


def atan_inv(n: int) -> I:
    s = sum((Q((-1)**k, (2*k + 1) * n**(2*k + 1)) for k in range(20)), Q(0))
    return I(s, s + Q(1, 41 * n**41))


PI = I(Q("3.14159265358979323846"), Q("3.14159265358979323847"))


def cosine_at(x: Q) -> I:
    term, total = Q(1), Q(1)
    for k in range(1, 17):
        term *= -x*x / ((2*k - 1) * (2*k))
        total += term
    return I(total - term*x*x / (33*34), total)


@lru_cache(maxsize=256)
def cosine_degree(i: int) -> I:
    a, b = PI.lo * i / 18000, PI.hi * i / 18000
    require(0 < a <= b < PI.lo, "angle outside Taylor check range")
    return I(cosine_at(b).lo, cosine_at(a).hi)


def angle(c: I) -> I:
    require(-1 < c.lo <= c.hi < 1, f"acos domain not certified: {c}")
    lo, hi = 0, 18000
    while hi - lo > 1:
        mid = (lo + hi) // 2
        cm = cosine_degree(mid)
        if cm.lo > c.hi:
            lo = mid
        elif cm.hi < c.lo:
            hi = mid
        else:
            raise ArithmeticError(f"cosine comparison inconclusive at {mid}/100 degrees")
    return I(Q(lo, 100), Q(hi, 100))


def fmt(i: int, n: int) -> str:
    a, b = divmod(abs(i), 10**n)
    return f"{'-' if i < 0 else ''}{a}.{b:0{n}d}"


def bounds(i: I, n: int, *, round_out: bool) -> str:
    a, b = i.lo * 10**n, i.hi * 10**n
    lo, hi = (ceil(a) - 1, floor(b) + 1) if round_out else (int(a), int(b))
    require(round_out or (a == lo and b == hi), "off-grid angle")
    return f"({fmt(lo, n)}, {fmt(hi, n)})"


Row = tuple[I, I, I, I]


def row(label: str, values: Row) -> str:
    c, d, phi, psi = values
    den = I.point(360) - TWO * phi - psi
    q = I.point(360) / den
    lo, hi = floor(q.lo) + 1, ceil(q.hi)
    qstr = str(lo) if lo == hi else f"{lo}–{hi}"
    parts = (bounds(c, 8, round_out=True), bounds(d, 8, round_out=True),
             bounds(phi, 2, round_out=False), bounds(psi, 2, round_out=False), qstr)
    return f"| {label} | " + " | ".join(parts) + " |"


INTRO = """# Certified angle enclosures

These intervals certify the formulas in [ANGLES.md](../../borsukchain4/ANGLES.md), not their geometric interpretation. Angle endpoints are in degrees. All cosine and angle enclosures are open; q_min ranges are inclusive conservative integer bounds, not a claim that every integer occurs.

## Cuts

| r | g | cos φ | cos ψ | φ | ψ | q_min |
|---|---|---|---|---|---|---|
"""

METHOD = """
## Exact checker

- Set t=1/(2r)−1, q²=rt² and M²=r−q²−g². Expand (r−g²) cos(2δ−B) as (q²−M²)(1−2t²)+4t√(q²M²)√(1−t²). For ψ, L²=(1−4t³+3t)/2 by the triple-angle identity.
- Use rational intervals and round square roots outward with integer square roots on a 10⁻¹⁸ grid. Machin’s identity π=16 atan(1/5)−4 atan(1/239) and 20 alternating terms certify the decimal π bracket. Cosine monotonicity and the Taylor sums through powers 32 and 34 bound cosine at each tested degree grid point. Binary search brackets each cut angle between successive hundredths.
- In the slabs, use the supplied monotonicities (φ increases in r and g; ψ decreases in r and is g-independent). For s=2φ+ψ use separate extrema, verify 360−s>0, then bound 360/(360−s) before applying the floor-plus-one rule.
"""


def table() -> str:
    machin = I.point(16) * atan_inv(5) - FOUR * atan_inv(239)
    require(PI.lo < machin.lo <= machin.hi < PI.hi, "π bracket failed")
    rs = (".322", ".3277", ".331", "1/3")
    gs = (".27", ".300", ".29", ".285")
    cuts: dict[tuple[str, str], Row] = {}
    lines = INTRO.splitlines()
    for r in rs:
        for g in gs:
            c, d = cosines(I.point(Q(r)), I.point(Q(g)))
            cuts[r, g] = c, d, angle(c), angle(d)
            lines.append(row(f"{r} | {g}", cuts[r, g]))

    lo = cuts[rs[-1], gs[1]][0].lo
    hi = cuts[rs[0], gs[0]][0].hi
    require(-1 < lo <= hi < 1, "global opposite corner bound failed")
    lines += ["", f"By the opposite corners, cos φ lies in {bounds(I(lo, hi), 8, round_out=True)} "
              "on the full rectangle, using the supplied monotonicities."]
    def split(a: str, b: str) -> list[I]:
        x, y = Q(a), Q(b)
        grid = [x + (y - x) * j / 4 for j in range(5)]
        return [I(v, w) for v, w in zip(grid, grid[1:])]

    boxes = [cosines(r, g)[0] for r in split(rs[0], rs[-1]) for g in split(gs[0], gs[1])]
    direct = I(min(c.lo for c in boxes), max(c.hi for c in boxes))
    require(-1 < direct.lo <= direct.hi < 1, "4×4 global bound failed")
    lines += [f"Without monotonicity, interval substitution on a uniform 4×4 grid gives "
              f"{bounds(direct, 8, round_out=True)}, also inside (−1, 1)."]

    lines += ["", "## Slabs", "",
              "| r interval | g | cos φ | cos ψ | φ | ψ | q_min |",
              "|---|---|---|---|---|---|---|"]
    for a, b, gate in zip(rs, rs[1:], gs[1:]):
        for gl, gh in ((gs[0], gs[0]), (gate, gate), (gs[0], gate)):
            cl, dl, pl, sl = cuts[a, gl]
            ch, dh, ph, sh = cuts[b, gh]
            values = I(ch.lo, cl.hi), I(dl.lo, dh.hi), I(pl.lo, ph.hi), I(sh.lo, sl.hi)
            lines.append(row(f"[{a}, {b}] | {gl if gl == gh else f'[{gl}, {gh}]'}", values))
    return "\n".join(lines) + "\n" + METHOD + "\nReplay: " + chr(96) + (
        "python3 Borsuk/agents/helpers/arctable/check.py --check"
    ) + chr(96) + ".\n"


if __name__ == "__main__":
    data = table()
    if sys.argv[1:] == ["--check"]:
        require(data == Path(__file__).with_name("TABLE.md").read_text(encoding="utf-8"),
                "TABLE.md differs from exact replay")
        print("PASS: 16 cuts, 9 slab rows, and full-box cosine domain")
    elif not sys.argv[1:]:
        print(data, end="")
    else:
        raise SystemExit("usage: check.py [--check]")
