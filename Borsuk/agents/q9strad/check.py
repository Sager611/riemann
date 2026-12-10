"""Exact straddling examples in K8 barycentric-height coordinates."""

from __future__ import annotations
import os as _paths_os

from dataclasses import dataclass, replace
from fractions import Fraction
from functools import total_ordering
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


@total_ordering
@dataclass(frozen=True)
class Q5:
    a: Fraction
    b: Fraction = Fraction(0)

    def __add__(self, other: Q5) -> Q5:
        return Q5(self.a + other.a, self.b + other.b)

    def __sub__(self, other: Q5) -> Q5:
        return Q5(self.a - other.a, self.b - other.b)

    def __mul__(self, other: Q5) -> Q5:
        return Q5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __lt__(self, other: Q5) -> bool:
        a, b = self.a - other.a, self.b - other.b
        if a >= 0 and b >= 0:
            return False
        if a <= 0 and b <= 0:
            return True
        return a * a < 5 * b * b if a > 0 else a * a > 5 * b * b

    def __str__(self) -> str:
        return str(self.a) if not self.b else f"({self.a})+({self.b})√5"


def q(a: int, b: int = 1) -> Q5:
    return Q5(Fraction(a, b))


ZERO, ONE = q(0), q(1)
SQRT5 = Q5(Fraction(0), Fraction(1))
ROOT = Path(__file__).resolve().parents[3]
TOOLS = ROOT / (_paths_os.environ.get('RIEMANN_PATH_1979AD439A', 'input-1979ad439a'))


def sqr(x: Q5) -> Q5:
    return x * x


def total(xs: tuple[Q5, ...]) -> Q5:
    x = ZERO
    for term in xs:
        x += term
    return x


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


@dataclass(frozen=True)
class Point:
    mu: tuple[Q5, ...]
    u: Q5


@dataclass(frozen=True)
class Case:
    name: str
    points: tuple[Point, ...]
    height_sq: Q5  # s = u sqrt(height_sq)
    expected8: bool


V = tuple(Point(tuple(q(int(i == j)) for i in range(8)), ZERO) for j in range(8))


def d2(case: Case, x: Point, y: Point) -> Q5:
    return total(tuple(sqr(a - b) for a, b in zip(x.mu, y.mu, strict=True))) * q(1, 2) + sqr(x.u - y.u) * case.height_sq


def rigid() -> Case:
    def band(high: frozenset[int], a: Q5, b: Q5, u: Q5) -> Point:
        mu = tuple(q(1, 8) + q(42, 43) * ((a if i in high else b) - q(1, 8))
                   + q(7 if i == 0 else -1, 2408) for i in range(8))
        return Point(mu, u)

    def layer(high: frozenset[int], sign: int) -> tuple[Point, Point]:
        def point(support: frozenset[int]) -> Point:
            return Point(tuple(q(3 if i in support else -1, 8) for i in range(8)), q(sign, 4))

        return point(high), point(frozenset(range(8)) - high)

    x = band(frozenset((0, 1, 2, 3)), q(3, 8), q(-1, 8), q(42, 172))
    y = band(frozenset((0, 4, 5, 6, 7)), q(5, 16), q(-3, 16), q(-31, 172))
    axes = tuple(Point((q(1, 8),) * 8, q(sign, 2)) for sign in (1, -1))
    upper = layer(frozenset((0, 1, 4, 5)), 1)
    lower = layer(frozenset((0, 2, 4, 6)), -1)
    return Case("rigid", (*V, x, y, *axes, *upper, *lower), ONE, True)


def pentagon() -> Case:
    # On the sphere of points at distance 1 from v0,...,v5, take a regular
    # pentagon of diagonal 1 with v6,v7 as two diagonal endpoints.
    g = (SQRT5 - ONE) * q(1, 2)

    def point(a: Q5, b: Q5, u: Q5) -> Point:
        lo = (ONE - a - b) * q(1, 8)
        return Point((lo,) * 6 + (lo + a, lo + b), u)

    p = point(g, g, ONE)
    height_sq = (ONE + q(2) * p.mu[0] - total(tuple(sqr(c) for c in p.mu))) * q(1, 2)
    u = ZERO - (ONE + g)
    r, t = point(g, ZERO, u), point(ZERO, g, u)
    return Case("pentagon", (*V, p, r, t), height_sq, False)


def deep(case: Case, sign: int) -> bool:
    for p in case.points:
        if p.u * q(sign) <= ZERO:
            continue
        h2 = sqr(p.u) * case.height_sq
        if h2 <= q(87**2, 800**2):
            continue
        deficit = ONE - total(tuple(sqr(c) for c in p.mu)) - q(2) * h2
        if deficit < ZERO or q(9) * h2 > sqr(deficit):
            return True  # |p - a_opposite|^2 > 1
    return False


def graph(case: Case) -> list[tuple[int, int]]:
    require(case.points[:8] == V and case.height_sq > ZERO, "bad anchor/metric")
    require(all(len(p.mu) == 8 and total(p.mu) == ONE for p in case.points), "bad barycentrics")
    result = []
    for i, j in combinations(range(len(case.points)), 2):
        d = d2(case, case.points[i], case.points[j])
        require(ZERO < d <= ONE, f"{case.name}: bad distance² {i, j}: {d}")
        if d == ONE:
            result.append((i, j))
    require(all(deep(case, sign) for sign in (1, -1)), f"{case.name}: not deep on both sides")
    return result


def formula(n: int, edges: list[tuple[int, int]], k: int) -> str:
    rows = [[i * k + c for c in range(1, k + 1)] for i in range(n)]
    clauses = rows + [[-a, -b] for row in rows for a, b in combinations(row, 2)]
    clauses += [[-a, -b] for i, j in edges for a, b in zip(rows[i], rows[j], strict=True)]
    clauses += [[rows[i][i]] for i in range(8)]  # renaming colours on the unit K8
    return f"p cnf {n * k} {len(clauses)}\n" + "".join(" ".join(map(str, clause)) + " 0\n" for clause in clauses)


def verify_colouring(case: Case, colours: tuple[int, ...], k: int) -> Q5:
    require(len(colours) == len(case.points), "incomplete colouring")
    require(colours[:8] == tuple(range(8)) and all(0 <= c < k for c in colours), "bad colour")
    margin = max((d2(case, x, y) for (x, a), (y, b) in combinations(zip(case.points, colours, strict=True), 2)
                  if a == b), default=ZERO)
    require(margin < ONE, "monochromatic unit pair")
    return margin


def solve(case: Case, edges: list[tuple[int, int]], k: int, work: Path) -> None:
    n = len(case.points)
    cnf, proof = work / f"{case.name}{k}.cnf", work / f"{case.name}{k}.drat"
    cnf.write_text(formula(n, edges, k), encoding="ascii")
    result = run([TOOLS / "kissat/build/kissat", "-q", "--no-binary", cnf, proof],
                 check=False, capture_output=True, text=True, timeout=10)
    if result.returncode == 20:
        require(k == 8 and not case.expected8, f"unexpected UNSAT: {case.name} {k}")
        drat = run([TOOLS / "drat-trim/drat-trim", cnf, proof], check=False, capture_output=True, text=True, timeout=10)
        require(drat.returncode == 0 and "s VERIFIED" in drat.stdout.splitlines(), f"DRAT failed: {drat.stdout}")
        print(f"{case.name}: {k}-UNSAT (DRAT verified)")
        return
    require(result.returncode == 10 and (k == 9 or case.expected8),
            f"unexpected SAT exit {result.returncode}: {result.stderr}")
    positive = [int(token) for line in result.stdout.splitlines() if line.startswith("v ")
                for token in line.split()[1:] if int(token) > 0]
    require(len(positive) == n and sorted((v - 1) // k for v in positive) == list(range(n)), "bad SAT model")
    colours = tuple((v - 1) % k for v in sorted(positive))
    margin = verify_colouring(case, colours, k)
    print(f"{case.name}: {k}-SAT, colours off K8 {colours[8:]}, max same-colour distance² {margin}")


def test_rules(case: Case, edges: list[tuple[int, int]]) -> None:
    x, y = case.points[8:10]
    require(max(x.mu[1:]) < x.mu[0] and max(y.mu[1:]) < y.mu[0], "prism witness not strict")
    require(all(q(9) * sqr(p.u) * case.height_sq < q(4) * sqr(p.mu[0]) for p in (x, y)), "not in fold bands")
    require({(8, 9), (10, 11), (12, 13), (14, 15)} <= set(edges), "rule barriers missing")
    axes = case.points[10:12]
    require(all(q(9) * sqr(p.u) * case.height_sq > q(4) * sqr(max(p.mu)) for p in axes), "not both in caps")
    require(all(p.u * q(sign) > ZERO for i, sign in ((12, 1), (14, -1)) for p in case.points[i:i + 2]), "wrong side")
    for sign, i in ((1, 12), (-1, 14)):
        require(all(q(sign) * p.u > max(q(sign) * x.u, q(sign) * y.u) for p in case.points[i:i + 2]),
                "unit layer does not block every cut")
    print("rigid: unique shared prism label; fold and every oriented horizontal cut fail")


def test_pentagon(case: Case, edges: list[tuple[int, int]]) -> None:
    cycle = ((6, 7), (7, 9), (8, 9), (8, 10), (6, 10))
    join = set(combinations(range(6), 2)) | {(i, j) for i in range(6) for j in range(6, 11)}
    require(set(edges) == join | set(cycle), "diameter graph is not K6 joined to C5")
    colours = []
    for p in case.points:
        s = ZERO - p.u  # use the taller side as the tail
        h2, lo = sqr(s) * case.height_sq, min(p.mu)
        require(s >= ZERO or h2 <= q(1, 4), "bad orientation")
        if s > ZERO and h2 >= q(1, 16):
            require(lo >= ZERO or q(9) * sqr(lo) <= h2, "outward tail")
            colours.append(8)
        else:
            require(lo >= q(-1, 32), "outside expanded prism")
            colours.append(p.mu.index(max(p.mu)))
    margin = verify_colouring(case, tuple(colours), 9)
    require(margin <= q(1783, 1792), "uniform theorem bound failed")
    print(f"pentagon: uniform rule applies, max same-colour distance² {margin}")
    check_rejection(case, tuple(6 if i == 9 else c for i, c in enumerate(colours)), "monochromatic unit pair")


def check_rejection(case: Case, colours: tuple[int, ...] | None, expected: str) -> None:
    try:
        if colours is None:
            graph(case)
        else:
            verify_colouring(case, colours, 9)
    except ValueError as exc:
        require(expected in str(exc), f"wrong rejection: {exc}")
    else:
        raise ValueError(f"mutation accepted: {expected}")


def check_bounds() -> None:
    f = Fraction
    s, e = f(5, 4), f(1, 32)
    b = 1 + f(2, 7) * (1 + e) + 2 * e + 8 * e**2
    upper, lower = b - 2 * f(1, 4)**2, b - 2 * f(1, 2)**2
    m, n = upper / (s + f(2, 7)), lower / (s + f(2, 7))
    require(s / 8 < s / 7 < n <= s / 2 and f(9, 16) <= n and m < f(13, 16), "bad breakpoints")
    r = f(15, 16)
    bounds = (
        s * f(13, 16) - s**2 / 8,
        s**2 / 2,
        r**2 + (s - r)**2 + s**2 / 7 - 2 * s * r / 7,
        upper + s**2 / 7 - (2 + 2 * s) * r / 7,
        s - (2 - s) * f(9, 16),
    )
    require(f(9, 16) + max(bounds) / 2 == f(1783, 1792), "bad cross-cell margin")


def main() -> None:
    check_bounds()
    with TemporaryDirectory(dir=Path(__file__).resolve().parent, prefix=".trial-") as tmp:
        for case in (rigid(), pentagon()):
            edges = graph(case)
            print(f"{case.name}: {len(case.points)} points, {len(edges)} unit edges, deep both sides")
            if case.name == "rigid":
                test_rules(case, edges)
                bad = replace(case.points[11], u=q(-501, 1000))
                malformed = replace(case, points=(*case.points[:11], bad, *case.points[12:]))
                check_rejection(malformed, None, "bad distance² (10, 11)")
            else:
                test_pentagon(case, edges)
            for k in (8, 9):
                solve(case, edges, k, Path(tmp))


if __name__ == "__main__":
    main()
