"""Exact phase exclusion for row hybrids in the 17 E5 samples (frame ++)."""

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
from time import monotonic

Point = tuple[int, int, int, int]
Row = tuple[Point, Point]
Rows = tuple[Row, ...]
Triple = tuple[int, int, int]
Pattern = tuple[int, ...]
Box = tuple[int, int, int, int]  # chart sign, left numerator, denominator, depth
AGENTS = Path(__file__).resolve().parents[2]


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def points(raw: list[int]) -> tuple[Point, ...]:
    return tuple(zip(raw[::4], raw[1::4], raw[2::4], raw[3::4], strict=True))


def samples() -> list[tuple[str, tuple[Rows, ...]]]:
    out: list[tuple[str, tuple[Rows, ...]]] = []
    for kind in ("multi", "blocks"):
        for line in (AGENTS / "borsukdirect4" / f"{kind}.tsv").read_text().splitlines():
            if kind == "multi":
                code, m, *raw = map(int, line.split())
                require(1 <= m <= 4, "bad list count")
                key = f"{code}/{m}"
            else:
                code, phase, g, f, *raw = map(int, line.split())
                require(g in (-1, 1) and f in (-1, 1), "bad frame")
                m = 1 if phase == -1 else 2
                key = f"{code}/{phase}/{g}/{f}"
            require(len(raw) == 40*m, f"bad site count: {kind} {key}")
            p = points(raw)
            rows = tuple(zip(p[::2], p[1::2], strict=True))
            schedules = tuple(rows[i:i+5] for i in range(0, len(rows), 5))
            require(len(set(schedules)) == m, f"duplicate schedule: {kind} {key}")
            out.append((f"{kind} {key}", schedules))
    require(len(out) == len({name for name, _ in out}) == 17, "bad sample count")
    return out


def normals() -> tuple[Point, ...]:
    with (AGENTS / "borsukarc4" / "family.tsv").open() as src:
        v = [Fraction(s)*10**9 for s in src.readline().split()]
    require(len(v) == 20 and all(x.denominator == 1 for x in v), "bad normals")
    return points([int(x) for x in v])


def patterns(k: int) -> tuple[Pattern, ...]:
    return tuple(tuple(2*(5*i+j)+a for i, j, a in zip(loop, loop[1:]+loop[:1], flags, strict=True))
                 for loop in permutations(range(5), k) if loop[0] == min(loop)
                 for flags in product(range(2), repeat=k))


TWO = patterns(2)
REST = tuple(c for k in range(3, 6) for c in patterns(k))


def edge(ni: Point, nj: Point, x: Point) -> Triple:
    p, q, u, v = (s-t for s, t in zip(ni, nj, strict=True))
    X, Y, U, V = x
    return p*X+q*Y, u*U+v*V, u*V-v*U


class Tests:
    def __init__(self, rows: Rows, n: tuple[Point, ...]) -> None:
        self.edges = tuple(edge(n[i], nj, x)
                           for i, row in enumerate(rows) for nj in n for x in row)
        self.two = self.cycles(TWO)
        self.rest: tuple[Triple, ...] | None = None

    def cycles(self, pats: tuple[Pattern, ...]) -> tuple[Triple, ...]:
        vals = []
        for pat in pats:
            a, b, c = map(sum, zip(*(self.edges[i] for i in pat), strict=True))
            vals.append((a, b, c))
        return tuple(vals)

    def longer(self) -> tuple[Triple, ...]:
        if self.rest is None:
            self.rest = self.cycles(REST)
        return self.rest


def inspect(tests: tuple[Triple, ...], box: Box) -> tuple[bool, bool]:
    """Return (some cycle negative throughout, all cycles nonnegative at midpoint)."""
    sign, l, d, _ = box
    m = l+1
    mm, md, dd = m*m, m*d, d*d
    feasible = True
    for A, B, C in tests:
        a, b, c = A-sign*B, 2*sign*C, A+sign*B
        v = a*mm+b*md+c*dd
        if v < 0:
            feasible = False
            # Bernstein coefficients times d²: v+a ± (2*a*m+b*d), v-a.
            if v-a < 0 and v+a+abs(2*a*m+b*d) < 0:
                return True, False
    return False, feasible


@dataclass
class Stats:
    nodes: int = 0
    two: int = 0
    rest: int = 0
    depth: int = 0


class Unresolved(Exception):
    pass


def search(label: str, sets: tuple[Tests, ...], stats: Stats, deadline: float,
           allow_witness: bool = False) -> Box | None:
    pending: deque[Box] = deque(((1, -1, 1, 0), (-1, -1, 1, 0)))
    while pending:
        box = pending.popleft()
        if monotonic() >= deadline:
            raise Unresolved(f"{label}: time limit, box {box}")
        sign, l, d, depth = box
        stats.nodes += 1
        stats.depth = max(stats.depth, depth)
        early = [inspect(s.two, box) for s in sets]
        if any(cut for cut, _ in early):
            stats.two += 1
            continue
        late = [inspect(s.longer(), box) for s in sets]
        if any(cut for cut, _ in late):
            stats.rest += 1
            continue
        if all(ok for _, ok in early+late):
            if allow_witness:
                return box
            raise Unresolved(f"{label}: exact feasible midpoint, box {box}")
        if depth == 30:
            raise Unresolved(f"{label}: depth limit, box {box}")
        pending.extend(((sign, 2*l, 2*d, depth+1), (sign, 2*l+2, 2*d, depth+1)))
    return None


def main() -> None:
    deadline = monotonic()+1190
    require(len(TWO) == 40 and len(REST) == 1408, "wrong cycle counts")
    for sign in (-1, 1):
        require(inspect(((-1, 0, 0),), (sign, -2, 2, 1)) == (True, False), "negative constant")
        require(inspect(((-1, 0, 1),), (sign, -1, 1, 0)) == (False, False), "strict endpoint")
        require(inspect(((0, 0, 0),), (sign, -1, 1, 0)) == (False, True), "zero midpoint")
    data, n = samples(), normals()
    original_sets: list[tuple[str, tuple[Tests, ...]]] = []
    h, p, o = Stats(), Stats(), Stats()
    nh = np = no = ns = 0
    for name, originals in data:
        choices = [tuple(dict.fromkeys(t[i] for t in originals)) for i in range(5)]
        count = 0
        for rows in product(*choices):
            if rows in originals:
                continue
            idx = "".join(str(next(j for j, t in enumerate(originals) if t[i] == row))
                          for i, row in enumerate(rows))
            search(f"{name} hybrid {idx}", (Tests(rows, n),), h, deadline)
            count += 1
        nh += count
        print(f"{name}: {count} hybrids excluded", flush=True)
        original_sets.append((name, tuple(Tests(t, n) for t in originals)))
    print(f"hybrids={nh}: {h}", flush=True)

    for name, sets in original_sets:
        for i, j in combinations(range(len(sets)), 2):
            search(f"{name} pair {i}/{j}", (sets[i], sets[j]), p, deadline)
            np += 1
    print(f"pairs={np}: {p}", flush=True)

    for name, sets in original_sets:
        witnesses = []
        for i, s in enumerate(sets):
            box = search(f"{name} original {i}", (s,), o, deadline, allow_witness=True)
            if box is not None:
                sign, l, d, _ = box
                witnesses.append(f"{i}@{sign:+d}:{Fraction(l+1, d)}")
            no += 1
        ns += len(witnesses)
        print(f"{name}: survivors {' '.join(witnesses) or '-'}", flush=True)
    print(f"originals={no} survivors={ns}: {o}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Unresolved as exc:
        raise SystemExit(f"UNRESOLVED {exc}") from None
