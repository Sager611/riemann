"""Exact admissibility, angular TRI2 core, and frozen-exterior SAT replay."""
import os as _paths_os
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import cmp_to_key
from itertools import combinations
from math import lcm, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

Q3 = tuple[int, int]
Direction = tuple[Q3, Q3]
Squared = tuple[Q3, int]
Edge = tuple[int, int]
ZERO = (0, 0)
T = Fraction(19, 20)
BORSUK = Path(__file__).resolve().parents[2]
TOOLS = BORSUK / (_paths_os.environ.get('RIEMANN_PATH_600366A8E5', 'input-600366a8e5'))
HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Point:
    den: int
    v: tuple[Q3, ...]

    def b(self) -> Direction:
        return self.v[2], self.v[3]


@dataclass(frozen=True)
class Geometry:
    unit: list[Edge]
    far: list[Edge]
    owner: list[int]
    deep: set[int]


def require(ok: bool, detail: str) -> None:
    if not ok:
        raise ValueError(detail)


def sign(z: Q3) -> int:
    a, b = z
    if a == 0:
        return (b > 0) - (b < 0)
    if a * b >= 0:
        return 1 if a > 0 else -1
    u = a * a - 3 * b * b
    return ((u > 0) - (u < 0)) * (1 if a > 0 else -1)


def mul(x: Q3, y: Q3) -> Q3:
    return x[0]*y[0] + 3*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def sub(x: Q3, y: Q3) -> Q3:
    return x[0]-y[0], x[1]-y[1]


def scale(x: Q3, d: int) -> Q3:
    return x[0]*d, x[1]*d


def sqsum(parts: Sequence[Q3]) -> Q3:
    return sum(a*a + 3*b*b for a, b in parts), 2*sum(a*b for a, b in parts)


def sqdist(x: Point, y: Point) -> Squared:
    parts = tuple(sub(scale(u, y.den), scale(v, x.den)) for u, v in zip(x.v, y.v, strict=True))
    return sqsum(parts), (x.den * y.den)**2


def ge(num: Q3, den: int, cut: Fraction) -> bool:
    return sign(sub(scale(num, cut.denominator), (den * cut.numerator, 0))) >= 0


def load(path: Path) -> list[Point]:
    points: list[Point] = []
    for line in path.read_text().splitlines():
        fields = line.split('#', 1)[0].split()
        if not fields:
            continue
        require(len(fields) == 8, 'expected four pairs of exact coefficients')
        nums = list(map(Fraction, fields))
        den = lcm(*(q.denominator for q in nums))
        a = [q.numerator * (den // q.denominator) for q in nums]
        points.append(Point(den, tuple(zip(a[::2], a[1::2], strict=True))))
    return points


def deep_bulge(ai: Squared, aj: Squared, b2: Squared) -> bool:
    # E = (A_i A_j)/|b|², with A_i = 1 - |x - p_i|².
    (u, du), (v, dv), (b, db) = ai, aj, b2
    a = scale(mul(u, v), db)
    b = scale(b, du*dv)
    return sign(sub(mul(a, a), scale(mul(b, b), 2))) >= 0


def geometry(pts: list[Point], t: Fraction = T) -> Geometry:
    require(len(pts) >= 3 and 0 < t <= 1, 'bad instance dimensions or threshold')
    for i, p in enumerate(pts):
        d = p.den**2
        r = sqsum(p.v)
        require(sign(sub(scale(r, 3), (d, 0))) <= 0, f'point {i} outside circumball')
        if i < 3:
            require(p.b() == (ZERO, ZERO) and scale(r, 3) == (d, 0), 'bad contact')
    far: list[Edge] = []
    unit: list[Edge] = []
    owner = [-1] * len(pts)
    slacks: dict[Edge, Squared] = {}
    for i, j in combinations(range(len(pts)), 2):
        num, d = sqdist(pts[i], pts[j])
        require(sign(num) > 0, f'duplicate points {i}, {j}')
        gap = sub((d, 0), num)
        require(sign(gap) >= 0, f'pair {i}, {j} exceeds diameter 1')
        if i < 3:
            slacks[i, j] = gap, d
        if gap == ZERO:
            unit.append((i, j))
            if i < 3 <= j:
                require(owner[j] == -1, 'noncontact is a unit neighbour of two contacts')
                owner[j] = i
        elif j < 3:
            raise ValueError('contacts are not unit-separated')
        if ge(num, d, t*t):
            far.append((i, j))
    deep: set[int] = set()
    for j, v in enumerate(owner):
        if v < 0:
            continue
        a, b = (slacks[i, j] for i in range(3) if i != v)
        if deep_bulge(a, b, (sqsum(pts[j].b()), pts[j].den**2)):
            deep.add(j)
    return Geometry(unit, far, owner, deep)


def rot(b: Direction, k: int) -> Direction:
    x, y = b
    return ((x, y), (scale(y, -1), x), (scale(x, -1), scale(y, -1)), (y, scale(x, -1)))[k % 4]


def half(b: Direction) -> bool:
    y = sign(b[1])
    return y < 0 or (y == 0 and sign(b[0]) < 0)


def angle_cmp(a: Direction, b: Direction) -> int:
    ha, hb = half(a), half(b)
    if ha != hb:
        return int(ha) - int(hb)
    return -sign(sub(mul(a[0], b[1]), mul(a[1], b[0])))


def quarter(b: Direction, phase: Direction = ((1, 0), ZERO)) -> int:
    bx, by = b
    px, py = phase
    x = sign(sub(mul(px, bx), scale(mul(py, by), -1)))
    y = sign(sub(mul(px, by), mul(py, bx)))
    require(x != 0 or y != 0, 'zero direction')
    if y == 0:
        return 0 if x > 0 else 2
    if y > 0:
        return 0 if x > 0 else 1
    return 2 if x < 0 else 3


def arc_mask(start: int, end: int, m: int) -> int:
    # Event phase k represents itself plus the open chamber just before it.
    if start < end:
        return (1 << (end + 1)) - (1 << (start + 1))
    return ((1 << m) - (1 << (start + 1))) | ((1 << (end + 1)) - 1)


def phase_slots(dirs: set[Direction]) -> tuple[list[Direction], dict[Direction, int]]:
    events: list[Direction] = []
    index: dict[Direction, int] = {}
    for d in sorted(dirs, key=cmp_to_key(angle_cmp)):
        require(d != (ZERO, ZERO), 'zero direction in angular sweep')
        if not events or angle_cmp(events[-1], d):
            events.append(d)
        index[d] = len(events)-1
    return events, index


def minimal_core(pts: list[Point], geo: Geometry) -> list[int]:
    # Reverse ordered pairs are the same test: swap contacts and shift phase.
    edges: list[Edge] = []
    rows: set[int] = set()
    for p, q in ((0, 1), (1, 2), (2, 0)):
        pq: list[Edge] = []
        for i, j in geo.unit:
            if geo.owner[i] == p and geo.owner[j] == q:
                pq.append((i, j))
            if geo.owner[j] == p and geo.owner[i] == q:
                pq.append((j, i))
        require(bool(pq), f'no TRI2 cross edges {p}, {q}')
        for h in (1, 2, 3):
            ends = [(pts[i].b(), rot(pts[j].b(), -h)) for i, j in pq]
            rays = {d for pair in ends for v in pair for d in (v, rot(v, -1))}
            events, index = phase_slots(rays)
            m = len(events)
            coverage = [0]*m
            for k, (a, b) in enumerate(ends, len(edges)):
                mask = arc_mask(index[rot(a, -1)], index[a], m) & arc_mask(index[rot(b, -1)], index[b], m)
                while mask:
                    bit = mask & -mask
                    coverage[bit.bit_length()-1] |= 1 << k
                    mask ^= bit
            require(all(coverage), f'TRI2 succeeds for pair {p}, {q}, shift {h}')
            rows.update(coverage)
        edges.extend(pq)
    incident = [0]*len(pts)
    for e, (i, j) in enumerate(edges):
        incident[i] |= 1 << e
        incident[j] |= 1 << e
    active = (1 << len(edges))-1
    core = [0, 1, 2]
    for i in range(3, len(pts)):
        without = active & ~incident[i]
        if all(row & without for row in rows):
            active = without
        else:
            core.append(i)
    print(f'TRI2 all 9 phase covers checked: {len(edges)} edges, {len(rows)} distinct phase constraints')
    return core


def frozen_r(pts: list[Point], geo: Geometry, p: int, q: int, h: int, phase: Direction) -> dict[int, int]:
    r = 3-p-q
    frozen = {p: 0, q: h, r: 4}
    for i in range(3, len(pts)):
        if i in geo.deep:
            continue
        b = pts[i].b()
        k = next(c for c in range(1, 4) if c != h) if b == (ZERO, ZERO) else quarter(b, phase)
        frozen[i] = 4 if (k == 0 and geo.owner[i] == p) or (k == h and geo.owner[i] == q) else k
    return frozen


def check_colouring(col: Sequence[int], far: list[Edge], frozen: dict[int, int]) -> None:
    require(all(0 <= c < 5 for c in col), 'invalid colour')
    require(all(col[i] == c for i, c in frozen.items()), 'changed frozen colour')
    for i, j in far:
        require(col[i] != col[j], f'monochromatic far pair {i}, {j}')


def literal(i: int, k: int) -> int:
    return 5*i+k+1


def sat(n: int, far: list[Edge], frozen: dict[int, int], palettes: dict[int, set[int]] | None = None) -> list[int] | None:
    allowed = palettes if palettes is not None else {}
    require(all(0 <= i < j < n for i, j in far), 'bad edge index')
    require(all(0 <= i < n and 0 <= c < 5 for i, c in frozen.items()), 'bad fixed colour')
    require(all(0 <= i < n and all(0 <= c < 5 for c in cs) for i, cs in allowed.items()), 'bad colour list')
    clauses: list[tuple[int, ...]] = []
    for i in range(n):
        vs = tuple(literal(i, k) for k in range(5))
        clauses.append(vs)
        clauses.extend((-v, -w) for v, w in combinations(vs, 2))
    clauses.extend((-literal(i, k), -literal(j, k)) for i, j in far for k in range(5))
    clauses.extend((literal(i, k),) for i, k in sorted(frozen.items()))
    clauses.extend(tuple(literal(i, k) for k in sorted(cs)) for i, cs in sorted(allowed.items()))
    with TemporaryDirectory(dir=HERE) as work:
        cnf, drat = Path(work) / 'g.cnf', Path(work) / 'g.drat'
        cnf.write_text(f'p cnf {5*n} {len(clauses)}\n' + ''.join(' '.join(map(str, c)) + ' 0\n' for c in clauses))
        solved = run([TOOLS / 'kissat/build/kissat', '--quiet', cnf, drat], capture_output=True, text=True, check=False)
        if solved.returncode == 20:
            checked = run([TOOLS / 'drat-trim/drat-trim', cnf, drat], capture_output=True, text=True, check=True)
            require('s VERIFIED' in checked.stdout, 'DRAT not verified')
            return None
        require(solved.returncode == 10, f'kissat exit {solved.returncode}: {solved.stderr[:300]}')
        pos = {int(v) for line in solved.stdout.splitlines() if line.startswith('v ') for v in line.split()[1:] if int(v) > 0}
        require(all(1 <= v <= 5*n for v in pos) and len(pos) == n, 'malformed SAT model')
        col: list[int] = []
        for i in range(n):
            cs = [k for k in range(5) if literal(i, k) in pos]
            require(len(cs) == 1, 'not exactly one colour')
            col.extend(cs)
        check_colouring(col, far, frozen)
        require(all(col[i] in cs for i, cs in allowed.items()), 'violated colour list')
        return col


def model_summary(pts: list[Point], col: list[int], far: list[Edge]) -> None:
    far_set = set(far)
    contact_hits = [sum((j, i) in far_set for j in range(3)) for i in range(3, len(pts))]
    hit_counts = [contact_hits.count(k) for k in range(4)]
    pair: Edge = (0, 0)
    peak, dp = ZERO, 1
    for i, j in combinations(range(len(pts)), 2):
        if col[i] != col[j]:
            continue
        q, d = sqdist(pts[i], pts[j])
        if sign(sub(scale(q, dp), scale(peak, d))) > 0:
            pair, peak, dp = (i, j), q, d
    print(f'Far contacts per noncontact (0/1/2/3): {hit_counts}; longest model pair {pair}, ~{sqrt(peak[0]/dp + sqrt(3)*peak[1]/dp):.8f}')


def patterned_model() -> list[int]:
    # Order of witness rows: contact pair, level, phase index, then T/A.
    return [0, 1, 4] + [
        c for k in range(3) for level in range(3) for _ in range(24)
        for c in ((3, 4, 2)[k], 4 if k == 0 or (k == 2 and level > 0) else 3)
    ]


def main() -> None:
    pts = load(BORSUK / 'agents/open3/cex_points.txt')
    geo = geometry(pts)
    require(len(pts) == 435 and len(geo.unit) == 867, 'wrong witness')
    print(f'X: {len(pts)} vertices, {len(geo.unit)} unit edges, {len(geo.far)} T-edges, {len(geo.deep)} deep')
    core = minimal_core(pts, geo)
    print(f'Inclusion-minimal TRI2 core: {len(core)} points')
    frozen = frozen_r(pts, geo, 0, 1, 1, ((1, 0), ZERO))
    cases = [('X = core' if len(core) == len(pts) else 'X', list(range(len(pts))))]
    if len(core) != len(pts):
        cases.append(('core', core))
    pattern_all = patterned_model()
    for name, indices in cases:
        idx = {i: j for j, i in enumerate(indices)}
        fixed = {idx[i]: c for i, c in frozen.items() if i in idx}
        far = [(idx[i], idx[j]) for i, j in geo.far if i in idx and j in idx]
        col = sat(len(indices), far, fixed)
        if col is None:
            print(f'{name}: UNSAT, verified DRAT; {len(fixed)} frozen')
        else:
            print(f'{name}: SAT, model checked; {len(fixed)} frozen; class sizes {[col.count(k) for k in range(5)]}')
            pattern = [pattern_all[i] for i in indices]
            check_colouring(pattern, far, fixed)
            model_summary([pts[i] for i in indices], pattern, far)


if __name__ == '__main__':
    main()
