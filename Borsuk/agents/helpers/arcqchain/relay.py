"""Numerical E5 phase unions and offset-derived row relays, using integer cycle coefficients."""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product
from math import atan2, cos, degrees, sin, sqrt, tau
from pathlib import Path

type Point = tuple[int, int, int, int]
type Row = tuple[Point, Point]
type Rows = tuple[Row, ...]
type Coeff = tuple[int, int, int]
type Arc = tuple[float, float]
type Terms = tuple[tuple[int, int, int], ...]
SCALE = 10**19  # site units 1e-10, normal units 1e-9
FULL = [(0., tau)]
SCORE_EPS = 2e-15
AGENTS = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class Sample:
    name: str
    lists: tuple[Rows, ...]
    labels: tuple[str, ...]


def points(raw: list[int]) -> tuple[Point, ...]:
    return tuple(zip(raw[::4], raw[1::4], raw[2::4], raw[3::4], strict=True))


def rows(raw: list[int]) -> Rows:
    p = points(raw)
    return tuple(zip(p[::2], p[1::2], strict=True))


def samples() -> list[Sample]:
    base = AGENTS / "borsukdirect4"
    out: list[Sample] = []
    for line in (base / "multi.tsv").read_text().splitlines():
        code, m, *raw = map(int, line.split())
        assert len(raw) == 40*m and 1 <= m <= 4
        out.append(Sample(f"multi {code}/{m}", tuple(rows(raw[40*i:40*i+40]) for i in range(m)),
                          tuple(str(360*i//m) for i in range(m))))
    for line in (base / "blocks.tsv").read_text().splitlines():
        code, t, g, f, *raw = map(int, line.split())
        assert len(raw) == (40 if t == -1 else 80)
        frame = ("+" if g == 1 else "-") + ("+" if f == 1 else "-")
        labels = ("span",) if t == -1 else ("0++", f"{t}{frame}")
        out.append(Sample(f"blocks {code}/{t}/{g}/{f}", tuple(rows(raw[i:i+40]) for i in range(0, len(raw), 40)), labels))
    assert len(out) == 17 and len({s.name for s in out}) == 17
    return out


def normals() -> tuple[Point, ...]:
    with (AGENTS / "borsukarc4" / "family.tsv").open() as f:
        raw = [Fraction(x)*10**9 for x in f.readline().split()]
    assert len(raw) == 20 and all(x.denominator == 1 for x in raw)
    return points([int(x) for x in raw])


def edge(ni: Point, nj: Point, x: Point) -> Coeff:
    p, q, u, v = (a-b for a, b in zip(ni, nj, strict=True))
    X, Y, U, V = x
    return p*X+q*Y, u*U+v*V, u*V-v*U  # fixed ++, as in cert.py


def patterns() -> tuple[Terms, ...]:
    return tuple(tuple((i, j, a) for (i, j), a in zip(es, flags, strict=True))
                 for k in range(2, 6)
                 for loop in permutations(range(5), k) if loop[0] == min(loop)
                 for es in [tuple(zip(loop, loop[1:]+loop[:1], strict=True))]
                 for flags in product(range(2), repeat=k))


def allowed(a: int, b: int, c: int) -> list[Arc]:
    r2 = b*b+c*c
    d = r2-a*a
    if d <= 0 and a >= 0:
        return FULL
    if d < 0:
        return []
    center = atan2(c, b) % tau
    w = atan2(sqrt(d), -a)
    lo, hi = center-w, center+w
    return [(max(0., lo+s), min(tau, hi+s)) for s in (-tau, 0., tau)
            if hi+s >= 0. and lo+s <= tau]


def union(arcs: list[Arc]) -> list[Arc]:
    out: list[Arc] = []
    for lo, hi in sorted(arcs):
        if out and lo <= out[-1][1]:
            out[-1] = out[-1][0], max(out[-1][1], hi)
        else:
            out.append((lo, hi))
    return out


def intersect(a: list[Arc], b: list[Arc]) -> list[Arc]:
    return union([(max(l, p), min(h, q)) for l, h in a for p, q in b if max(l, p) <= min(h, q)])


def locus(t: Rows, table: dict[tuple[int, Row, int, int], Coeff], cycles: tuple[Terms, ...],
          shift: int) -> list[Arc]:
    e = {(i, j, a): table[i, t[i], j, a] for i in range(5) for j in range(5) if i != j for a in range(2)}
    arcs = FULL
    for loop in cycles:
        a, b, c = shift, 0, 0
        for key in loop:
            x, y, z = e[key]
            a, b, c = a+x, b+y, c+z
        if arcs:
            cut = allowed(a, b, c)
            if cut is not FULL:
                arcs = intersect(arcs, cut)
    return arcs


def wrap(arcs: list[Arc]) -> list[Arc]:
    if len(arcs) >= 2 and arcs[0][0] == 0. and arcs[-1][1] == tau:
        return arcs[1:-1] + [(arcs[-1][0], arcs[0][1]+tau)]
    return arcs


def gaps(arcs: list[Arc]) -> list[Arc]:
    if not arcs:
        return FULL
    nxt = [lo for lo, _ in arcs[1:]] + [arcs[0][0]+tau]
    return [(hi, lo) for (_, hi), lo in zip(arcs, nxt, strict=True) if lo > hi]


def length(arcs: list[Arc]) -> float:
    return degrees(sum(hi-lo for lo, hi in arcs))


def fmt(arcs: list[Arc], closed: bool = True) -> str:
    l, r = ("[", "]") if closed else ("(", ")")
    return " ".join(f"{l}{degrees(a):.9f},{degrees(b):.9f}{r}" for a, b in arcs) or "empty"


def weights(t: Rows, n: tuple[Point, ...], phase: float) -> list[list[float]]:
    co, si = cos(phase), sin(phase)

    def scores(row: Row) -> list[list[float]]:
        rotated = [(x, y, co*u+si*v, co*v-si*u) for x, y, u, v in row]
        return [[sum(a*b for a, b in zip(s, x, strict=True))/SCALE for x in rotated] for s in n]

    return [[min(a-b for a, b in zip(s[i], sj, strict=True)) for sj in s]
            for i, s in enumerate(map(scores, t))]


def slack(d: list[list[float]], b: list[float]) -> float:
    return min(d[i][j]+b[i]-b[j] for i in range(5) for j in range(5) if i != j)


def offsets(d: list[list[float]]) -> list[float]:
    b = [0.]*5  # source of zero weight to every label; at most four more edges
    for _ in range(4):
        b = [min(b[i]+d[i][j] for i in range(5)) for j in range(5)]
    return [x-b[-1] for x in b]


def witness_slack(t: Rows, n: tuple[Point, ...], arc: Arc) -> float:
    d = weights(t, n, sum(arc)/2)
    return slack(d, offsets(d))


def relay(a: Rows, b: Rows, n: tuple[Point, ...], shared: list[Arc]) -> str:
    lo, hi = max(wrap(shared), key=lambda x: x[1]-x[0])
    phase = (lo+hi)/2
    da, db = weights(a, n, phase), weights(b, n, phase)
    p, q = offsets(da), offsets(db)
    worst = min(slack(da, p), slack(db, q))
    changes = {i for i in range(5) if a[i] != b[i]}
    times = [q[i]-p[i] for i in range(5)]
    order = sorted(changes, key=times.__getitem__)
    # Tied events can be changed individually at the same offsets.
    current = list(a)
    for i in order:
        t = times[i]
        z = [min(x+t, y) for x, y in zip(p, q, strict=True)]
        worst = min(worst, slack(weights(tuple(current), n, phase), z))
        current[i] = b[i]
        worst = min(worst, slack(weights(tuple(current), n, phase), z))
    assert tuple(current) == b
    order_str = ",".join(map(str, order)) or "none"
    return f"{'PASS' if worst >= -SCORE_EPS else 'FAIL'} at {degrees(phase % tau):.9f}°, rows {order_str}, min slack {worst:.3g}"


def main() -> None:
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--shift", type=int, default=0, help="stress test: add this integer to each cycle constant")
    shift: int = ap.parse_args().shift
    n, cycles = normals(), patterns()
    assert len(cycles) == 1448
    for sample in samples():
        source = sample.lists
        choices = [tuple(dict.fromkeys(t[i] for t in source)) for i in range(5)]
        table = {(i, row, j, a): edge(n[i], n[j], x)
                 for i, rs in enumerate(choices) for row in rs
                 for j in range(5) if i != j for a, x in enumerate(row)}
        test: dict[Rows, list[Arc]] = {}
        for t in product(*choices):
            assert len(test) < 4**5
            test[t] = locus(t, table, cycles, shift)
        orig = [test[t] for t in source]
        orig_u = union([arc for arcs in orig for arc in arcs])
        all_u = union([arc for arcs in test.values() for arc in arcs])
        og, ag = gaps(orig_u), gaps(all_u)
        feasible = sum(bool(arcs) for arcs in test.values())
        if shift == 0:
            assert all(witness_slack(t, n, arc) >= -SCORE_EPS
                       for t, arcs in test.items() for arc in wrap(arcs))
            assert all(witness_slack(t, n, arc) < -SCORE_EPS for arc in ag for t in test)
        print(f"{sample.name}: feasible lists {feasible}/{len(test)}; "
              f"gain {length(og)-length(ag):.9f}°")
        for label, arcs in zip(sample.labels, orig, strict=True):
            print(f"  input {label} blocks {fmt(wrap(arcs))}")
        print(f"  original gaps {length(og):.9f}°: {fmt(og, False)}")
        print(f"  hybrid gaps   {length(ag):.9f}°: {fmt(ag, False)}")
        if ag != og:
            for t, arcs in test.items():
                if t not in source and arcs and union(orig_u+arcs) != orig_u:
                    idx = "".join(str(next(j for j, s in enumerate(source) if s[i] == row))
                                  for i, row in enumerate(t))
                    print(f"  extending hybrid {idx}: {fmt(wrap(arcs))}")
        pairs = [(i, i+1) for i in range(len(source)-1)]
        if len(source) > 2:
            pairs.append((len(source)-1, 0))
        for i, j in pairs:
            shared = intersect(orig[i], orig[j])
            status = relay(source[i], source[j], n, shared) if shared and shift == 0 else "not tested"
            print(f"  adjacent {sample.labels[i]}/{sample.labels[j]}: {fmt(wrap(shared))}"
                  + (f"; {status}" if shared else ""))


if __name__ == "__main__":
    main()
