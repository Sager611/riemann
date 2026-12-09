"""Exact witnesses in coordinates ((r//3)^½ * (x,y,z), h); r//3 means r/3.

Run from repo root: uv run --no-project --with numpy python -O Borsuk/agents/xmid4/check.py
"""

from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path
from typing import Iterable, Sequence
import json

Vec = tuple[Q, ...]
Site = tuple[Q, Q, Q, Q, Q]
ROOT = Path(__file__).resolve().parent
FILES = ROOT.parent / 't4dep/aws/band0365'
EDGES = tuple(combinations(range(4), 2))
CAP = Q(-7, 32)


def need(value: bool, message: str) -> None:
    if not value:
        raise ValueError(message)


def dot(x: Iterable[Q], y: Iterable[Q]) -> Q:
    return sum((a * b for a, b in zip(x, y, strict=True)), Q(0))


def sub(x: Sequence[Q], y: Sequence[Q]) -> Vec:
    return tuple(a - b for a, b in zip(x, y, strict=True))


def inner(x: Sequence[Q], y: Sequence[Q], r: Q) -> Q:
    return r * dot(x[:3], y[:3]) / 3 + x[3] * y[3]


def d2(x: Sequence[Q], y: Sequence[Q], r: Q) -> Q:
    d = sub(x, y)
    return inner(d, d, r)


def reflect(x: Vec, n: Vec) -> Vec:
    return sub(x, tuple(2 * dot(x, n) / dot(n, n) * a for a in n))


def contacts(near_regular: bool) -> tuple[Vec, ...]:
    q0, q1, q2, q3 = (tuple(map(Q, v)) for v in
                      ((1, 1, 1, 0), (1, -1, -1, 0), (-1, 1, -1, 0), (-1, -1, 1, 0)))
    if near_regular:
        q2 = reflect(q2, (Q(1), Q(1), Q(1, 500), Q(0)))
        q3 = reflect(q3, (Q(1), Q(-1), Q(1, 700), Q(0)))
    return q0, q1, q2, q3


def solve(matrix: Sequence[Sequence[Q]], y: Sequence[Q]) -> Vec:
    a = [list(row) + [v] for row, v in zip(matrix, y, strict=True)]
    for k in range(len(a)):
        i = next(i for i in range(k, len(a)) if a[i][k])
        a[k], a[i] = a[i], a[k]
        a[k] = [x / a[k][k] for x in a[k]]
        for i in range(len(a)):
            if i != k:
                a[i] = [x - a[i][k] * z for x, z in zip(a[i], a[k], strict=True)]
    return tuple(row[-1] for row in a)


def tetra(q: tuple[Vec, ...], r: Q) -> tuple[Vec, tuple[Q, ...]]:
    mat = tuple(tuple(p[j] for p in q) for j in range(3)) + ((Q(1),) * 4,)
    with_weights = solve(mat, (Q(0), Q(0), Q(0), Q(1)))
    depths = []
    for i in range(4):
        c = solve(tuple(p[:3] for j, p in enumerate(q) if i != j), (Q(1),) * 3)
        depths.append(r / (3 * dot(c, c)))
    return with_weights, tuple(depths)


def canonical(q: tuple[Vec, ...], r: Q) -> tuple[tuple[Vec, ...], Vec]:
    choices = []
    for p in permutations(q):
        s = tuple(1 - d2(p[i], p[j], r) for i, j in EDGES)
        if s[5] == max(s) and s[1] == max(s[1:5]):
            choices.append((p, s))
    need(len(choices) == 1, 'canonical labelling must be unique')
    return choices[0]


def token(q: str) -> Q:
    if '0x' not in q.lower():
        return Q(q)
    mantissa, exponent = q.lower().split('p')
    hi, lo = mantissa.lstrip('-').removeprefix('0x').split('.')
    return (-1 if q.startswith('-') else 1) * Q(int(hi + lo, 16), 16 ** len(lo)) * Q(2) ** int(exponent)


def rule(path: Path) -> tuple[tuple[Vec, ...], tuple[Site, ...]]:
    t = iter(path.read_text().split())
    height, _, _, _, nv = (next(t) for _ in range(5))
    need(token(height) == Q(1, 2) and nv == '7', 'file height / vertices')
    v = tuple(tuple(token(next(t)) for _ in range(6)) for _ in range(7))
    need(next(t) == 'sites' and next(t) == '5', 'expected 5 constant sites')
    scores = []
    for i in range(5):
        c1, c2, c3, beta, b = (token(next(t)) for _ in range(5))
        need(next(t) == str(i), 'site colour')
        scores.append((c1, c2, c3, beta, b))
    need(next(t) == '-1' and next(t, None) is None, 'expected all within-cell pairs')
    return v, tuple(scores)


def active_rule(s: Vec) -> tuple[str, tuple[Site, ...]]:
    order = sorted(range(6), key=s.__getitem__)
    need(len(set(s)) == 6, 'defect order must be strict')
    matches = []
    for i in range(30):
        path = FILES / f'c{i:02d}.in'
        v, sites = rule(path)
        if all(v[k] == tuple(max(v[k]) if j in order[-k:] else Q(0) for j in range(6)) for k in range(1, 7)):
            matches.append((path.stem, sites))
    need(len(matches) == 1, 'one cone for strict order')
    return matches[0]


def score(q: tuple[Vec, ...], site: Site, x: Vec, r: Q) -> Q:
    return -dot(site[:3], (inner(sub(p, q[0]), x, r) for p in q[1:])) + site[3] * x[3] + site[4]


def chord(mid: Vec, u: Vec, r: Q) -> tuple[Vec, Vec]:
    # Rational chart for the unit ellipsoid, from the negative pole.
    n = r * dot(u, u) / 3
    d = tuple(2 * a / (1 + n) for a in u) + ((1 - n) / (1 + n),)
    return tuple(x + y / 2 for x, y in zip(mid, d, strict=True)), tuple(x - y / 2 for x, y in zip(mid, d, strict=True))


def main() -> None:
    data: list[dict[str, str | list[str] | int]] = json.loads((ROOT / 'witnesses.json').read_text())
    need([d['r'] for d in data] == ['71/200', '17/50'], 'radius inventory')
    for row in data:
        r = Q(str(row['r']))
        q, s = canonical(contacts(True), r)
        w, depths = tetra(q, r)
        d, sites = active_rule(s)
        need(d == row['rule'], 'wrong directional cone')
        extra = []
        for name in ['t4', 'pow']:
            mid, u = row[name + '_mid'], row[name + '_u']
            need(isinstance(mid, list) and isinstance(u, list), 'bad chord data')
            a, b = chord(tuple(map(Q, mid)), tuple(map(Q, u)), r)
            need(d2(a, b, r) == 1, name + ' chord not unit')
            cell = row[name + '_cell']
            need(isinstance(cell, int) and 0 <= cell < 5, 'bad cell')
            for x in (a, b):
                if name == 'pow':
                    vals = tuple(score(q, site, x, r) for site in sites)
                    need(vals[cell] > max(v for i, v in enumerate(vals) if i != cell), 'power cell is not strict')
                elif cell == 0:
                    need(x[3] < CAP, 'T4 cap is not strict')
                else:
                    vals = tuple(inner(x, p, r) for p in q)
                    need(x[3] > CAP and vals[cell - 1] > max(v for i, v in enumerate(vals) if i != cell - 1), 'T4 cylinder is not strict')
            extra.extend((a, b))
        pole = row['pole']
        need(isinstance(pole, list), 'pole data')
        extra.append(tuple(map(Q, pole)))
        zero = (Q(0),) * 4
        need(all(d2(p, zero, r) == r for p in q), 'contact not on sphere')
        need(all(d2(x, zero, r) < r for x in extra), 'unintended contact or outside sphere')
        need(all(d2(x, y, r) <= 1 for x, y in combinations(q + tuple(extra), 2)), 'diameter exceeds 1')
        need(max(x[3] for x in extra) < Q(1, 2) and min(x[3] for x in extra) < -Q(1, 2), 'normal not forced')
        need(min(w) > Q(6, 25) and min(depths) > Q(19, 100)**2, 'not fat')
        print(f'{r}: {d}, T4 cell {row["t4_cell"]}, power cell {row["pow_cell"]}; min weight {float(min(w)):.6f}, min depth² {float(min(depths)):.6f}')


if __name__ == '__main__':
    main()
