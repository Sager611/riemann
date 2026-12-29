"""Generate candidate inequalities; the Lean checker recomputes all moment entries."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
import json

root = Path(__file__).parent
rows: list[list[list[int]]] = json.loads((root.parent / 'borsukfive4/cells.json').read_text())
type Vec = tuple[int, ...]
type Mat = tuple[Vec, ...]
type State = tuple[int, list[Mat]]
type Cost = tuple[int, list[Vec], Vec]
edges = tuple(combinations(range(4), 2)) + ((4, 4),)


def draw(i: int, j: int, m: Mat) -> Vec:
    a, b = edges[i]
    if j == a:
        return m[b]
    if j == b:
        return m[a]
    return (0, 0, 0, 0)


def moments() -> list[Cost]:
    eye = tuple(tuple(int(x == y) for y in range(4)) for x in range(4))
    old: dict[Vec, State] = {(): (1, [eye])}
    result: list[Cost] = []
    for n in range(1, 7):
        curr: dict[Vec, State] = {}
        for indices in combinations_with_replacement(range(7), n):
            prev = [(i, old[indices[:j]+indices[j+1:]]) for j, i in enumerate(indices)
                    if not j or i != indices[j-1]]
            cnt = sum(x[0] for _, x in prev)
            raw = [tuple(tuple(map(sum, zip(*(draw(i, r, a[k]) for i, (_, a) in prev),
                                             strict=True))) for r in range(4)) for k in range(n)]
            packet = [tuple(tuple(4*r[c] - sum(s[c] for s in a) for c in range(4))
                            for r in a) for a in raw]
            curr[indices] = cnt, [tuple(tuple(cnt*x for x in r) for r in eye), *packet]
            if n == 6:
                costs = [tuple(sum((4*int(x <= j)-j-1)*a[x][y]*
                                   (int(k+y >= 3)*(12//(k+1)) + 6*l+3)
                                   for x in range(4) for y in range(4))
                               for l, a in enumerate(raw))
                         for k in range(3) for j in range(3)]
                result.append((cnt, costs, tuple(sum(map(sum, a)) for a in raw)))
        old = curr
    if len(result) != 924 or sum(c for c, _, _ in result) != 7**6:
        raise ValueError("moment count")
    return result


def vector(s: Vec) -> str:
    return '![' + ','.join(map(str, s)) + ']'


def dot(a: Vec, b: Vec) -> int:
    return sum(x*y for x, y in zip(a, b, strict=True))


def bill(n: int, row: list[list[int]], table: list[Cost]) -> str:
    lo, hi = row[0][:2]
    d = F(3, 8) - (F(row[1][9] if len(row[1])>9 else 365900,10**6) - F(hi,10**6)**2 if lo else F(36384,10**5))
    s = 16*d/(1-8*d)
    b = F(1)
    co: list[F] = []
    ch: list[F] = []
    for i in range(1,7):
        b *= F(3-2*i,2*i)
        co.append(b*(s/4)**i/24)
        ch.append((-1)**(i+1)*(s/4)**i/16)
    den = 720*lcm(*(v.denominator for v in co+ch))
    a = tuple(int(den*v) for v in co)
    z = tuple(int(den*v) for v in ch)
    rhs = tuple(max((2*dot(a, q[j]) - b0*dot(z, t)) // m for m, q, t in table)
                for j, b0 in enumerate(row[1][:9]))
    return f"""import Coefficients
import Row{n}

namespace Five.Moment

def bill{n} (k j : J) : Coeff :=
  ⟨{den},
   {vector((0,*a))},
   {vector((0,*z))},
   [{','.join(map(str, rhs))}][3*k.val+j.val]?.getD 0,
   rho c{n} k j⟩

theorem work{n} : work c{n} bill{n} = true := by native_decide
end Five.Moment
"""


def main() -> None:
    table = moments()
    for n, row in enumerate(rows):
        (root / f'Bill{n}.lean').write_text(bill(n, row, table))


if __name__ == '__main__':
    main()
