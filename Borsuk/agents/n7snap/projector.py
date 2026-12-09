"""Exact row-3 endpoint pilot: two-coordinate projection of RP^3 into R^7."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

from star import DRAT_TRIM, KISSAT

Ray = tuple[int, int, int, int]
CONTACTS: tuple[Ray, Ray, Ray] = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0))


def sqnorm(u: Ray) -> int:
    return sum(a*a for a in u)


def key(u: Ray) -> tuple[Fraction, ...]:
    s = sqnorm(u)
    num = [u[0]**2-u[2]**2, u[1]**2-u[2]**2]
    num.extend(u[i]*u[j] for i, j in combinations(range(4), 2) if (i,j) != (2,3))
    return tuple(Fraction(x, s) for x in num)


def rays(k: int) -> list[Ray]:
    vs = list(CONTACTS)
    seen = set(map(key, vs))
    for a, b, c, d in product(range(-k, k+1), repeat=4):
        u = a, b, c, d
        if gcd(*u) != 1 or next(x for x in u if x) < 0:
            continue
        if d and 3*c*c+2*d*d < sqnorm(u):
            continue
        code = key(u)
        if code not in seen:
            seen.add(code)
            vs.append(u)
    return vs


def d2(u: Ray, v: Ray, s: int, t: int) -> tuple[int, int]:
    uv = sum(a*b for a, b in zip(u, v, strict=True))
    r = s*t
    dt = t*u[3]**2-s*v[3]**2
    dq = t*u[2]*u[3]-s*v[2]*v[3]
    den = 3*r*r
    return den-3*uv*uv*r-2*dt*dt-3*dq*dq, den


def encode(points: list[Ray], path: Path) -> list[tuple[int, int]]:
    n = len(points)
    roofs = list(map(sqnorm, points))
    edges: list[tuple[int,int]] = []
    cross = 0
    for i,j in combinations(range(n),2):
        num, den = d2(points[i], points[j], roofs[i], roofs[j])
        if not 0 < num <= den or (j < 3 and num != den):
            raise ValueError('geometry')
        if num*625 >= den*529:
            edges.append((i,j))
            cross += bool(points[i][3]) != bool(points[j][3])
    print(f'{n} exact row-3 points, {len(edges)} far edges ({cross} cross-lobe)', flush=True)
    with path.open('w', encoding='ascii') as f:
        f.write(f'p cnf {8*n} {29*n+8*len(edges)+3}\n1 0\n10 0\n19 0\n')
        for i in range(n):
            cols = range(8*i+1, 8*i+9)
            f.write(' '.join(map(str, cols))+' 0\n')
            for a,b in combinations(cols,2):
                f.write(f'{-a} {-b} 0\n')
        for i,j in edges:
            for c in range(1,9):
                f.write(f'{-8*i-c} {-8*j-c} 0\n')
    return edges


def main(k: int) -> None:
    points = rays(k)
    if len(points)>1500:
        print(f'STOPOINT: {len(points)} > 1500')
        return
    folder = Path(__file__).resolve().parent
    with TemporaryDirectory(prefix='projector_', dir=folder) as tmp:
        cnf = Path(tmp)/'pilot.cnf'
        proof = Path(tmp)/'pilot.drat'
        edges = encode(points, cnf)
        sat = run([str(KISSAT), '-q', str(cnf), str(proof)], capture_output=True, text=True)
        if sat.returncode == 10:
            pos = {int(x) for row in sat.stdout.splitlines() if row.startswith('v ')
                   for x in row.split()[1:] if int(x)>0}
            colours = [[c for c in range(1,9) if 8*i+c in pos] for i in range(len(points))]
            if colours[:3] != [[1], [2], [3]] or any(len(x)!=1 for x in colours) or any(colours[i]==colours[j] for i,j in edges):
                raise ValueError('bad SAT model')
            print('SAT; model verified')
        elif sat.returncode == 20:
            check = run([str(DRAT_TRIM), str(cnf), str(proof)], capture_output=True, text=True)
            if check.returncode or 's VERIFIED' not in check.stdout.splitlines():
                raise ValueError('bad DRAT')
            print(f'UNSAT; DRAT verified; regenerate from k={k}')
        else:
            raise ValueError(f'kissat status {sat.returncode}')


if __name__ == '__main__':
    main(int(argv[1]))
