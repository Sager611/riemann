"""One exact mixed-latitude pilot inside a rotational Reuleaux body."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from star import DRAT_TRIM, KISSAT

Profile = tuple[tuple[Q,Q], ...]
Ray = tuple[int, ...]
PROFILE: Profile = tuple((Q(a,1000),Q(b,1000)) for a,b in
                         ((0,500),(80,496),(120,492),(280,460),(500,366),(610,292),(780,125),(-130,80)))
T2 = Q(529,625)


def sign(x: int | Q) -> int:
    return (x>0)-(x<0)


def rad(a: int | Q, b: int | Q, n: int) -> int:
    """Sign of a+b√n for n>0."""
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a-b*b*n)


def directions() -> list[Ray]:
    out = {tuple(7*((m>>i)&1)-m.bit_count() for i in range(7)) for m in range(1,127)}
    out.update(tuple(int(i==j)-int(i==k) for i in range(7)) for j in range(7) for k in range(7) if j!=k)
    return sorted(out)


def graph() -> tuple[int, list[tuple[int,int]], int]:
    away: list[bool] = []
    for a,r in PROFILE:
        if rad(a*a+r*r-Q(1,4),-a/3,3)>0 or rad(a*a+r*r-Q(1,4),-a,3)>0:
            raise ValueError('radius or apex distance fails')
        away.append(rad(a*a+r*r+Q(3,4)-T2,-a,3)>=0)
    dirs = directions()
    anchor = dirs.index(tuple(-a for a in dirs[0]))+1
    nr = len(dirs)
    if nr != 168 or PROFILE[0] != (0,Q(1,2)):
        raise ValueError('pilot shape changed')
    ns = [sum(x*x for x in v) for v in dirs]
    gram = [[sum(a*b for a,b in zip(u,v,strict=True)) for v in dirs] for u in dirs]
    edges = [(0,1+i*nr+j) for i in range(len(PROFILE)) for j in range(nr) if away[i]]
    cross = 0
    for i,j in combinations_with_replacement(range(len(PROFILE)),2):
        a,r = PROFILE[i]
        b,s = PROFILE[j]
        if (a-b)**2+(r+s)**2>1:
            raise ValueError('full latitude pair incompatible')
        p, q = (a-b)**2+r*r+s*s-T2, -2*r*s
        den = lcm(p.denominator,q.denominator)
        a0,b0 = int(p*den),int(q*den)
        for h in range(nr):
            for k in range(h+1 if i==j else 0,nr):
                if rad(b0*gram[h][k],a0,ns[h]*ns[k])>=0:
                    edges.append((1+i*nr+h,1+j*nr+k))
                    cross += i!=j
    n = 1+len(PROFILE)*nr
    if not {(0,1),(0,anchor),(1,anchor)}.issubset(edges):
        raise ValueError('missing contact triangle')
    print(f'{n} points, {len(edges)} edges; {cross} cross-layer', flush=True)
    return n,edges,anchor


def main() -> None:
    n,edges,anchor = graph()
    with TemporaryDirectory(prefix='latitudes_',dir=Path(__file__).resolve().parent) as tmp:
        cnf,drat = Path(tmp)/'test.cnf',Path(tmp)/'test.drat'
        with cnf.open('w',encoding='ascii') as f:
            f.write(f'p cnf {8*n} {29*n+len(edges)*8+3}\n8 0\n9 0\n{8*anchor+2} 0\n')
            for i in range(n):
                cs = range(8*i+1,8*i+9)
                f.write(' '.join(map(str,cs))+' 0\n')
                for a,b in combinations(cs,2):
                    f.write(f'{-a} {-b} 0\n')
            for i,j in edges:
                for k in range(1,9):
                    f.write(f'{-8*i-k} {-8*j-k} 0\n')
        sat = run([str(KISSAT),'-q',str(cnf),str(drat)], capture_output=True,text=True)
        if sat.returncode==10:
            pos = {int(x) for row in sat.stdout.splitlines() if row.startswith('v ')
                   for x in row.split()[1:] if int(x)>0}
            colours = [[c for c in range(1,9) if 8*i+c in pos] for i in range(n)]
            if [colours[i] for i in (0,1,anchor)] != [[8],[1],[2]] or any(len(c)!=1 for c in colours) or any(colours[i]==colours[j] for i,j in edges):
                raise ValueError('incorrect SAT model')
            print('SAT; model verified')
        elif sat.returncode==20:
            check = run([str(DRAT_TRIM),str(cnf),str(drat)], capture_output=True,text=True)
            if check.returncode or 's VERIFIED' not in check.stdout.splitlines():
                raise ValueError('incorrect DRAT')
            print('UNSAT; DRAT verified')
        else:
            raise ValueError(f'kissat exit {sat.returncode}')


if __name__=='__main__':
    main()
