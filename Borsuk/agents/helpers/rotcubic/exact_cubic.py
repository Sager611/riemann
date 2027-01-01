"""Rational cubic moment atoms, interval support geometry and clipped weights."""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt, sqrt
from pathlib import Path
import sys
from typing import TypeAlias, TypedDict

import numpy as np

from moments import exponents, target

HERE = Path(__file__).resolve().parent
Vec: TypeAlias = tuple[F,...]
I: TypeAlias = tuple[F,F]
ONE, HALF = F(1),F(1,2)
Q0: Vec = (HALF,HALF,-HALF,-HALF,F(0))
PAIRS = list(combinations(range(5),2))
DEN = 10**11

class Atom(TypedDict):
    axis: list[str]
    weight: str
    chords: list[tuple[int,list[list[str]]]]

class Certificate(TypedDict):
    a: str
    atoms: list[Atom]

def dot(a: Vec,b: Vec) -> F:
    return sum((x*y for x,y in zip(a,b,strict=True)),F(0))

def sub(a: Vec,b: Vec) -> Vec:
    return tuple(x-y for x,y in zip(a,b,strict=True))

def square(a: Vec) -> F:
    return dot(a,a)

def project(v: Vec) -> Vec:
    mean = sum(v)/5
    return tuple(x-mean for x in v)

def rational_axis(u: Vec) -> Vec:
    a = Q0 if dot(Q0,u)>=0 else tuple(-z for z in Q0)
    au = dot(a,u)
    v = tuple((x-au*y)/(1+au) for x,y in zip(u,a,strict=True))
    proj = project(tuple(F(round(x*DEN),DEN) for x in v))
    ap = dot(a,proj)
    v = tuple(x-ap*y for x,y in zip(proj,a,strict=True))
    r = square(v)
    q = tuple(((1-r)*x+2*y)/(1+r) for x,y in zip(a,v,strict=True))
    assert square(q)==1 and sum(q)==0
    return q

def halo(q: Vec,e: tuple[int,int,int]) -> F:
    a,b,c = e
    return sum(x**3 for x in q)**a*sum(x**4 for x in q)**b*sum(x**5 for x in q)**c

def weights(q: list[Vec]) -> Vec:
    ee = exponents(6)
    assert len(ee)==len(q)
    M = [[*(halo(v,e) for v in q),target(e)] for e in ee]
    for i in range(len(M)):
        j = next(j for j in range(i,len(M)) if M[j][i])
        M[i],M[j] = M[j],M[i]
        p = M[i][i]
        M[i] = [x/p for x in M[i]]
        for j in range(len(M)):
            if j!=i:
                p = M[j][i]
                M[j] = [x-p*y for x,y in zip(M[j],M[i],strict=True)]
    return tuple(row[-1] for row in M)

def point(a: F) -> I:
    return a,a

def add(a: I,b: I) -> I:
    return a[0]+b[0],a[1]+b[1]

def neg(a: I) -> I:
    return -a[1],-a[0]

def mul(a: I,b: I) -> I:
    c = [x*y for x in a for y in b]
    return min(c),max(c)

def scale(a: I,c: F) -> I:
    return mul(a,point(c))

def sqi(a: I) -> I:
    x,y = a
    return (F(0) if x<=0<=y else min(x*x,y*y)),max(x*x,y*y)

def invroot(a: F) -> I:
    x = 1/a
    d = 2**80
    n = isqrt((x.numerator*d*d)//x.denominator)
    return F(n,d),F(n+1,d)

def expb(x: F) -> I:
    if x<0:
        l,h = expb(-x)
        return 1/h,1/l
    assert x<12
    a = z = F(1)
    for k in range(1,57):
        a *= x/k
        z += a
    return z,z+a*x/57/(1-x/58)

def expi(x: I) -> I:
    den = 2**44
    lo = F((x[0]*den).__floor__(),den)
    hi = F((x[1]*den).__ceil__(),den)
    return expb(lo)[0],expb(hi)[1]

def unit_dirs() -> list[Vec]:
    p = [project(tuple(F(i==j) for j in range(5))) for i in range(5)]
    return p+[sub(p[i],p[j]) for i,j in PAIRS]+[tuple(x+y for x,y in zip(p[i],p[j],strict=True))
                                               for i,j in PAIRS]

def data(q: Vec,a: F) -> tuple[list[tuple[I,...]],I]:
    x,y,zz = [],[],[]
    for v in unit_dirs():
        inv = invroot(square(v))
        u = [scale(inv,b) for b in v]
        t = scale(inv,dot(q,v))
        t2 = sqi(t)
        t3 = mul(t,t2)
        f = scale(add(scale(t3,F(4)),scale(t,F(-3))),a)
        dz = scale(add(scale(t2,F(12)),point(F(-3))),a)
        g = add(point(HALF),scale(t3,-8*a))
        x.append(tuple(add(mul(g,ui),scale(dz,b)) for ui,b in zip(u,q,strict=True)))
        y.append(tuple(add(mul(add(g,point(-ONE)),ui),scale(dz,b))
                       for ui,b in zip(u,q,strict=True)))
        zz.append(f)
    z = point(ONE)
    for b in zz[:5]:
        z = add(z,scale(b,F(20)))
    z = add(z,scale((min(b[0] for b in zz[:5]),min(b[1] for b in zz[:5])),F(40)))
    c = tuple(max(F(1,20),min(F(20),b)) for b in expi(z))
    return x+y,(c[0],c[1])

def encode(npz: Path) -> Certificate:
    B = np.zeros((5,4))
    for j in range(4):
        B[:j+1,j] = 1/sqrt((j+1)*(j+2))
        B[j+1,j] = -(j+1)*B[0,j]
    with np.load(npz) as src:
        a = F(float(src['f'][3])).limit_denominator(10**8)
        q = [rational_axis(tuple(F(float(x)) for x in row)) for row in src['q']]
        m = weights(q)
        atoms: list[Atom] = []
        for axis,w,u,mask in zip(q,m,src['w']@B.T,src['mask'],strict=True):
            chord=[]
            for i,v in enumerate(u):
                if not int(mask)&(1<<i):
                    continue
                ends=[]
                for z in v:
                    g = tuple(F(min(0,round(float(x-z[i])*DEN)),DEN) for x in z)
                    ends.append([str(x) for x in project(g)])
                chord.append((i,ends))
            atoms.append(Atom(axis=list(map(str,axis)),weight=str(w),chords=chord))
        return Certificate(a=str(a),atoms=atoms)

def verify(file: Path) -> None:
    raw: Certificate = json.loads(file.read_text())
    a=F(raw['a'])
    R=HALF+a
    assert 0<a<=F(1,16) and F(314,1000)<=R*R<=F(366,1000)
    # h+h''_mer=.5-8a T3(t), h+h''_lat=.5-8a t^3; f is odd.
    # Touching pole t=1 and opposite t=-1/2 latitude attain R; balance 1:2.
    mm = {e:F(0) for e in exponents(6)}
    obj = point(F(0))
    chord_margin = F(1)
    for row in raw['atoms']:
        q = tuple(map(F,row['axis']))
        alpha = F(row['weight'])
        assert len(q)==5 and sum(q)==0 and square(q)==1 and alpha>0
        for e in mm:
            mm[e] += alpha*halo(q,e)
        support,C = data(q,a)
        seen = set()
        for i,ends in row['chords']:
            assert 0<=i<5 and i not in seen and len(ends)==2
            seen.add(i)
            v = [tuple(map(F,w)) for w in ends]
            gap = square(sub(v[0],v[1]))-1
            assert gap>0
            chord_margin=min(chord_margin,gap)
            for w in v:
                assert len(w)==5 and sum(w)==0 and w[i]==max(w) and square(w)<=R*R
                for x in support:
                    d = sum(sqi(add(point(j),neg(k)))[1] for j,k in zip(w,x,strict=True))
                    assert d<=1
        obj = add(obj,scale(C,alpha*(1-len(seen))))
    assert all(v==target(e) for e,v in mm.items())
    print('exact Haar moments; admitted chord gap² >',float(chord_margin)/2)
    print('objective enclosure (rounded display)',float(obj[0]),float(obj[1]),
          'negative upper bound:',obj[1]<0)

if __name__ == '__main__':
    dst = HERE/'cubic-exact.json'
    if len(sys.argv)>1:
        dst.write_text(json.dumps(encode(HERE/sys.argv[1]),separators=(',',':'))+'\n')
    verify(dst)
