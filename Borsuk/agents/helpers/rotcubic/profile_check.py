"""Exact width, centring and radius checks for the decimal profiles in a scan log."""
from __future__ import annotations

from fractions import Fraction as F
import json
from math import comb
from pathlib import Path
import sys
from typing import TypeAlias

Poly: TypeAlias = list[F]
HERE = Path(__file__).resolve().parent

def add(a: Poly,b: Poly) -> Poly:
    z=[F(0)]*max(len(a),len(b))
    for p in (a,b):
        for i,x in enumerate(p):
            z[i]+=x
    return z

def scale(a: Poly,b: F) -> Poly:
    return [x*b for x in a]

def chebs(n: int) -> list[Poly]:
    r=[[F(1)],[F(0),F(1)]]
    for _ in range(2,n+1):
        r.append(add([F(0)]+scale(r[-1],F(2)),scale(r[-2],F(-1))))
    return r

def bern(a: Poly) -> Poly:
    d=len(a)-1
    return [sum((a[k]*F(comb(j,k),comb(d,k)) for k in range(j+1)),F(0)) for j in range(d+1)]

def maximum(a: Poly,eps: F) -> tuple[F,F]:
    b=bern(a)
    best=max(b[0],b[-1])
    stack=[b]
    while stack:
        b=stack.pop()
        if max(b)<=best+eps:
            continue
        l,r=[b[0]],[b[-1]]
        while len(b)>1:
            b=[(u+v)/2 for u,v in zip(b,b[1:])]
            l.append(b[0]);r.append(b[-1])
        best=max(best,b[0])
        stack.extend((l,r[::-1]))
    return best,best+eps

def verify(coeff: Poly) -> tuple[F,F]:
    assert all(c==0 for c in coeff[::2]) and coeff[-1]
    f,mer=[F(0)],[F(0)]
    for j,(c,b) in enumerate(zip(coeff,chebs(len(coeff)-1),strict=True)):
        f=add(f,scale(b,c))
        mer=add(mer,scale(b,(1-j*j)*c))
    lat=[(1-j)*c for j,c in enumerate(f)]
    for p in (mer,lat):
        for s in (-1,1):
            assert maximum(scale(p,F(s)),F(1,10**8))[1]<F(1,2)
    eps=F(1,10**13)
    b=F(1,10**9)
    for s in (-1,1):
        p=add(f,[F(0),-s*b])
        a,_=maximum(scale(p,F(-s)),eps)
        _,z=maximum(scale(p,F(s)),eps)
        assert a>z
    rr=[maximum(scale(f,F(s)),eps) for s in (-1,1)]
    lower=F(1,2)+max(z[0] for z in rr)-b
    upper=F(1,2)+max(z[1] for z in rr)
    assert F(314,1000)<=lower**2<=upper**2<=F(366,1000)
    return lower**2,upper**2

if __name__ == '__main__':
    lo,hi,n=F(1),F(0),0
    for line in (HERE/sys.argv[1]).read_text().splitlines():
        p=line.split(' ',5)
        if len(p)<6 or not p[0].startswith('d') or 'p' not in p[0]:
            continue
        tail=p[-1]
        a=json.loads(tail[tail.index(' [')+1:],parse_float=F,parse_int=F)
        l,h=verify(a)
        lo,hi,n=min(lo,l),max(hi,h),n+1
    assert n
    print('certified admissible decimal profiles:',n,
          'R² enclosure (rounded display):',float(lo),float(hi))
