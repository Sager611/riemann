"""Symmetric Haar moments on the unit sphere of sum-zero R5."""
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod
import numpy as np
from numpy.typing import NDArray

A = NDArray[np.float64]
E = tuple[int, int, int]

def exponents(d: int) -> list[E]:
    return sorted(((a,b,c) for a,b,c in product(range(d//3+1),range(d//4+1),range(d//5+1))
                   if 3*a+4*b+5*c<=d), key=lambda e:(sum(x*k for x,k in zip(e,(3,4,5))),e))

@cache
def wick(p: tuple[int,...]) -> int:
    if not any(p):
        return 1
    i = next(i for i,k in enumerate(p) if k)
    q = list(p)
    q[i] -= 1
    s = 0
    for j,k in enumerate(q):
        if k:
            q[j] -= 1
            s += k*(4 if i==j else -1)*wick(tuple(q))
            q[j] += 1
    return s

@cache
def target(e: E) -> Fraction:
    powers = tuple(i for i,k in zip((3,4,5),e) for _ in range(k))
    n = sum(powers)
    if n%2:
        return Fraction(0)
    ans = 0
    for slots in product(range(5),repeat=len(powers)):
        p = [0]*5
        for slot,k in zip(slots,powers,strict=True):
            p[slot] += k
        ans += wick(tuple(p))
    return Fraction(ans,5**(n//2)*prod(range(4,4+n,2)))

def feature(q: A, ee: list[E]) -> A:
    p = [(q**k).sum(1) for k in (3,4,5)]
    return np.column_stack([p[0]**a*p[1]**b*p[2]**c for a,b,c in ee])

if __name__ == '__main__':
    check = [(3,(1,0,0),'0'),(4,(0,1,0),'2/5'),(5,(0,0,1),'0'),(6,(2,0,0),'3/40')]
    assert all(target(e)==Fraction(t) for _,e,t in check)
    for d in (6,10,14,18):
        print(d,len(exponents(d)),[(e,str(target(e))) for e in exponents(d) if d==6])
