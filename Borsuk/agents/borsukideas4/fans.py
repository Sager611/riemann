"""Pairwise-compatible full chords for independent regular frames."""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from numpy.typing import NDArray

ROOT=Path(__file__).resolve().parent
A=NDArray[np.float64]
B=NDArray[np.bool_]
V=[(1<<i)+(1<<j) for i,j in combinations(range(5),2)]
E=[(i,j) for i,j in combinations(range(10),2) if V[i]&V[j]==0]


def menu(q: A,r: float) -> B:
    from phases import family
    x=family(r).reshape(-1,4)
    z=x@q
    w=(z*z).sum(2)
    n,m=w.shape
    ok=np.empty((n,n,m//2,m//2),bool)
    for i in range(n):
        d=w[i,:,None]+w[:,None,:]-2*z[i]@z.transpose(0,2,1)
        ok[i]=d.reshape(n,m//2,2,m//2,2).max((2,4))<=1+1e-10
    return ok


def panel(n: int,rng: np.random.Generator) -> A:
    a,b=np.linalg.qr(rng.normal(size=(n,4,4)))
    return a*np.sign(np.diagonal(b,axis1=-2,axis2=-1))[:,None,:]


def patterns(q: A) -> B:
    x=np.array([[(v>>i)&1 for i in range(5)] for v in V],float)-.4
    x=x@np.linalg.qr(np.eye(5)[:,:4]-.2)[0]
    z=x@q
    # |x/2|^2=.30. Compatible iff (x-y)^2<=4, equivalently x.y>=−.8.
    dots=(z[:,None]@z.transpose(0,2,1)[None])
    return dots[:,:,np.array(E)[:,:,None,None],np.array(E)[None,None,:,:]].min((3,5))>=-.8-1e-10


def solve(ok: B) -> list[int] | None:
    n=len(ok)
    nodes=0
    def rec(allowed: B,used: list[int]) -> list[int] | None:
        nonlocal nodes
        nodes+=1
        if ok.shape[2]>15 and nodes>5000:
            return None
        if len(used)==n:
            return used
        sizes=allowed.sum(1)
        if sizes.min()==0:
            return None
        sizes[used]=ok.shape[2]+1
        i=int(sizes.argmin())
        if ok.shape[2]>15:
            opts=np.flatnonzero(allowed[i])
            axis=np.flatnonzero(sizes<=ok.shape[2])
            score=ok[i].sum(2)[axis].sum(0)[opts]
            choices=opts[np.argsort(-score)]
        else:
            choices=np.flatnonzero(allowed[i])
        for j in choices:
            if ok.shape[2]>15 and nodes>5000:
                return None
            left=allowed & ok[i,:,j]
            left[i]=True
            sol=rec(left,used+[i])
            if sol is not None:
                sol[i]=int(j)
                return sol
        return None
    x=rec(np.ones((n,ok.shape[2]),bool),[])
    if x is not None:
        assert all(ok[i,j,x[i],x[j]] for i,j in combinations(range(n),2))
    return x


if __name__=="__main__":
    if sys.argv[1]=='menu':
        sys.path.insert(0,str(ROOT.parent/'borsukrot4'))
        for r in (.30001,.305,.30922,.32):
            rng=np.random.default_rng(411)
            for n in (2,3,5):
                panel(100*n,rng)
            count=0
            for i in range(16):
                f=panel(12,rng)
                count+=int(solve(menu(f,r)) is not None)
            print(r,count,flush=True)
    else:
        rng=np.random.default_rng(411)
        for n in (2,3,5,12):
            count=0
            first=-1
            for k in range(int(sys.argv[1])):
                q=panel(n,rng)
                y=solve(patterns(q))
                count+=int(y is not None)
                if y is None and first<0:
                    first=k
            print(n,count,first,flush=True)
