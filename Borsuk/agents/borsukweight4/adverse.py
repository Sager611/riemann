"""Parametric contact and diameter-first attacks. Numerical only."""
import sys
import time
from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.spatial.distance import cdist

from cases import contacts, grow, paired, unit
from core import WORK, A, Case, compute, frames


@dataclass(frozen=True)
class Spec:
    index: int
    seed: int
    r: float
    shape: str
    mode: str
    tilt: float
    total: int


def schedule(i: int,total: int=1120) -> Spec:
    rng=np.random.default_rng(51512+i)
    r=float(rng.choice((.314,.323,1/3,.34,.35,.355,.36,.363,.365,.366,.366,.366,.366)))
    if i%5==1:
        r=float(rng.uniform(.357,.366))
    shape=str(rng.choice(['gram','simplex4','opposite','short','short','simplex5',
                          'tip','tip','fan5','gram','gram','slab']))
    if r<=1/3:
        shape=str(rng.choice(['simplex4','short','opposite','gram','simplex5','tip','slab']))
    mode=str(rng.choice(['fill','stars','greedy','biased','pairs','circle','ease','stars','cap','hard','cluster']))
    if i<36:
        shape=('simplex4','opposite','short','gram','tip','slab')[i%6]
        mode=('stars','cap','ease','cluster','fill','pairs')[i//6]
        r=.366
    return Spec(i,i+3940,r,shape,mode,float(rng.choice([.0,.04,.16,.45,1.4])),total)


def gram(r: float,rng: np.random.Generator) -> A:
    # Deform one simplex Gram; normalize to the desired radius with positive weights.
    n=4 if r>1/3 else 3
    for _ in range(10):
        q=np.triu(rng.exponential(1.,(n,n))**float(rng.uniform(.15,4)),1)
        if rng.random()<.5:
            q*=rng.random((n,n))>.5
        if q.sum()==0:
            continue
        q=q+q.T
        q=q/q.sum()
        lo,hi=0.,min(.95,1/(1-2*r)*(n*(1-2*r)-1)*1.8)
        for _ in range(40):
            mid=(lo+hi)/2
            val=np.linalg.eigvalsh(np.eye(n)+mid*q-(1-2*r))[0]
            if val>0:
                hi=mid
            else:
                lo=mid
        u,w=np.linalg.eigh((np.eye(n)+lo*q-(1-2*r))/2)
        if abs(u[0])<1e-10 and (w[:,0]*w[0,0]>1e-8).all():
            return np.pad(w[:,1:]*np.sqrt(u[1:]),((0,0),(0,5-n)))
    return contacts(r,'simplex4')


def points(c: Spec,rng: np.random.Generator) -> A:
    if c.shape=='gram':
        p=gram(c.r,rng)
    elif c.shape=='tip':
        h=float(rng.uniform(.001,min(.248,.5/c.r-1)))
        p=contacts(c.r,'light'+str(h))
    elif c.shape=='slab':
        # Isosceles split 2+2 in three-space.
        r=c.r
        a=rng.uniform(sqrt(r-.25),sqrt(.5-r))
        b=sqrt(r-a*a)
        p=np.array([[b,0,a,0],[-b,0,a,0],[0,b,-a,0],[0,-b,-a,0]])
    elif c.shape=='fan5':
        p=gram(c.r,rng)
        s=float(rng.uniform(.1,.3))
        p=np.vstack((p*sqrt(1-s*s)-[0,0,0,s*sqrt(c.r)],[0,0,0,sqrt(c.r)]))
    else:
        p=contacts(c.r,c.shape)
    alpha=np.linalg.lstsq(np.vstack((p.T,np.ones(len(p)))),[0,0,0,0,1.],rcond=None)[0]
    assert alpha.min()>0 and np.linalg.norm(alpha@p)<1e-9 and np.abs((p*p).sum(1)-c.r).max()<1e-10
    assert cdist(p,p).max()<1+1e-10
    return p


def proposals(p: A,r: float,count: int,rng: np.random.Generator) -> A:
    y=rng.normal(size=(count,4))
    owner=p[rng.integers(len(p),size=len(y))]
    y=unit(y-(y*owner).sum(1)[:,None]*owner/r)
    t=1-.5/r
    y=t*owner+sqrt(r*(1-t*t))*y
    y=y[(y@p.T).min(1)>=r-.5-1e-12]
    return y


def forge(c: Spec) -> Case:
    rng=np.random.default_rng(c.seed)
    p=points(c,rng)
    n=c.total
    r=c.r
    key=f'{c.index}-{c.shape}-{c.mode}'
    if c.mode=='fill':
        return Case(key,grow(p,r,c.seed,n),len(p))
    if c.mode in ('biased','pairs'):
        u=rng.normal(size=(n//2,4))
        if c.mode=='biased':
            # Prioritize the directions which give full-radius diameters.
            y=proposals(p,r,n*12,rng)
            if len(y):
                j=(y@p.T).argmin(1)
                u[:min(len(u),len(y))]=(y-p[j]+c.tilt*rng.normal(size=y.shape))[:len(u)]
        return paired(Case(key,p,len(p)),len(u),c.seed,unit(u))
    x=np.empty((n+len(p),4))
    k=len(p)
    x[:k]=p
    y=proposals(p,r,n*32,rng)
    pole=unit(np.array([0.,0.,0.,-1. if len(p)==5 else 1.])+rng.normal(size=4)*c.tilt)
    if c.mode=='stars':
        y=y[y@pole>=0]
    elif c.mode=='cap':
        y=y[np.argsort(-y@pole)]
    elif c.mode=='circle':
        d=unit(rng.normal(size=4))
        y=y[np.argsort(-np.abs(y@d))]
    elif c.mode=='ease':
        # Prioritize uncovered corners of the contact constraints.
        y=y[np.argsort(np.sort(y@p.T,axis=1)[:,1])]
    elif c.mode=='cluster':
        # Localized contact sectors, ordered by proximity to a random union of peaks.
        t=unit(rng.normal(size=(rng.integers(2,7),4)))
        y=y[np.argsort(-(y@t.T).max(1))]
    elif c.mode=='hard':
        y=y[np.argsort(np.abs(y@pole))]
    for q in y:
        if k>=n*3//4:
            break
        if (x[:k]@q).min()>=r-.5-1e-12:
            x[k]=q
            k+=1
    return paired(Case(key,x[:k],len(p)),(len(x)-k)//2,c.seed)


def run(start: int,stop: int,N: int,total: int,seed: int) -> None:
    g=frames(N,seed)
    t=time.monotonic()
    with (WORK/f'forge{start}.tsv').open('w') as f:
        for i in range(start,stop):
            c=schedule(i,total)
            x=forge(c)
            z=compute(x,g)
            np.save(WORK/f'dev{i}.npy',z.astype(np.float32))
            print(i,x.key,c.r,c.tilt,len(x.x),z[:,1].mean(),z[:,7].mean(),file=f,flush=True)
            if (i-start+1)%50==0:
                print(i,round(time.monotonic()-t,1),flush=True)


if __name__=='__main__':
    run(*[int(t) for t in sys.argv[1:]])
