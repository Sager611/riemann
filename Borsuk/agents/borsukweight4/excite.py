"""Direct support-weight attacks. Train on a panel, then evaluate on fresh frames."""
import sys
import time
from math import sqrt

import numpy as np

from adverse import Spec, points, proposals
from cases import paired, unit
from challenge import header, save, shortlist
from core import WORK, A, Case, compute, frames


def tips(shape: str,r: float,seed: int) -> A:
    rng=np.random.default_rng(seed)
    spec=Spec(0,seed,r,shape,'stars',0.,1024)
    return points(spec,rng)


def add(c: Spec,axis: A,g: A,target: str) -> Case:
    rng=np.random.default_rng(c.seed)
    p=points(c,rng)
    x=proposals(p,c.r,135000,rng)
    if c.tilt>0:
        x=x[x@axis>=c.tilt]
    if len(x)>2000:
        x=x[:2000]
    # Supplement sphere by off-sphere unit partners of the same tips.
    u=rng.normal(size=(50000,4))
    owner=p[rng.integers(len(p),size=len(u))]
    y=owner+unit(u)
    d=(y*y).sum(1)
    ok=(d<=c.r)&(d>=.215)&(y@p.T>=((d+c.r-1)/2)[:,None]-1e-10).all(1)
    if c.tilt>0:
        ok&=y@axis>=c.tilt
    x=np.vstack((x,y[ok][:800]))
    if len(x)<20:
        raise ValueError(f'no candidates {c}')
    k=len(p)
    n=len(x)
    who=np.argmax(((x[:,None]-p)**2).sum(2),axis=1)
    z=p@g.transpose(0,2,1)
    hubs=z.argmax(2).T
    # Memory: n·s·5 floats, n·s integer masks.
    gx=(x@g.transpose(0,2,1)).transpose(1,0,2).astype(np.float32)
    contributes=gx.argmax(2).astype(np.int8)==hubs[who]
    bits=np.left_shift(np.uint8(1),hubs[who].astype(np.uint8))
    bits*=contributes
    for i in range(k):
        for j in range(i):
            if (p[i]-p[j])@(p[i]-p[j])>=.9999**2:
                covered=np.where(hubs[i]==hubs[j],np.left_shift(np.uint8(1),hubs[j].astype(np.uint8)),0)
                bits&=np.bitwise_not(covered.astype(np.uint8))
    lo=np.maximum(1-sqrt(c.r),z.max(1))
    hi=np.minimum(sqrt(c.r),1+z.min(1))
    a=shortlist[target]
    chosen=[]
    use=np.ones(n,dtype=bool)
    jitter=rng.normal(size=n)
    for it in range(min(n,512)):
        ids=np.flatnonzero(use)
        if not len(ids):
            break
        mid=(lo+hi)/2
        w=np.exp(np.clip(a.lam*(mid.sum(1)-2.5)+a.floor*(mid.min(1)-.45)+a.intercept,-np.log(a.c),np.log(a.c)))
        merit=(bits[ids]>0)@w
        if it<32:
            merit+=rng.random(len(ids))*w.mean()*1.5
        j=int(ids[(merit+.03*jitter[ids]).argmax()])
        wins=bits[j]
        bits&=np.bitwise_not(wins.copy())
        chosen.append(j)
        lo=np.maximum(lo,gx[j])
        hi=np.minimum(hi,1+gx[j])
        use[j]=False
        use&=((x-x[j])**2).sum(1)<1+1e-12
        if it>30 and merit.max()<=0:
            rest=np.flatnonzero(use)
            for i in rng.permutation(rest):
                if use[i]:
                    chosen.append(i)
                    use&=((x-x[i])**2).sum(1)<1+1e-12
                    if len(chosen)>=512:
                        break
            break
    return paired(Case(f'excite{c.index}-{c.shape}-{target}',np.vstack((p,x[chosen])),k),1024,c.seed)


def attack(i: int,g: A) -> Case:
    seed=40110+i
    shape=('simplex4','opposite','short','gram','slab','simplex5','tip','fan5')[i%8]
    r=(.366,.363,.355,.345,.3333333334,.366,.366,.366)[(i//8)%8]
    scale=(0.,.04)[(i//64)%2]
    s=Spec(i,seed,r,shape,'attack',scale,1024)
    axis=unit(np.array([0.,0.,0.,1. if len(tips(shape,r,seed))==4 else -1.]))
    return add(s,axis,g,('B','J','S20')[(i//128)%3])


def main(start: int,stop: int) -> None:
    g=frames(256,21095)
    h=frames(1024,239097)
    t0=time.monotonic()
    with (WORK/f'excite{start}.tsv').open('w') as f:
        print(header(),file=f)
        for i in range(start,stop):
            c=attack(i,g)
            r=float((c.x*c.x).sum(1).max())
            for key,angles in [('fit',g),('oos',h)]:
                t=compute(c,angles)
                print(save(t,c.key,'attack',key,r,len(c.x)),file=f,flush=True)
            if (i-start)%20==0:
                print(i,time.monotonic()-t0,flush=True)


if __name__=='__main__':
    main(int(sys.argv[1]),int(sys.argv[2]))
