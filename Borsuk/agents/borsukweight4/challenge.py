"""Parametric challenge to shortlisted weights. Separate screening and held-out seeds."""
from __future__ import annotations

import sys
import time
from collections.abc import Iterator
from dataclasses import replace

import numpy as np

from adverse import forge, schedule
from cases import archive, blockers, controls, paired, previous
from core import WORK, A, Case, clip, compute, frames, ratio
from tune import Tilt

shortlist={
    'plain':Tilt('h',0,0,0,0,10),
    'S20':Tilt('h',20,0,0,0,10),
    'smin':Tilt('h',0,40,0,0,10),
    'A':Tilt('h',20,80,0,-1,10),
    'B':Tilt('h',10,40,0,-1,20),
    'C':Tilt('h',20,40,0,-1,20),
    'D':Tilt('max',30,20,120,-1,20),
    'E':Tilt('soft',20,20,20,-1,20),
    'F':Tilt('radial',30,40,20,-1,20),
    'G':Tilt('h',15,60,0,-1,20),
    'H':Tilt('h',15,60,0,-1,12),
    'I':Tilt('h',20,40,0,0,10),
    'J':Tilt('h',20,80,0,-2,20),
}


def ends(tilt: Tilt,t: A) -> tuple[A,A]:
    assert tilt.axis=='h'
    return tuple(clip(tilt.lam*(t[:,6]+d*t[:,7]/2)+tilt.floor*(t[:,j]-.45)+tilt.intercept,
                      tilt.c) for d,j in [(-1,24),(1,25)])


def bound(b: A,low: A,high: A) -> float:
    v=float(np.average(b,weights=high))
    for _ in range(6):
        w=np.where(b>v,high,low)
        v=float(np.average(b,weights=w))
    return v


def save(t: A,key: str,group: str,tag: str,r: float,n: int) -> str:
    fields=[key,group,tag,f'{r:.9f}',str(n),str(len(t))]
    score=[]
    for _,tilt in shortlist.items():
        w=tilt(t)
        x,s,e=ratio(t[:,1],w)
        score.extend((x,s,e/len(t)))
        if tilt.axis=='h':
            a,b=ends(tilt,t)
            score.append(bound(t[:,1],a,b))
        else:
            score.append(-1.)
        score.extend((ratio(t[:,0],w)[0],ratio(t[:,2],w)[0],ratio(t[:,3],w)[0]))
    score.extend((np.mean(t[:,1]==0),np.mean(t[:,7]),np.mean(t[:,25]-t[:,24])))
    return '\t'.join([*fields,*(f'{float(v):.7f}' for v in score)])


def header() -> str:
    cols=['key','group','tag','r','size','frames']
    cols.extend(f'{name}{suf}' for name in shortlist for suf in ('','_se','_ess','_box','_strict','_999','_995'))
    cols.extend(['good','gap','mingap'])
    return '\t'.join(cols)


def fixture_samples() -> Iterator[Case]:
    yield from previous()
    yield from controls()
    yield from blockers()
    yield from archive()


def training(i: int) -> Iterator[Case]:
    for j in range(32):
        rng=np.random.default_rng(5031+i*1024+j)
        s=schedule(i)
        r=float(np.clip(s.r+rng.uniform(-.003,.009),.314,.366))
        # Vary contacts, clouds, polar bias, contact shape and budgets.
        yield forge(replace(s,index=i*100+j,seed=int(rng.integers(10**7)),r=r,
                            tilt=float(abs(s.tilt+rng.normal()*.13)),total=1440))


def chosen() -> list[int]:
    tilts=[shortlist[x] for x in ('plain','S20','A','B','C','D','E','F','G','J')]
    vals=[]
    for i in range(1200):
        t=np.load(WORK/f'dev{i}.npy')
        vals.append([ratio(t[:,1],tilt(t))[0] for tilt in tilts])
    return sorted(set(np.argsort(-np.array(vals),axis=0)[:2].ravel().tolist()))


def adversaries() -> Iterator[Case]:
    for i in chosen():
        yield forge(schedule(i))
        yield from training(i)


def tabulate(group: str,N: int,seed: int,sub: int=0) -> None:
    g=frames(N,seed)
    t0=time.monotonic()
    jobs={'adv':adversaries,'data':fixture_samples}
    with (WORK/f'{group}{sub}.tsv').open('w') as f:
        print(header(),file=f)
        for i,c in enumerate(jobs[group]()):
            x=c.x
            r=float((x*x).sum(1).max())
            t=compute(c,g)
            print(save(t,c.key.replace(' ','_'),group,'raw',r,len(x)),file=f)
            if i%50==0:
                print(i,c.key,round(time.monotonic()-t0,1),flush=True)
            if not c.invalid and r>.27 and len(x)<4096:
                q=paired(c,768,seed+231)
                u=compute(q,g)
                print(save(u,c.key.replace(' ','_'),group,'d768',r,len(q.x)),file=f,flush=True)
    print(group,'time',round(time.monotonic()-t0,2))


if __name__=='__main__':
    tabulate(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
