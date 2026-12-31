"""Cross-check numerical panel outputs, score signed risks and write compact report tables."""
from __future__ import annotations

import csv
import sys
from collections.abc import Iterator
from pathlib import Path

import numpy as np

from cases import rev
from challenge import bound, ends, shortlist
from core import HERE, WORK, A, ratio
from test import CHECK


def weighted(b: A,lo: A,hi: A) -> tuple[float,float,float]:
    # Independent optimum, trying all monotone thresholds at integer multiplicities.
    best=-1.
    err=ess=0.
    for i in range(-1,6):
        w=np.where(b>i,hi,lo)
        y,u,v=ratio(b,w)
        if y>best:
            best,err,ess=y,u,v
    assert abs(best-bound(b,lo,hi))<1e-10
    return best,err,ess


def bet(b: A,lo: A,hi: A,rho: float,c: float) -> float:
    x=(b-rho)*np.where(b>rho,hi,lo)
    return float(np.log1p(-.9*x/((5-rho)*c)).sum())


def rows(names: list[str],seed: int) -> Iterator[tuple[str,A,A,bool]]:
    for folder in names:
        for path in sorted((WORK/folder).glob('*.npz')):
            if path.name.endswith('.cloud.npz'):
                continue
            with np.load(path) as a:
                assert a['seed']==seed
                t,u=a['t'],a['u']
                assert np.all(t[:,0]<=u[:,0])
                yield path.stem,t,u,False
    if seed in (299051,60781):
        for k,r in [(0,1/3),(1,.366),(2,.366)]:
            p=np.load(WORK/f'm{k}-{r:.6f}-{seed}.npy')
            t=np.zeros((len(p),28))
            h=p[:,:5]
            t[:,6]=h.sum(1)-2.5
            t[:,8]=t[:,24]=t[:,25]=h.min(1)
            t[:,1]=p[:,5]
            u=np.zeros((len(h),4))
            u[:,0]=p[:,6]
            u[:,1]=p[:,6]-p[:,5]
            if k==0:
                _,v=rev(len(p),seed)
                assert np.all((t[:,1]<=v)&(v<=u[:,0]))
                t[:,1]=u[:,0]=v
                u[:,1]=0
            yield f'm{k}',t,u,True


def report(out: Path,folders: list[str],seed: int) -> None:
    with out.open('w') as f:
        print('key','weight','N','B','U','ambig','est','se','ESS','upper','upperSE','bet85','bet100','low',sep='\t',file=f)
        for key,t,u,analytic in rows(folders,seed):
            for name in CHECK:
                tilt=shortlist[name]
                x,err,ess=ratio(t[:,1],tilt(t))
                a,b=ends(tilt,t)
                assert np.min(b-a)>-1e-7
                upper,se,_=weighted(u[:,0],a,b)
                low=min(ratio(t[:,0] if not analytic else t[:,1],np.where(
                    (t[:,0] if not analytic else t[:,1])>k,a,b))[0] for k in range(-1,6))
                fields=[t[:,1].mean(),u[:,0].mean(),u[:,1].mean(),x,err,ess,upper,se,
                        *(bet(u[:,0],a,b,l,tilt.c) for l in (.85,1.)),low]
                print(key,name,len(t),*(f'{float(z):.6f}' for z in fields),sep='\t',file=f)


def rank(path: Path) -> None:
    with path.open() as f:
        result=list(csv.DictReader(f,delimiter='\t'))
    for tag in CHECK:
        v=[x for x in result if x['weight']==tag]
        a=max(v,key=lambda x:float(x['est']))
        b=max(v,key=lambda x:float(x['upper']))
        print(tag,len(v),a['key'],a['est'],a['se'],b['key'],b['upper'],b['upperSE'],
              'min log e',min(float(x['bet85']) for x in v))


if __name__=='__main__':
    dst=HERE/sys.argv[1]
    report(dst,sys.argv[3:],int(sys.argv[2]))
    rank(dst)
