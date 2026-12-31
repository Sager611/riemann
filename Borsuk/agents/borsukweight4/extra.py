"""Direct treatment of the anti-cap body, polar stars moved inside the band, and cyclic blockers."""
from __future__ import annotations

import json
from collections.abc import Iterator
from math import cos, pi, sqrt

import numpy as np
from scipy.spatial.distance import cdist

from cases import paired, tilted_tips
from core import BASE, Case, compute
from test import test


def anti(R: float) -> Case:
    z=tilted_tips(R)
    case=Case('axialTip'+str(R),z.x,5)
    y=paired(case,4096,518500)
    p=y.x[:5]
    x=y.x[np.linalg.norm(y.x,axis=1)>.55]
    # Independent formula: farthest point on the small sphere or one seam.
    w=np.linalg.norm(x,axis=1)
    v=(x@p.T).max(1)/R
    h=(1-.45**2-R*R)/(2*R)
    sq=w*w+.45**2+2*np.where(v*.45<=h*w,.45*w,
        v*h+np.sqrt(np.maximum(0,(w*w-v*v)*(.45**2-h*h))))
    assert sq.max()<=1+3e-8
    forced=compute(y,np.ascontiguousarray((p/R)[None]))
    assert forced[0,0]>=2 and abs(forced[0,6]-5*(R-.5))<1e-8
    print(case.key,'outer posts',len(x),'max',sq.max(),'forced',forced[0,0],flush=True)
    return y


def stars(r: float) -> Iterator[Case]:
    for f in sorted((BASE/'ub38/sets').glob('*.json')):
        y=np.array(json.loads(f.read_text())['points_float'])
        k=5 if 'reg5' in f.stem else 4
        p=y[:k]
        R=np.linalg.norm(p[0])
        assert np.abs((p*p).sum(1)-R*R).max()<2e-8
        j=np.argmax(cdist(y[k:],p),axis=1)
        z=y[k:]-p[j]
        assert np.abs((z*z).sum(1)-1).max()<2e-8
        a=(sqrt(r)-.5)/(R-.5)
        # Interpolate with matching diameters of the centred half-ball.
        u=a*y[k:]+(1-a)*.5*z
        v=a*p[j]-(1-a)*.5*z
        yield paired(Case(f'polar-{f.stem}-{r}',np.vstack((sqrt(r)*p/R,u,v)),k),2048,518500)


def cyclic(r: float) -> Case:
    # C5 strict obstruction; see borsukequi4/PROOF.md.
    v=np.eye(5)-.2
    P=np.array([[cos((i-j)*2*pi/5)*.4 for j in range(5)] for i in range(5)])
    w=(np.eye(5)-P)@(v[0]-v[1])
    z=w+.05*P@(v[0]+v[1])
    lo,hi=0.,1.
    for _ in range(55):
        t=(lo+hi)/2
        y=(1-t)*v[0]+t*z
        u=y[[1,0,4,3,2]]
        L=np.linalg.norm(u-y)
        if y@y>r*L*L:
            lo=t
        else:
            hi=t
    q=np.linalg.qr(v[:,:4])[0]
    x=np.array([np.roll(a,j)@q/L for a in (y,u) for j in range(5)])
    assert abs(r-x[0]@x[0])<1e-10
    return paired(Case(f'cyclic{r}',x,10),2048,518500)


def inputs() -> Iterator[Case]:
    for R in (.56,sqrt(.314),.563):
        yield anti(R)
    for r in (.345,.366):
        yield from stars(r)
        yield cyclic(r)


if __name__=='__main__':
    test('extra',inputs(),0,1024,73281,96)
