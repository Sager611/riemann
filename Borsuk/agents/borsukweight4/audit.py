"""Direct cross-check of the primary empirical ratio and one-cell support bounds."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from cases import paired, tilted_tips
from core import HERE, WORK, A, Case, compute, frames
from outer import outer


def scan(x: A,g: A) -> A:
    edges=[]
    for j in range(0,len(x),32):
        i,k=np.where(cdist(x[j:j+32],x,'sqeuclidean')>=.9999**2)
        edges.extend(zip(i+j,k,strict=True))
    a,b=np.array(edges,dtype=int).reshape((-1,2)).T
    out=[]
    R=np.linalg.norm(x,axis=1).max()
    for q in g:
        z=x@q.T
        winner=z.argmax(1)
        cells=set(winner[a][winner[a]==winner[b]])
        lo=np.maximum(1-R,z.max(0))
        hi=np.minimum(R,1+z.min(0))
        m=(lo+hi)/2
        out.append((len(cells),sum(m)-2.5,m.min(),lo.min(),hi.min(),sum(hi-lo)))
    return np.array(out)


def ratio(t: A,y: A) -> float:
    return float((t@y)/y.sum())


def audit(path: Path,seed: int,limit: int) -> int:
    with path.open() as f:
        rows=[x for x in csv.DictReader(f,delimiter='\t') if x['weight']=='C']
    F=frames(4096,seed)
    assert len(rows)==limit
    count=0
    for row in rows:
        key=row['key']
        if key in ('m0','m1','m2'):
            continue
        folder=next(d for d in [WORK/f'held{i}' for i in range(1,6)]+[WORK/'final']
                    if (d/f'{key}.npz').exists() and (seed==60781)==(d.name=='final'))
        with np.load(folder/f'{key}.npz') as raw:
            t=raw['t']
            u=raw['u'][:,0]
        if count%4==0 or key.startswith('32204') or key.startswith('excite90'):
            with np.load(folder/f'{key}.cloud.npz') as cloud:
                x=cloud['x']
            expected=scan(x,F[:24])
            assert np.allclose(expected,t[:24,[1,6,8,24,25,7]],atol=1e-10,rtol=0)
            again=compute(Case(key,x),F[:24])
            assert np.allclose(expected,again[:,[1,6,8,24,25,7]],atol=1e-10,rtol=0)
            assert np.array_equal(outer(Case(key,x),F[:24],96)[:,0],u[:24])
        def weight(s: A,m: A) -> A:
            return np.clip(np.exp(20*s+40*m-19),.05,20)
        l=weight(t[:,6]-t[:,7]/2,t[:,24])
        h=weight(t[:,6]+t[:,7]/2,t[:,25])
        mid=weight(t[:,6],t[:,8])
        assert abs(ratio(t[:,1],mid)-float(row['est']))<6e-7
        r=float(row['upper'])
        assert abs(ratio(u,np.where(u>=r,h,l))-r)<6e-7
        assert np.all(u>=t[:,0]) and np.all(h>=mid-1e-9) and np.all(l<=mid+1e-9)
        count+=1
    return count


def controls() -> None:
    p=tilted_tips(.56)
    g=frames(24,11133)
    # Pair endpoints make both support brackets exact for the sampled directions.
    x=paired(p,120,0,g.reshape((-1,4)).copy())
    z=compute(x,g)
    assert np.abs(z[:,7]).max()<1e-8
    q=np.ascontiguousarray(g[:,[4,3,2,1,0]])
    zp=compute(x,q)
    print("planted-frame differences",np.flatnonzero((abs(z-zp)>1e-8).any(0)))
    assert np.allclose(z[:,[4,5,6,7,8,24,25,26,27]],zp[:,[4,5,6,7,8,24,25,26,27]])
    h=frames(128,713769)
    assert np.allclose(compute(x,h),compute(x,np.ascontiguousarray(h[:,[4,3,2,1,0]])))
    # Scaling the invalid pair outside diameter one must be rejected.
    try:
        compute(Case('invalid',1.001*p.x),g)
    except ValueError:
        pass
    else:
        raise AssertionError("diameter check missing")


if __name__=='__main__':
    assert __debug__
    controls()
    print('Independent replays',audit(HERE/'RESULTS.tsv',299051,23),audit(HERE/'CONFIRM.tsv',60781,15))
