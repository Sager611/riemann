"""Numerical centred-fan attacks. Run from repository root with NumPy and SciPy."""
from collections.abc import Iterator
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from numpy.typing import NDArray
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parents[1]

A = NDArray[np.float64]
I = NDArray[np.int64]
SEED = 314592
RADII = (.32, 1/3, .345, .363)


def basis(n: int) -> A:
    return np.linalg.qr(np.eye(n+1)[:, :n]-1/(n+1))[0]


def panel(count: int, n: int = 4, seed: int = SEED) -> A:
    rng = np.random.default_rng(seed+n)
    q, d = np.linalg.qr(rng.normal(size=(count,n,n)))
    q *= np.sign(np.diagonal(d,axis1=1,axis2=2))[:,None,:]
    return (q @ basis(n).T)


def pairs(x: A, t: float) -> tuple[I,I]:
    left, right = [], []
    for i in range(0,len(x),64):
        z = cdist(x[i:i+64], x, 'sqeuclidean')
        assert z.max() <= 1+1e-8, z.max()
        a,b = np.where(z >= t*t)
        good = a+i < b
        left.append(a[good]+i)
        right.append(b[good])
    return np.concatenate(left), np.concatenate(right)


def score(x: A, g: A, t: float) -> int:
    a,b = pairs(x,t)
    step = min(512, 1500000//max(len(a),len(x)))
    count = 0
    for i in range(0,len(g),step):
        idx = (x @ g[i:i+step]).argmax(axis=2).astype(np.int8)
        count += int(np.any(idx[:,a]==idx[:,b],axis=1).sum())
    return count


def small(cap: Path | None) -> Iterator[tuple[str,A]]:
    if cap is not None:
        sys.path.insert(0,str(cap))
        from rings import inputs
        for name,_,x in inputs():
            yield name, np.array(x,float)
    for subdir,pat in [('open5/kkm','**/cert*.json'),('open5b/certs','al_*.json'),
                       ('open5b/certs/eq','*_cert_*.json'),('open5b/certs/atlas','*.json')]:
        for f in sorted((ROOT/subdir).glob(pat)):
            j = json.loads(f.read_text())
            rows = j.get('contacts',j.get('contacts5'))
            if rows is None:
                continue
            for b in j.get('blockers',[j]):
                rows += b['x'] + b['y']
            x = np.array([[float(Fraction(t)) for t in row] for row in rows])
            if x.shape[1]==5:
                assert np.abs(x.sum(1)).max()<1e-8
                x = x @ basis(4)
            assert np.max((x*x).sum(1)) <= float(Fraction(j['R']))+1e-8
            yield f.stem,x
            if len(x)==25:
                yield f.stem+'-noncontacts',x[5:]


def revolution(n: int, r: float, count: int) -> None:
    # Pole and full rim. At r=1/3 the extra arcs of the revolved Reuleaux
    # triangle have no additional capture events (see note).
    assert r<=1/3
    a = panel(count,n)[:,0,:]
    a.sort(1)
    # Isotonic projection of -a to the cone maximising its last coordinate.
    b = -a.copy()
    for j in range(n):
        merge = b[:,j] > b[:,-1]
        m = (b[merge,j]+(j+1)*b[merge,-1])/(j+2)
        b[merge,:j+1] = m[:,None]
        b[merge,-1] = m
    pole = (b*b).sum(1) >= (1/(2*r)-1)**2
    rim = np.zeros(count,bool)
    if r==1/3:
        for i in range(n):
            js = np.delete(np.arange(1,n+1),i)
            for s in product([-1,1],repeat=n-1):
                if s[0]<0:
                    continue
                t = (a[:,js]-a[:,:1])*s
                w = -(t*a[:,js]).sum(1)/a[:,i+1]
                rim |= (np.abs(w)<=a[:,i+1]-a[:,0]) & (
                    (t*t).sum(1)+w*w-(t.sum(1)+w)**2/(n+1)>=3)
    print('pole,rim,union',n,r,count,pole.sum(),rim.sum(),(rim|pole).sum())


def samples(g: A,paths: list[str]) -> None:
    for name,x in small(Path(paths[0]) if paths else None):
        print('small',name,len(x),round(float((x*x).sum(1).max()),7),
              score(x,g,1-1e-10),score(x,g,.9999))
    if len(paths)<2:
        return
    for f in sorted(Path(paths[1]).glob('*.gz')):
        x = np.loadtxt(f)/(1e8*np.sqrt(3))
        print('arc',f.stem,len(x),1/3,score(x,g,.9999),flush=True)


if __name__ == '__main__':
    args = sys.argv[1:]
    if args[0]=='rev':
        for n in (4,5,6):
            for r in RADII[:2]:
                revolution(n,r,int(args[1]))
    if args[0]=='small':
        samples(panel(int(args[1])),args[2:])
