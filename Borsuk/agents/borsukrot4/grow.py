"""Centred fan: numerical lower samples from spherical leaves & radial completion."""
from collections.abc import Iterator
from itertools import combinations
import numpy as np
from attack import A, RADII, SEED, basis, panel, score


def seeds(r: float) -> Iterator[tuple[str,A]]:
    k = 3 if r<=1/3 else 4
    for m in range(k,6):
        yield 'simplex'+str(m),np.pad(basis(m-1)*(m*r/(m-1))**.5,((0,0),(0,5-m)))
    # Unit simplex on k-1 points; reflect the last point across all the others.
    z = basis(k-2)/2**.5
    h = (r-(k-2)/(2*(k-1)))**.5
    p = np.column_stack((z,np.full(k-1,h)))
    v = p[-1] - p[:-1].T @ np.linalg.lstsq(p[:-1].T,p[-1],rcond=None)[0]
    yield 'short',np.pad(np.vstack((p,p[-1]-2*v)),((0,0),(0,5-k)))
    a = (r-.25)**.5
    yield 'opposite',np.array([[.5,0,a,0],[-.5,0,a,0],[0,.5,-a,0],[0,-.5,-a,0]])


def grow(p: A, r: float, seed: int, k: int=1536) -> A:
    rng = np.random.default_rng(seed)
    n = len(p)
    x = np.empty((k,4))
    x[:n] = p
    weights = np.linalg.lstsq(np.vstack((p.T,np.ones(n))),[0,0,0,0,1.],rcond=None)[0]
    assert weights.min()>-1e-10 and np.linalg.norm(weights @ p)<1e-9
    choices = []
    for m in range(1,4):
        for subset in combinations(p,m):
            y = np.array(subset)
            c = np.linalg.lstsq(y,np.full(m,r-.5),rcond=None)[0]
            rad = r-c@c
            if rad<1e-10 or np.max(abs(y@c-(r-.5)))>1e-9:
                continue
            z = rng.normal(size=(4096//m,4-m)) @ np.linalg.qr(y.T,mode='complete')[0][:,m:].T
            z *= np.sqrt(rad)/np.linalg.norm(z,axis=1)[:,None]
            choices.append(z+c)
    if choices:
        u = np.vstack(choices)
        u = u[(u@p.T).min(1) >= r-.5-1e-12]
        rng.shuffle(u)
        for q in u:
            if n>=k*3//4:
                break
            a = x[:n]@q
            if a.min()>=r-.5-1e-12 and a.max()<r-1e-13:
                x[n]=q
                n+=1
    # Radial extension up to ball or first partner. Every step preserves diameter.
    z = rng.normal(size=(k-n,4))
    z /= np.linalg.norm(z,axis=1)[:,None]
    d = np.full(k,1-r)
    for v in z:
        a = x[:n]@v
        b = min(np.sqrt(r),(a+np.sqrt(a*a+d[:n])).min())
        d[n] = 1-b*b
        x[n] = b*v
        n+=1
    return x


if __name__ == '__main__':
    g = panel(4096)
    h = panel(8192,seed=SEED+8192)
    for r in RADII:
        best = -1
        for i,(name,p) in enumerate(seeds(r)):
            x = grow(p,r,SEED+10*i)
            count = score(x,g,1-1e-10)
            print(r,name,count,score(x,g,.9999),flush=True)
            if count>best:
                best,case,winner = count,name,x
        print('holdout',r,case,score(winner,h,1-1e-10),score(winner,h,.9999),flush=True)
