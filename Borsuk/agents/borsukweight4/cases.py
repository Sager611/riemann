"""Named finite attacks and adaptable star/diameter-first completions."""
from __future__ import annotations

import gzip
import json
import sys
from collections.abc import Iterator
from ctypes import CDLL, c_double, c_int
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.spatial.distance import cdist

from core import BASE, WORK, A, Case, compute, frames, report

# core adds the sibling numerical modules to the import path.
# isort: split
from attack import SEED, basis
from grow import grow, seeds


def unit(a: A) -> A:
    return a/np.linalg.norm(a,axis=-1,keepdims=True)


def paired(c: Case,n: int,seed: int,U: A|None=None) -> Case:
    import numpy.ctypeslib as ctl
    ptr=ctl.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn=CDLL(str(WORK/'fan.so')).complete
    fn.argtypes=(c_int,ptr,c_int,ptr,c_double,ptr)
    fn.restype=c_int
    if U is None:
        U=unit(np.random.default_rng(seed).normal(size=(n,4)))
    x=np.empty((len(c.x)+2*n,4))
    x[:len(c.x)]=c.x
    assert U.shape==(n,4) and abs((U*U).sum(1)-1).max()<2e-12
    R2=float((c.x*c.x).sum(1).max())
    if c.key.startswith('axialTip'):
        R2=-R2
    err=np.empty(n)
    U=np.ascontiguousarray(U)
    start=0
    failed=0
    while start<n:
        code=fn(len(c.x)+2*start,x,n-start,U[start:],R2,err[start:])
        if code>=0:
            break
        start-=code+1
        failed+=1
        if failed>8:
            raise ValueError(f'no compatible support {c.key} at {start}/{n}: {err[start]}')
        print('replace normal',c.key,start,err[start],flush=True)
        U[start]=unit(np.random.default_rng(seed+failed+61003).normal(size=4))
    assert err.max()<=1+1e-10
    return Case(f'{c.key}.p{n}.{seed}',x,c.contacts)


def previous() -> Iterator[Case]:
    for r in (.32,1/3,.345,.363,.366):
        for i,(name,p) in enumerate(seeds(r)):
            if name in ('simplex4','short','opposite'):
                yield Case(f'{r:.6f}-{name}',grow(p,r,SEED+10*i),len(p))


def archive() -> Iterator[Case]:
    for f in sorted((BASE/'borsukcomplete45/data').glob('*.gz')):
        row=json.loads(gzip.decompress(f.read_bytes()))
        yield Case('full-'+f.stem,np.array(row[6],float)/10**7)
    for folder in ('borsukcomplete4','borsukarc4'):
        for f in sorted((BASE/folder/'data').glob('*.gz')):
            yield Case(folder+'-'+f.stem,np.loadtxt(f)/(1e8*sqrt(3)))


def prior() -> Iterator[Case]:
    row=json.loads((BASE/'cex4/out/tstar_r333_cert.json').read_text())
    yield Case('core46',np.array([[float(Q(a))+sqrt(3)*float(Q(b)) for a,b in p]
                                  for p in row['points']]),3)
    from attack import small
    for name,p in small(None):
        yield Case('open5-'+name,p)


def blockers() -> Iterator[Case]:
    sys.path.insert(0,str(BASE.parent.parent))
    from Borsuk.agents.borsuklift4.exact import decode
    for key,row in json.loads((BASE/'borsuklift4/tests.json').read_text()).items():
        c=decode(row)
        yield Case('lift-'+key,np.array(c.p+c.x,float),len(c.p))
    sys.path.insert(0,str(BASE/'borsukcap4'))
    from rings import inputs
    for key,_,p in inputs():
        yield Case('cap-'+key,np.array(p,float))
    for key,row in json.loads((BASE/'borsukpower4/hard.json').read_text()).items():
        p=np.array([[float(Q(*y)) for y in x] for x in row[0]])
        yield Case('power-'+key,np.vstack((p,np.array(row[1],float)/1e12)),len(p))
    for c in prior():
        yield c
    for f in sorted((BASE/'ub38/sets').glob('*.json')):
        yield Case(f.stem,np.array(json.loads(f.read_text())['points_float']))


def tilted_tips(R: float) -> Case:
    # WEIGHTS.md, with gap to shift .56 upwards. Solve lengths separately.
    tips=basis(4)/sqrt(.8)
    p=list(tips*R)
    s=.546
    for (i,j,k,l,a) in ((0,1,2,3,4),(0,2,1,4,3)):
        u=unit(-tips[i]-tips[j]+tips[a]*.0001)
        v=unit(-tips[k]-tips[l]+tips[a]*.0001)
        t=s*(u@v)+sqrt(1-s*s+(s*(u@v))**2)
        p.extend((u*t,v*s))
    return Case(f'tilt{R:.6f}',np.array(p),5)


def chord_circle(r: float,n: int=96) -> Case:
    # Mixed 02|14 orbit of borsukrot4 A plus four exact contacts.
    a,b,c=sqrt((r-.25)/109),sqrt(r/13),sqrt(r/769)
    contact=[[.5,0,-10*a,3*a],[-.5,0,-10*a,3*a],[0,0,3*b,2*b],[0,0,12*c,-25*c]]
    v=np.array([[sqrt(5),1,sqrt(10),0],[sqrt(5),1,-sqrt(10),0],
                [-sqrt(5),1,0,sqrt(10)],[-sqrt(5),1,0,-sqrt(10)],[0,-4,0,0]])/4
    x,y=unit(np.array([3*v[0]+5*v[2],4*v[1]+5*v[4]]))
    R=1/np.linalg.norm(x-y)
    for i in range(n):
        t=i*2*pi/n
        g=np.eye(4)
        g[:2,:2]=[[cos(t),sin(t)],[-sin(t),cos(t)]]
        for z in (x,y):
            contact.append(list(R*z@g))
    return Case(f'circle{r:.6f}',np.array(contact),4)


def hopf(n: int=4096,seed: int=201) -> Case:
    # Not a real set: only match consecutive rows, never all pairs.
    rng=np.random.default_rng(seed)
    u=unit(rng.normal(size=(n*12,4)))
    u=u[u[:,0]>=.5][:n]
    m=u[:,[1,0,3,2]]*np.array([-1,1,-1,1])/sqrt(12)
    return Case('invalidHopf',np.stack((m+u/2,m-u/2),axis=1).reshape(-1,4),invalid=True)


def prune(c: Case,n: int,seed: int) -> Case:
    # Greedy compatible chord subfamily. Its centre need not be circumcentral.
    rng=np.random.default_rng(seed)
    x=c.x.reshape(-1,2,4)
    buf=np.empty_like(c.x)
    k=0
    for i in rng.permutation(len(x)):
        if k and cdist(buf[:k],x[i],'sqeuclidean').max()>1+1e-11:
            continue
        buf[k:k+2]=x[i]
        k+=2
        if k>=2*n:
            break
    return Case(f'prunedHopf{seed}',buf[:k].copy())


def contacts(r: float,name: str) -> A:
    if name in ('simplex4','simplex5','short','opposite'):
        return next(v for s,v in seeds(r) if s==name)
    if name.startswith('light'):
        h=float(name[5:])
        return np.vstack((np.column_stack((sqrt(4*r*(1-h*h)/3)*basis(3),np.full(4,-sqrt(r)*h))),
                          [0.,0.,0.,sqrt(r)]))
    raise ValueError(name)


def polar(r: float,name: str,seed: int,count: int=1024,axis: A|None=None,cut: float=0.) -> Case:
    # One-sided polar stars. Retain the compatible extremal sphere first, then interior leaves.
    p=contacts(r,name)
    rng=np.random.default_rng(seed)
    if axis is None:
        axis=np.array([0.,0.,0.,-1. if len(p)==5 else 1.])
    sel=[]
    for rad in (True,False):
        for q in p:
            y=rng.normal(size=(max(16384,16*count),4))
            if rad:
                t=1-.5/r
                b=unit(y-(y@q)[:,None]*q/r)
                y=t*q+sqrt(r*(1-t*t))*b
            else:
                y=unit(y)+q
            ok=((y*y).sum(1)<=r+1e-12)&(y@axis>=cut)
            z=y[ok]
            z=z[(cdist(z,p,'sqeuclidean')<=1+1e-12).all(1)]
            if len(z):
                sel.append(z)
    buf=np.empty((count+len(p),4))
    n=len(p);buf[:n]=p
    if sel:
        for q in rng.permutation(np.vstack(sel)):
            if n==len(buf):
                break
            if (buf[:n]@q-.5*(buf[:n]*buf[:n]).sum(1)).min()>=(q@q-1)/2-1e-12:
                buf[n]=q
                n+=1
    return Case(f'star{r:.6f}-{name}-{seed}',buf[:n].copy(),len(p))


def controls() -> Iterator[Case]:
    for R in (.56,sqrt(.314),.563):
        yield tilted_tips(R)
    for r in (.314,.32,1/3,.345,.363):
        yield chord_circle(r)
    for i in range(3):
        yield prune(hopf(),128,37+i)
    for n in ('simplex4','opposite','short','simplex5','light0.04'):
        for i,r in enumerate((.34,.355,.363,.366)):
            yield polar(r,n,43+i)
    yield hopf()


def rev(n: int,seed: int) -> tuple[A,A]:
    # Full rotational body, support and number of bad cells for almost every frame.
    a=frames(n,seed)[:,:,0]
    a.sort(1)
    w=np.sqrt(1-a*a)
    h=np.where(a< -sqrt(.75),1+a/sqrt(3),np.where(a<=0,-a/sqrt(12)+w*.5,
        np.where(a<sqrt(.75),1-a/sqrt(12)-w*.5,a/sqrt(3))))
    a*=sqrt(.8)
    b=-a.copy()
    for j in range(4):
        merge=b[:,j]>b[:,-1]
        m=(b[merge,j]+(j+1)*b[merge,-1])/(j+2)
        b[merge,:j+1]=m[:,None]
        b[merge,-1]=m
    pole=(b*b).sum(1)>=.25
    rim=np.zeros(n,bool)
    for i in range(4):
        js=np.delete(np.arange(1,5),i)
        for s in product([-1,1],repeat=3):
            if s[0]<0:
                continue
            t=(a[:,js]-a[:,:1])*s
            z=-(t*a[:,js]).sum(1)/a[:,i+1]
            rim |= (np.abs(z)<=a[:,i+1]-a[:,0]) & ((t*t).sum(1)+z*z-(t.sum(1)+z)**2/5>=3)
    return h,pole.astype(float)+rim


if __name__=='__main__':
    g=frames(512,9051)
    for body in (list(previous())[-3],tilted_tips(.56),chord_circle(.363),polar(.366,'opposite',11),hopf()):
        report(body.key,compute(body,g))
        if not body.invalid:
            bigger=paired(body,1024,45)
            report(bigger.key,compute(bigger,g))
    h,ev=rev(16384,SEED)
    print('pole+rim',ev.sum(),(ev>0).sum(),np.mean(h.sum(1)))
