"""Numerical search of width-one zonal Chebyshev profiles and moment quadratures."""
from __future__ import annotations

from ctypes import CDLL, c_double, c_int
from dataclasses import dataclass
from itertools import combinations
from math import sqrt
from pathlib import Path
import sys
from time import monotonic
from warnings import filterwarnings

import numpy as np
from numpy.polynomial import Chebyshev
from numpy.typing import NDArray
from scipy.optimize import OptimizeWarning, linprog
from scipy.stats import qmc

from moments import A, E, exponents, feature, target

HERE = Path(__file__).resolve().parent
B = np.zeros((5,4))
for j in range(4):
    B[:j+1,j] = 1/sqrt((j+1)*(j+2))
    B[j+1,j] = -(j+1)*B[0,j]
P = np.ascontiguousarray(B/sqrt(.8))
IJ = list(combinations(range(5),2))
G = np.vstack((P,[(P[i]-P[j])/sqrt(2.5) for i,j in IJ],
                 [(P[i]+P[j])/sqrt(1.5) for i,j in IJ]))
PTR = np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
IPTR = np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
T = Chebyshev([0.,1.])
LIB = CDLL(str(HERE/'cells.so'))
LIB.batch.argtypes = PTR,c_int,c_int,PTR,c_double,c_int,PTR,IPTR
LIB.batch.restype = c_int
LIB.joint.argtypes = c_int,PTR,c_int,PTR,c_int,c_double,c_int,c_int,PTR
LIB.joint.restype = c_int
POPC = np.array([i.bit_count() for i in range(32)])
filterwarnings('ignore',category=OptimizeWarning,message='Unrecognized options detected')

def maxabs(f: Chebyshev) -> float:
    x = f.deriv().roots()
    e = x.real[(abs(x.imag)<1e-11)&(abs(x.real)<1)]
    return float(np.max(np.abs(f(np.r_[-1.,e,1.]))))

@dataclass(frozen=True)
class Profile:
    f: Chebyshev
    r: float
    plus_t: float
    minus_t: float
    curvature: float

def profile(v: tuple[float,...], factor: float) -> Profile:
    c = np.zeros(2+2*len(v))
    c[3::2] = v
    f = Chebyshev(c)
    z = f-T*f.deriv()
    curv = max(maxabs(z),maxabs(z+(1-T*T)*f.deriv(2)))
    f *= .5*factor/curv
    def contacts(b: float) -> tuple[float,float,float,float]:
        p = f-b*T
        roots = p.deriv().roots()
        x = np.r_[0., roots.real[(abs(roots.imag)<1e-10)&(roots.real>0)&(roots.real<1)],1.]
        t = p(x)
        i,j = t.argmax(),t.argmin()
        return float(t[i]),float(t[j]),float(x[i]),float(x[j])
    lo,hi = -2*maxabs(f.deriv()),2*maxabs(f.deriv())
    for _ in range(48):
        b = (lo+hi)/2
        a,m,_,_ = contacts(b)
        if a+m>0:
            lo = b
        else:
            hi = b
    b = (lo+hi)/2
    a,m,tp,tm = contacts(b)
    assert abs(a+m)<2e-13 and tp*tm>0
    return Profile(f-b*T,.5+max(a,-m),tp,tm,.5*(1-factor))

def axes(n: int,seed: int,mode: int=0) -> A:
    rng = np.random.default_rng(seed)
    if mode==0:
        q = rng.normal(size=(n,5))
    elif mode==1:
        x = qmc.Sobol(d=3,scramble=True,seed=seed).random_base2((n-1).bit_length())[:n]
        q = np.column_stack((np.zeros(n),x,np.ones(n)))
    elif mode==2:
        x = rng.beta(.35,.35,size=(n,3))
        q = np.column_stack((np.zeros(n),x,np.ones(n)))
    else:
        raise ValueError(mode)
    q.sort(axis=1)
    q -= q.mean(1,keepdims=True)
    return q/np.linalg.norm(q,axis=1,keepdims=True)

def samples(f: Chebyshev,q: A) -> tuple[A,A]:
    a = q @ B
    t = a @ G.T
    z = f(t)
    dz = f.deriv()(t)
    x = (.5+z-t*dz)[:,:,None]*G[None]+dz[:,:,None]*a[:,None]
    return np.ascontiguousarray(np.hstack((x,x-G[None]))), np.clip(
        np.exp(20*z[:,:5].sum(1)+40*z[:,:5].min(1)+1),.05,20)

def separate(g: Profile,q: A,depth: int) -> tuple[NDArray[np.int32],A,A]:
    x,c = samples(g.f,q)
    assert np.max(np.sum(x*x,axis=2))<=g.r*g.r+2e-12
    ans = np.zeros(len(q),dtype=np.int32)
    w = np.zeros((len(q),5,2,4))
    LIB.batch(P,len(q),50,x,g.r,depth,w,ans)
    return ans,w,c

def check(g: Profile,q: A,masks: NDArray[np.int32],w: A) -> tuple[float,float,float]:
    x,_ = samples(g.f,q)
    v = (masks[:,None]&(1<<np.arange(5)))!=0
    rows,k = np.where(v)
    if not len(rows):
        return 0.,0.,0.
    z = w[rows,k]
    margin = float(np.min(np.linalg.norm(z[:,0]-z[:,1],axis=1)-1))
    excess = max(float(np.max(np.linalg.norm(z,axis=2)-g.r)),
                 float(np.max(np.linalg.norm(z[:,:,None]-x[rows,None],axis=3)-1)))
    p = z@P.T
    violation = float(np.max(p-p[np.arange(len(k)),:,k][:,:,None]))
    assert margin>0 and excess<=1e-9 and violation<=1e-9,(margin,excess,violation)
    return margin,excess,violation

@dataclass(frozen=True)
class Design:
    value: float
    dual: A
    weights: A
    active: NDArray[np.intp]
    ee: list[E]
    minslack: float

def design(q: A, cost: A, d: int) -> Design:
    ee = exponents(2*d)
    b = np.array([float(target(e)) for e in ee])
    feat = feature(q,ee)
    m = feat[:,1:]-b[1:]
    _,s,v = np.linalg.svd(m,full_matrices=False)
    transform = v.T*np.sqrt(len(q))/s
    a = np.column_stack((np.ones(len(q)),m@transform))
    rhs = np.r_[1.,np.zeros(len(ee)-1)]
    lp = linprog(cost,A_eq=a.T,b_eq=rhs,method='highs',
                 options={'threads':1,'primal_feasibility_tolerance':1e-9,
                          'dual_feasibility_tolerance':1e-9})
    if not lp.success:
        raise RuntimeError(lp.message)
    w = lp.x
    active = np.flatnonzero(w>1e-11)
    assert np.max(np.abs(w@feat-b))<1e-8
    raw = transform@lp.eqlin.marginals[1:]
    dual = np.r_[lp.eqlin.marginals[0]-raw@b[1:],raw]
    return Design(float(w@cost),dual,w[active],active,ee,float(np.min(cost-feat@dual)))

def report(key: str,g: Profile,q: A,depth: int, save: bool,which: str='') -> float:
    start = monotonic()
    chunks = [separate(g,q[i:i+1024],depth) for i in range(0,len(q),1024)]
    masks,w,c = (np.concatenate([z[k] for z in chunks]) for k in range(3))
    u = POPC[masks]
    p = design(q,c*(1-u),g.f.degree())
    print(key,len(q),g.r*g.r,p.value,np.bincount(u).tolist(),round(monotonic()-start,3),
          g.f.coef.tolist(),flush=True)
    if save or p.value<0:
        ix = p.active
        margin = check(g,q[ix],masks[ix],w[ix])
        print('  replay',len(ix),margin,'dual_slack',p.minslack,flush=True)
        np.savez_compressed(HERE/(key+which+'.npz'),q=q[ix],w=w[ix],mask=masks[ix],weights=p.weights,
                            dual=p.dual,ee=p.ee,f=g.f.coef,r=g.r,
                            plus_t=g.plus_t,minus_t=g.minus_t,c=c[ix],cost=(c*(1-u))[ix],
                            margin=margin,minimum=p.value)
    return p.value

def valid_vectors(d: int,num: int,seed: int) -> list[tuple[float,...]]:
    rng = np.random.default_rng(seed)
    ks = np.arange(3,d+1,2)
    curv = np.cos(np.linspace(0,np.pi/2,360)[:,None]*ks[None,:])*(1-ks**2)
    lat = np.column_stack([(Chebyshev.basis(int(k))-T*Chebyshev.basis(int(k)).deriv())(
        np.linspace(0,1,125)) for k in ks])
    A = np.vstack((curv,-curv,lat,-lat))
    vectors=[]
    for i in range(num):
        s,t = ((1.,.485) if i<2 else
               (float(rng.uniform(.88,1)) if i%4==0 else 1.,float(rng.uniform(.30,.70))))
        f = (s*np.cos(np.arccos(t)*ks)-t*np.cos(np.arccos(s)*ks))/(s+t)
        a = np.vstack((A,-f))
        b = np.r_[np.full(len(A),.5),-.06044]
        obj = -f if i%3==0 else rng.normal(size=len(ks))*ks**2
        out = linprog(obj,A_ub=a,b_ub=b,bounds=(None,None),options={'threads':1})
        if out.success and abs(out.x[-1])>1e-10:
            vectors.append(tuple(float(v) for v in out.x))
    return vectors

def pooled(seed: int,num: int) -> list[tuple[str,Profile]]:
    result: list[tuple[str,Profile]] = []
    rng = np.random.default_rng(seed+777)
    for d in (3,5,7,9,11,13):
        if d==3:
            vecs = [(1.,)]*3
        else:
            vecs = valid_vectors(d,num,seed+d)
            if d==5:
                vecs += [(1.,s) for s in np.linspace(-.018,.018,20)]
            if d==7:
                vecs += [(1.,-2*s+p,s) for s in np.linspace(-.055,.055,12)
                         for p in (-.006,0.,.006)]
            if d>=9 and len(vecs)>4:
                v = np.array(vecs)
                id1 = rng.integers(len(v),size=num)
                id2 = rng.integers(len(v),size=num)
                z = rng.uniform(.0,1.,size=(num,1))
                vecs += [tuple(row) for row in z*v[id1]+(1-z)*v[id2]]
        seen: set[tuple[float,...]] = set()
        for i,v0 in enumerate(vecs):
            factor = 1.-(i%5)*.004-.0005
            g = profile(v0,factor)
            if .314<=g.r*g.r<=.366:
                key = tuple(np.round(g.f.coef,7))
                if key not in seen:
                    seen.add(key)
                    result.append((f'd{d}p{i}',g))
    return result

def run_pool(n: int,seed: int,num: int,depth: int) -> None:
    q = np.vstack((axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    pool = pooled(seed,num)
    print('admissible',[(d,sum(g.f.degree()==d for _,g in pool)) for d in (3,5,7,9,11,13)],
          flush=True)
    best = {d:float('inf') for d in range(3,14,2)}
    for key,g in pool:
        p = report(key,g,q,depth,False)
        if p<best[g.f.degree()]:
            best[g.f.degree()] = p
            print('best',g.f.degree(),key,p,flush=True)
        if p<-.002:
            break

def run_scan(n: int,seed: int,num: int,depth: int) -> None:
    q = np.vstack((axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    rng = np.random.default_rng(seed+3)
    vals: list[tuple[float,...]] = [(1.,)]
    vals += [(1.,a) for a in (-.16,-.1,-.06,-.03,.03,.06,.10,.16)]
    vals += [(1.,a,b) for a in (-.18,-.12,-.06,0.,.06) for b in (-.05,-.02,.02,.05)]
    vals += [(1.,a,b) for a,b in rng.uniform([-.25,-.08],[.16,.08],size=(num,2))]
    best = {3:float('inf'),5:float('inf'),7:float('inf')}
    for k,v in enumerate(vals):
        g = profile(v,.9995)
        if not .314<=g.r*g.r<=.366:
            continue
        key = f'p{k}'
        p = report(key,g,q,depth,False)
        if p<best[g.f.degree()]:
            best[g.f.degree()] = p
            print('best',g.f.degree(),key,p,flush=True)
        if p<-.002:
            break

if __name__ == '__main__':
    cmd,*args=sys.argv[1:]
    if cmd=='scan':
        run_scan(*map(int,args))
    elif cmd=='pool':
        run_pool(*map(int,args))
    elif cmd=='one':
        key,n,seed,depth,factor,*v = args
        q = np.vstack((axes(int(n),int(seed),0),axes(int(n),int(seed)+1,1),
                       axes(int(n)//2,int(seed)+2,2)))
        g = profile(tuple(map(float,v)),float(factor))
        print('contacts',g.plus_t,g.minus_t,'curvature',g.curvature,flush=True)
        assert .314<=g.r*g.r<=.366
        report(key,g,q,int(depth),True)
    else:
        raise ValueError(cmd)
