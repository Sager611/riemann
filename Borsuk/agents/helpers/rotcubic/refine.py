"""Independent pools, active-axis neighbourhoods and joint-chord replay."""
from __future__ import annotations

import ast
from ctypes import c_double, c_int
from itertools import permutations
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial import Chebyshev
from numpy.typing import NDArray

from moments import A, exponents, feature, target
from search import HERE, IPTR, LIB, P, POPC, PTR, Profile, axes, check, design, profile, samples, separate

LIB.batch_bounds.argtypes = PTR,c_int,c_int,PTR,c_double,c_int,PTR,IPTR,IPTR
LIB.batch_bounds.restype = c_int

def costs(g: Profile,q: A,depth: int) -> A:
    result=[]
    for i in range(0,len(q),1024):
        masks,_,c = separate(g,q[i:i+1024],depth)
        result.append(c*(1-POPC[masks]))
    return np.concatenate(result)

def bracket(n: int,seed: int,depth: int) -> None:
    with np.load(HERE/'cubic-best.npz') as data:
        g = Profile(Chebyshev(data['f']),float(data['r']),0.,0.,0.)
        qa = data['q']
    q = np.vstack((qa,axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    lo,hi,c = np.zeros(len(q),dtype=np.int32),np.zeros(len(q),dtype=np.int32),np.zeros(len(q))
    for j in range(0,len(q),1024):
        k = min(j+1024,len(q))
        x,c[j:k] = samples(g.f,q[j:k])
        w = np.zeros((k-j,5,2,4))
        LIB.batch_bounds(P,k-j,50,x,g.r,depth,w,lo[j:k],hi[j:k])
    lower = design(q,c*(1-POPC[hi]),3)
    upper = design(q,c*(1-POPC[lo]),3)
    print('bracket',len(q),int(np.sum(lo!=hi)),lower.value,upper.value,
          'active differences',int(np.sum(lo[lower.active]!=hi[lower.active])),
          'dual',lower.dual.tolist(),flush=True)
    np.savez_compressed(HERE/'cubic-bracket.npz',q=q[lower.active],lo=lo[lower.active],
                        hi=hi[lower.active],c=c[lower.active],weights=lower.weights,
                        dual=lower.dual,ee=lower.ee,minimum=lower.value,seed=seed,pool=len(q))

def joint_costs(g: Profile,q: A,depth: int,budget: int) -> tuple[A,A,A]:
    x,c = samples(g.f,q)
    z = np.zeros((len(q),44))
    for i in range(len(q)):
        LIB.joint(1,P,50,x[i:i+1],50,g.r,depth,budget,z[i:i+1])
    return c*(1-z[:,2]),c,z

def store(tag: str,g: Profile,q: A,c: A,depth: int,seed: int) -> A:
    opt = design(q,c,g.f.degree())
    a = opt.active
    masks,w,cc = separate(g,q[a],depth)
    assert np.max(np.abs(cc*(1-POPC[masks])-c[a]))<1e-8
    margin = check(g,q[a],masks,w)
    np.savez_compressed(HERE/(tag+'.npz'),seed=seed,q=q[a],w=w,mask=masks,
                        weights=opt.weights,dual=opt.dual,ee=opt.ee,f=g.f.coef,r=g.r,
                        plus_t=g.plus_t,minus_t=g.minus_t,c=cc,cost=c[a],margin=margin,
                        minimum=opt.value,pool=len(q))
    print(tag,len(q),opt.value,margin,'dual_slack',opt.minslack,'dual',
          np.round(opt.dual,10).tolist(),flush=True)
    return opt.dual

def normalize(q: A) -> A:
    q.sort(axis=1)
    q -= q.mean(1,keepdims=True)
    return q/np.linalg.norm(q,axis=1,keepdims=True)

def probe(vals: list[str]) -> None:
    q=normalize(np.array([[float(x) for x in vals]]))
    g=profile((1.,),1.)
    x,c=samples(g.f,q)
    w=np.zeros((1,5,2,4))
    lo,hi=np.zeros(1,dtype=np.int32),np.zeros(1,dtype=np.int32)
    LIB.batch_bounds(P,1,50,x,g.r,120,w,lo,hi)
    print(q[0].tolist(),'C',float(c[0]),'masks',int(lo[0]),int(hi[0]),check(g,q,lo,w))

def cubic(n: int,seed: int,depth: int) -> None:
    q = np.vstack((axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    best = float('inf')
    chosen = profile((1.,),1.)
    costs0 = np.zeros(len(q))
    for scale in (.968,.976,.985,.993,1.):
        g = profile((1.,),scale)
        assert .314<=g.r*g.r<=.366
        c = costs(g,q,depth)
        v = design(q,c,3).value
        print('scale',scale,len(q),v,flush=True)
        if v<best:
            chosen,costs0,best = g,c,v
    print('chosen',chosen.f.coef.tolist(),chosen.r,flush=True)
    g,c = chosen,costs0
    rng = np.random.default_rng(seed+3)
    for std in (.05,.025,.013,.007,.004,.002,.001,.0005,.00025,.00012):
        opt = design(q,c,3)
        sl = c-feature(q,opt.ee)@opt.dual
        aa = np.argpartition(sl,46)[:46]
        ii = np.r_[np.repeat(opt.active,400),np.repeat(aa,35)]
        new = normalize(q[ii]+std*rng.normal(size=(len(ii),5)))
        cn = costs(g,new,depth)
        sn = cn-feature(new,opt.ee)@opt.dual
        print('pricing',std,len(q),opt.value,float(sn.min()),int(np.sum(sn<0)),flush=True)
        q,c = np.vstack((q,new)),np.r_[c,cn]
    opt = design(q,c,3)
    qn = np.vstack((axes(n*4,seed+10,0),axes(n*4,seed+11,1),axes(n*2,seed+12,2)))
    cn = costs(g,qn,depth)
    res = cn-feature(qn,opt.ee)@opt.dual
    print('holdout',len(qn),float(res.min()),int(np.sum(res<0)),flush=True)
    store('cubic-best',g,np.vstack((q,qn)),np.r_[c,cn],depth,seed)

def others(path: Path,n: int,seed: int,depth: int) -> None:
    best: dict[int,tuple[float,str,Profile]] = {}
    for line in path.read_text().splitlines():
        p = line.split(' ',5)
        if len(p)<6 or not p[0].startswith('d') or 'p' not in p[0]:
            continue
        key,_,r,val,_,tail = p
        cf = Chebyshev(ast.literal_eval(tail[tail.index(' [')+1:]))
        d = cf.degree()
        v = float(val)
        g = Profile(cf,float(r)**.5,0.,0.,0.)
        if d>3 and (d not in best or v<best[d][0]):
            best[d]=(v,key,g)
    q = np.vstack((axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    for _,key,g in best.values():
        c = costs(g,q,depth)
        store(key+'-best',g,q,c,depth,seed)

def joint_check(g: Profile,q: A,z: A) -> None:
    x,_ = samples(g.f,q)
    for pts,row in zip(x,z,strict=True):
        k,mask=int(row[2]),int(row[3])
        if not k:
            continue
        w = row[4:4+k*8].reshape(k,2,4)
        assert mask.bit_count()==k
        assert np.max(np.abs(np.linalg.norm(w[:,0]-w[:,1],axis=1)-1))<=1e-10
        assert np.max(np.linalg.norm(w,axis=2))<=g.r+1e-10
        wf = w.reshape(-1,4)
        assert np.max(np.linalg.norm(wf[:,None]-pts[None,:],axis=2))<=1+1e-10
        assert np.max(np.linalg.norm(wf[:,None]-wf[None,:],axis=2))<=1+1e-10
        p = w@P.T
        v = (p>=p.max(2,keepdims=True)-1e-10).all(1)
        labels = [i for i in range(5) if mask&(1<<i)]
        assert any(all(v[j,i] for j,i in enumerate(p)) for p in permutations(labels))

def saved() -> None:
    for path in [*sorted(HERE.glob('*-best.npz')),HERE/'cubic-joint.npz']:
        with np.load(path) as a:
            g=Profile(Chebyshev(a['f']),float(a['r']),0.,0.,0.)
            q,w=a['q'],a['weights']
            ee=exponents(2*g.f.degree())
            assert np.min(w)>0 and np.max(np.abs(w@feature(q,ee)-[float(target(e)) for e in ee]))<1e-8
            assert np.max(np.abs(np.linalg.norm(q,axis=1)-1))<1e-12
            assert np.max(np.abs(q.sum(1)))<1e-12
            if 'z' in a:
                joint_check(g,q,a['z'])
                k=a['z'][:,2]
            else:
                check(g,q,a['mask'],a['w'])
                k=POPC[a['mask']]
            _,c=samples(g.f,q)
            assert abs(float(w@(c*(1-k)))-float(a['minimum']))<1e-8
            print(path.name,float(a['minimum']),flush=True)

def joint(n: int,seed: int,depth: int,budget: int) -> None:
    with np.load(HERE/'cubic-best.npz') as data:
        g = Profile(Chebyshev(data['f']),float(data['r']),0.,0.,0.)
        qa = data['q']
    q = np.vstack((qa,axes(n,seed,0),axes(n,seed+1,1),axes(n//2,seed+2,2)))
    costs,cs,z = (np.concatenate([chunk[k] for chunk in
                  [joint_costs(g,q[i:i+1024],depth,budget) for i in range(0,len(q),1024)]])
                  for k in range(3))
    opt = design(q,costs,3)
    a = opt.active
    joint_check(g,q[a],z[a])
    np.savez_compressed(HERE/'cubic-joint.npz',q=q[a],z=z[a],weights=opt.weights,
                        dual=opt.dual,ee=opt.ee,minimum=opt.value,c=cs[a],f=g.f.coef,r=g.r,
                        seed=seed,pool=len(q))
    print('joint',len(q),opt.value,opt.dual.tolist(),opt.minslack,np.bincount(z[:,2].astype(int)).tolist(),
          flush=True)

if __name__ == '__main__':
    cmd,*args=sys.argv[1:]
    if cmd=='cubic':
        cubic(*map(int,args))
    elif cmd=='others':
        others(HERE/args[0],*map(int,args[1:]))
    elif cmd=='joint':
        joint(*map(int,args))
    elif cmd=='bracket':
        bracket(*map(int,args))
    elif cmd=='probe':
        probe(args)
    elif cmd=='saved':
        saved()
    else:
        raise ValueError(cmd)
