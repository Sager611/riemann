"""Numerical proposer for finite menus; not a geometric exclusion."""

from itertools import combinations

import numpy as np
from check import CHAIN, H, make_chain
from frame_replay import EDGES, Quat
from numpy.typing import NDArray
from pair_check import CAPS, FANS, means, submask

type A = NDArray[np.float64]
type Signature = tuple[int, ...]


def transport(q: A) -> A:
    h = np.array(H,dtype=float)[None,:,:]
    a = q[:,0,None,None]
    v = q[:,None,1:]
    s = np.sum(v*v,axis=2,keepdims=True)
    return ((a*a-s)*h + 2*np.sum(v*h,axis=2,keepdims=True)*v + 2*a*np.cross(v,h))/(a*a+s)


def as_int(a: NDArray[np.bool_]) -> int:
    return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')


def sep(a: Signature,b: Signature) -> bool:
    return any(a[i]&b[j] for i in range(3) for j in range(3) if i != j)


def main() -> None:
    rng = np.random.default_rng(540014)
    base = make_chain(CHAIN,shorten=False)
    bx = np.array([z[3:] for z in base],dtype=float)
    q0 = rng.integers(-48,49,size=(65_536,4))
    qi = np.concatenate((np.array(FANS,dtype=int),q0[np.any(q0,axis=1)]))
    f = transport(np.asarray(qi,dtype=float))
    scores = bx @ f.transpose(0,2,1)
    order = scores.argsort(axis=2)
    c = order[:,:,-1]
    sorted_score = np.take_along_axis(scores,order,axis=2)
    live = np.all((c != 0) & (sorted_score[:,:,-1]-sorted_score[:,:,-2]>1e-8),axis=1)
    for i,j in EDGES:
        live &= c[:,i] != c[:,j]
    f,c,qi = f[live],c[live],qi[live]
    print('menu size',len(f),flush=True)
    ports = rng.normal(size=(1250,3)); ports /= np.linalg.norm(ports,axis=1)[:,None]
    proto: A = np.array(((320,259.5,-319.5),(320,-319.5,319.5),(-320,62.5,-108.5)),dtype=float)
    mp = (1,17,36)
    for i,j in combinations(range(3),2):
        pp = proto[[i,j]]
        ss = pp @ f.transpose(0,2,1)
        ee = np.full(len(f),-np.inf)
        for a in (1,2,3):
            for b in (1,2,3):
                if a==b: continue
                ok = np.all((c!=a)|((mp[i] & (1<<np.arange(6)))==0),axis=1) & np.all((c!=b)|((mp[j] & (1<<np.arange(6)))==0),axis=1)
                ga = ss[:,0,a]-np.max(ss[:,0,[k for k in range(4) if k!=a]],axis=1)
                gb = ss[:,1,b]-np.max(ss[:,1,[k for k in range(4) if k!=b]],axis=1)
                ee = np.maximum(ee,np.where(ok,np.minimum(ga,gb),-np.inf))
        k = int(np.argmax(ee))
        print('best at refined triple', i,j, ee[k],qi[k])
    ports = np.concatenate((proto/np.linalg.norm(proto,axis=1)[:,None],ports))
    m = means(base)
    capix = dict(zip(CAPS,range(len(CAPS)),strict=True))
    allowable = ports @ np.array([m[k][0][3:] for k in CAPS],dtype=float).T <= np.array(tuple(CAPS.values()),dtype=float)[None,:]/1000
    sig: list[dict[int,Signature]] = []
    for i,v in enumerate(ports):
        allowed = (0, *(k for k in CAPS if all(allowable[i,capix[j]] for j in CAPS if submask(j,k))))
        w = np.argmax(f @ v,axis=1)
        eligible = np.sum((w[:,None]==c) * (1 << np.arange(6)),axis=1)
        sig.append({k:tuple(as_int((w==g)&((eligible&k)==0)) for g in (1,2,3)) for k in allowed})
    cuts = tuple((1<<i)|(1<<j) for i,j in EDGES)
    ids = np.concatenate((np.array([[0,1,2]],dtype=int),rng.integers(0,len(ports),size=(150_000,3))))
    p = ports[ids]
    tests = np.ones(len(p),dtype=bool)
    for i,j in combinations(range(3),2):
        tests &= np.sum(p[:,i]*p[:,j],axis=1)<=-1/(2*np.sqrt(3))
    fails = 0
    cases = 0
    for i,j,k in ids[tests]:
        for mi,si in sig[i].items():
            for mj,sj in sig[j].items():
                if any(submask(edge,mi&mj) for edge in cuts) or sep(si,sj):
                    continue
                for mk,sk in sig[k].items():
                    if mi&mj&mk or any(submask(edge,(mi&mk)) or submask(edge,(mj&mk)) for edge in cuts):
                        continue
                    if not sep(si,sk) and not sep(sj,sk):
                        fails += 1
                        if fails <= 6:
                            print('relaxed failure', (mi,mj,mk),ports[[i,j,k]],flush=True)
                    cases += 1
        if fails>=6:
            break
    print('relaxed failures / pair residual',fails,cases,'of',np.count_nonzero(tests),'triangles')


if __name__ == '__main__':
    main()
