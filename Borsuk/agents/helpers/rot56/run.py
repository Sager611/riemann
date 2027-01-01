"""Numerical, nested finite-sample weight experiment. See REPLAY.md."""
import argparse
import csv
import ctypes as ct
import gzip
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
from typing import TypeAlias

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
SRC = ROOT.parent.parent / 'borsukcomplete56'
sys.path.insert(0, str(SRC))
from seeds import M, Case, controls, core, far, grid, hard, helm, sites

A: TypeAlias = NDArray[np.float64]
I: TypeAlias = NDArray[np.int32]
R: TypeAlias = dict[str, int | float | str]
T = np.array([.995, .999, .9999, .99999])
EPS = 1e-4
F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags='C_CONTIGUOUS')
I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags='C_CONTIGUOUS')


def native(n: int) -> ct.CDLL:
    lib = ct.CDLL(str(ROOT / 'build' / f'fan{n}.so'))
    lib.grow.argtypes = [ct.c_int] * 4 + [ct.c_double, F64, I32]
    lib.grow.restype = ct.c_int
    lib.fan.argtypes = [ct.c_int, F64, ct.c_int, F64, ct.c_int, I32, F64, F64, I32]
    lib.fan.restype = ct.c_int
    lib.extend.argtypes = [ct.c_int,F64,ct.c_int,F64,ct.c_double,F64,I32]
    lib.extend.restype = ct.c_int
    return lib


def cases() -> dict[str, tuple[Case, str]]:
    return {c.key: (c, category) for category, seq in [
        ('hard', [*hard(), *far()]),
        ('control', [c for c in controls() if c.seed == 917]),
        ('tip', [c for c in grid() if c.seed in
                 (5197, 5393, 5588, 5797, 5904, 5905, 6228, 6337, 6619, 6828, 7144, 7145)]),
        ('stress', [c for c in grid() if c.n==5 and c.seed in
                    (5587,5594,5595,5602,5695,5696,5702,5703,5796,5803,5804)]),
        ('jung', [Case(n,Fraction(n,2*(n+1)),n+1,'regular',m,94371+100*n+m)
                  for n in (5,6) for m in (0,3)]),
    ] for c in seq}


def base(c: Case, lib: ct.CDLL, num: int) -> tuple[A, str, str]:
    p = core(c, num)
    lattice = np.empty((num, c.n), np.int32)
    rc = lib.grow(num, len(p), c.mode, c.seed, int(c.r*M*M), p, lattice)
    if rc:
        raise ValueError(f'{c.key}: grow({num}, core {len(p)}) status {rc}')
    digest = sha256(lattice.astype('<i4', copy=False).tobytes()).hexdigest()
    if c.mode < 0:
        return p, digest, 'smooth-unrounded'
    x = lattice.astype(np.float64) / M
    # Keep true circumcentre-defining contacts; append when the core has different ordering.
    q, _ = sites(c)
    if np.min(np.linalg.norm(p[:, None] - q[None, :], axis=2), axis=0).max() < 1e-9:
        index = np.argmin(np.linalg.norm(p[:, None] - q[None, :], axis=2), axis=0)
        x[index] = q
        return x, digest, 'contacts-restored'
    return np.vstack((q, x)), digest, 'contacts-prepended'


def extend(lib: ct.CDLL, x: A, c: Case, levels: list[int], seed: int
           ) -> tuple[A,list[tuple[int,int,int,float]]]:
    rng = np.random.default_rng(seed+c.n)
    u = rng.normal(size=(levels[-1],c.n))
    u /= np.linalg.norm(u,axis=1)[:,None]
    y = np.empty((len(x)+2*len(u),c.n))
    y[:len(x)] = x
    residual = np.empty(len(u))
    successes = np.empty(len(u),np.int32)
    count = lib.extend(len(x),y,len(u),u,float(c.r),residual,successes)
    assert count==len(x)+2*successes[-1]
    sub = [(len(x)+2*int(successes[p-1]),p,int(successes[p-1]),float(residual[:p].max()))
           for p in levels]
    assert all(a[0]<b[0] for a,b in zip([(len(x),0,0,0.),*sub],sub))
    return y[:count], sub


def normals(n: int, frames: int, seed: int) -> A:
    rng = np.random.default_rng(seed+n)
    q, r = np.linalg.qr(rng.normal(size=(frames,n,n)))
    q *= np.sign(np.diagonal(r,axis1=1,axis2=2))[:,None,:]
    return np.ascontiguousarray(np.sqrt((n+1)/n)*helm(n+1) @ q)


def compute(lib: ct.CDLL, x: A, p: I, f: A) -> tuple[A,A,I]:
    a = np.empty((len(f),len(p),len(T)+2*(x.shape[1]+1)))
    checks = np.empty((len(p),2))
    edges = np.empty((len(p),len(T)), np.int32)
    rc = lib.fan(len(x),x,len(f),f,len(p),p,a,checks,edges)
    if rc:
        raise ValueError(f'fan status {rc}')
    return a, checks, edges


def weight(x: A, centre: float) -> A:
    return np.exp(np.clip(20*(x.sum(axis=1)-centre)+40*(x.min(axis=1)-.45)-1,
                          np.log(.05),np.log(20)))


def bracket(h: A, g: A, r: float, eps: float) -> tuple[A,A]:
    return np.maximum(1-eps-r,h), np.minimum(r,1+eps-g)


def interval(b: A, wl: A, wh: A, k: int) -> tuple[float,float]:
    idx = b.astype(np.int32)
    l = np.bincount(idx,weights=wl,minlength=k+1)
    h = np.bincount(idx,weights=wh,minlength=k+1)
    levels = np.arange(k+1)
    lo, hi = [], []
    for cut in range(1,k+1):
        m = np.where(levels < cut,h,l)
        lo.append(float(m@levels/m.sum()))
        m = np.where(levels < cut,l,h)
        hi.append(float(m@levels/m.sum()))
    return min(lo), max(hi)


def stats(a: A, r: float, edges: I) -> list[R]:
    k = (a.shape[1]-len(T))//2
    h, g = a[:,len(T):len(T)+k], a[:,len(T)+k:]
    rawlo, rawhi = bracket(h,g,r,0)
    inversion = float(max(0,(rawlo-rawhi).max()))
    # Roundoff only; large inconsistency is rejected by the caller.
    lo, hi = np.minimum(rawlo,rawhi), np.maximum(rawlo,rawhi)
    mid = (lo+hi)/2
    w, wlit = weight(mid,k/2), weight(mid,2.5)
    wl, wh = weight(lo,k/2), weight(hi,k/2)
    el, eh = bracket(h,g,r,EPS)
    wel, weh = weight(el,k/2), weight(eh,k/2)
    assert np.all(el<=eh)
    rows: list[R] = []
    for j,t in enumerate(T):
        b = a[:,j]
        mu = float(b@w/w.sum())
        se = float(np.linalg.norm(w*(b-mu))/w.sum())
        ess = float(w.sum()**2/(w@w))
        left, right = interval(b,wl,wh,k)
        eleft, eright = interval(b,wel,weh,k)
        s = (b-1)*np.where(b<1,weh,wel)
        score, sse = float(s.mean()), float(s.std(ddof=1)/np.sqrt(len(s)))
        rows.append(dict(threshold=t, mean=mu, se=se, plain=float(b.mean()), ess=ess,
            lower=left, upper=right, eps_lower=eleft, eps_upper=eright,
            eps_score=score, eps_score_se=sse, literal=float(b@wlit/wlit.sum()),
            counts=','.join(str(z) for z in np.bincount(b.astype(np.int32),minlength=k+1)),
            pairs=int(edges[j]), inversion=inversion, width_defect_max=float((1-h-g).max()),
            support_span_mean=float((hi-lo).mean()), support_span_max=float((hi-lo).max()),
            w_clip_lo=float((w<=.05000000000001).mean()), w_clip_hi=float((w>=19.99999999999).mean())))
    return rows


def qa(n: int, lib: ct.CDLL) -> None:
    c = next(c for c, category in cases().values() if category == 'hard' and c.n == n and c.name == 'far')
    x, _, _ = base(c, lib, 1024)
    f = normals(n, 12, 144)
    p = np.array([300,len(x)],np.int32)
    raw, _, counts = compute(lib,x,p,f)
    assert np.max(np.abs(f@f.transpose(0,2,1) -
                         (np.eye(n+1)*(1+1/n)-1/n))) < 4e-15
    for j,q in enumerate(p):
        z = x[:q]
        ups = np.triu(np.sum((z[:,None]-z[None,:])**2,axis=2),k=1)
        for k,t in enumerate(T):
            u,v = np.where(ups>=t*t)
            assert len(u)==counts[j,k]
            for i,a in enumerate(f):
                d = z@a.T
                label = d.argmax(axis=1)
                exp = len(np.unique(label[u[label[u]==label[v]]]))
                assert raw[i,j,k]==exp
                np.testing.assert_allclose(raw[i,j,4:4+n+1],d.max(axis=0),atol=1e-14)
                np.testing.assert_allclose(raw[i,j,4+n+1:],-d.min(axis=0),atol=1e-14)
    b = np.array([0.,1.,2.,3.])
    wl = np.array([.5,1.3,1.1,.7])
    wh = wl+[2.1,1.1,1.7,.1]
    all_w = np.array([np.where([(m>>j)&1 for j in range(4)],wl,wh) for m in range(16)])
    means = all_w@b/all_w.sum(axis=1)
    np.testing.assert_allclose(interval(b,wl,wh,4),[means.min(),means.max()],atol=1e-14)
    print(f'QA n={n}: brute endpoints/supports and enumerated interval agree.', flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('out', help='TSV basename in helper folder')
    ap.add_argument('--frames',type=int,default=4096)
    ap.add_argument('--levels',type=int,nargs='+',default=[512,2048,8192])
    ap.add_argument('--seed',type=int,default=202612311)
    ap.add_argument('--keys',nargs='+')
    ap.add_argument('--qa',action='store_true')
    ap.add_argument('--pairs',type=int,nargs='+')
    ap.add_argument('--direction-seed',type=int,default=14230254)
    ns = ap.parse_args()
    assert ns.frames > 1 and sorted(set(ns.levels)) == ns.levels
    assert Path(ns.out).name==ns.out
    assert not ns.pairs or min(ns.pairs)>0 and sorted(set(ns.pairs))==ns.pairs
    group = cases()
    archive = json.loads(gzip.decompress((SRC/'bounds.json.gz').read_bytes()))
    digests = {Case(n,Fraction(r),m,name,mode,seed).key+'-'+str(tab[-1][0]): digest
               for (n,r,m,name,mode,seed,_),_,_,_,tab,digest,_ in archive}
    libs = {n:native(n) for n in (5,6)}
    if ns.qa:
        for n in libs:
            qa(n,libs[n])
    grids = {n:normals(n,ns.frames,ns.seed) for n in libs}
    with (ROOT/ns.out).open('w',newline='') as fp:
        wr = None
        for key in ns.keys or [k for k,(_,cat) in group.items() if cat not in ('jung','stress')]:
            c, category = group[key]
            lib = libs[c.n]
            x, digest, variant = base(c,lib,ns.levels[-1])
            extra = len(x)-ns.levels[-1]
            specs = [(v+extra,v,0,0,0.) for v in ns.levels]
            if ns.pairs:
                x, sub = extend(lib,x,c,ns.pairs,ns.direction_seed)
                specs.extend((z,ns.levels[-1],tries,success,resid) for z,tries,success,resid in sub)
            p = np.array([z for z,*_ in specs],np.int32)
            expected = digests.get(key+'-'+str(ns.levels[-1]))
            match = 'n/a' if expected is None else ('yes' if digest==expected else 'no')
            raw, checks, counts = compute(lib,x,p,grids[c.n])
            for i,(z,base_n,tries,success,resid) in enumerate(specs):
                diam2, maxnorm2 = checks[i]
                if diam2>1+2e-8 or maxnorm2>float(c.r)+2e-8:
                    raise ValueError(f'{key}: nonadmissible residuals {diam2-1:+.6g}, {maxnorm2-float(c.r):+.6g}')
                for row in stats(raw[:,i],float(c.r)**.5,counts[i]):
                    if float(row['inversion'])>2e-8:
                        raise ValueError(f'{key}: empty support bracket')
                    record = dict(key=key,n=c.n,category=category,name=c.name,m=c.m,r=str(c.r),h=str(c.h),
                        mode=c.mode,cloudseed=c.seed,frameseed=ns.seed+c.n,frames=ns.frames,
                        N=z,base_N=base_n,variant=variant,archive_match=match,
                        pair_attempts=tries,pair_successes=success,pair_max_resid=resid,
                        pair_direction_seed=ns.direction_seed+c.n if tries else 0,
                        diam2_minus_1=float(diam2-1),maxnorm2_minus_r=float(maxnorm2-float(c.r)),**row)
                    if wr is None:
                        wr=csv.DictWriter(fp,fieldnames=list(record),delimiter='\t')
                        wr.writeheader()
                    wr.writerow({k:f'{v:.10g}' if isinstance(v,float) else v for k,v in record.items()})
            fp.flush()
            s=stats(raw[:,-1],float(c.r)**.5,counts[-1])[2]
            print(key,match,*(f'{float(s[k]):.5f}' for k in ('mean','se','lower','upper')),flush=True)


if __name__ == '__main__':
    main()
