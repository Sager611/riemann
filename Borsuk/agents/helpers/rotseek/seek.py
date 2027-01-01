"""m=20 fixed-prefix screen, paired proxy and fixed-completion enclosure."""
from __future__ import annotations
from ctypes import CDLL, c_double, c_int, c_int64
from dataclasses import dataclass
from itertools import combinations, permutations
from pathlib import Path
from time import monotonic
import argparse
import numpy as np
from numpy.typing import NDArray
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

A = NDArray[np.float64]
ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
P = np.linalg.qr(np.eye(5)[:, :4] - .2)[0] / np.sqrt(.8)
I, J = map(np.array, zip(*combinations(range(5), 2)))
LIB = CDLL(str(WORK / "local.so"))
PTR = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
LIB.complete.argtypes = (c_int, PTR, c_int, PTR, c_double, PTR)
LIB.steered.argtypes = (*LIB.complete.argtypes, PTR, c_double)
LIB.dense.argtypes = LIB.complete.argtypes
IPTR = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
# Also used by standalone prefix verification.
LIB.exactdiam.argtypes = (c_int, IPTR, c_int64)
LIB.joint.argtypes = (c_int, PTR, c_int, PTR, c_int, c_double, c_int, c_int, PTR)
LIB.robust.argtypes = (c_int, PTR, c_int, PTR, PTR, c_double, c_int, c_int, PTR)
LIB.lenses.argtypes = (c_int, PTR, c_int, PTR, c_double, PTR, PTR)
LIB.sparse_lenses.argtypes = LIB.lenses.argtypes
LIB.lenscount.argtypes = (c_int, PTR, c_int, PTR, PTR, PTR, PTR, c_double, c_int, c_int, c_int, PTR, PTR)

def unit(x: A) -> A:
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def frames(n: int, seed: int) -> A:
    a = np.random.default_rng(seed).normal(size=(n, 4, 4))
    q, r = np.linalg.qr(a)
    q *= np.sign(np.diagonal(r, axis1=-2, axis2=-1))[:, None, :]
    return np.ascontiguousarray(P @ q)


def dirs(p: A) -> A:
    return np.ascontiguousarray(np.concatenate((p, (p[:, I]-p[:, J])/np.sqrt(2.5),
                                                 (p[:, I]+p[:, J])/np.sqrt(1.5)), axis=1))


def weight(h: A) -> A:
    return np.exp(np.clip(20*(h.sum(axis=-1)-2.5)+40*(h.min(axis=-1)-.45)-1,
                          np.log(.05), np.log(20)))


def prefixes(r: float, noise: float, age: int, k: int, rng: np.random.Generator) -> A:
    # Slack variables on squared contact edges. Find the rank-3 Gram boundary
    # by relaxing edge 2-3, or fall back to the single short-edge row.
    for attempt in range(10):
        s = min(r-.33333334, .028) * noise if attempt < 9 else 0
        e = np.triu(rng.uniform(0., s, (4, 4)), 1)
        e[2, 3] = 0
        g = .5*np.eye(4) + (r-.5) + e+e.T
        # The Schur complement criterion determines the 2-3 entry exactly.
        b = g[2:, :2] @ np.linalg.inv(g[:2, :2]) @ g[:2, 2:]
        a, c = np.diag(g[2:, 2:]-b)
        g[2, 3] = g[3, 2] = b[0, 1] - np.sqrt(a*c)
        vals, vecs = np.linalg.eigh(g)
        alpha = vecs[:, 0]
        if (g.min() >= r-.5-2e-12 and g[2, 3] < r and abs(vals[0]) < 2e-12
                and (alpha*alpha[0] > 1e-10).all()):
            x = np.pad(vecs[:, 1:]*np.sqrt(vals[1:]), ((0, 0), (0, 1)))
            return split(x, r, age, k, rng)
    raise ValueError(f"contact rejection {r} {noise} {k}")


def split(x: A, r: float, j: int, k: int, rng: np.random.Generator) -> A:
    if k==4:
        return x
    # Duplicate one contact out of the three-flat, with opposite tilts.
    # Their equal-weight average is on the original contact ray.
    j %= 4
    s = rng.uniform(.015,.30)
    x[j] *= np.sqrt(1-s*s)
    x[j,3] = s*np.sqrt(r)
    y = reflected(x[j])
    return np.vstack((x,y))


def dual(r: float, j: int, k: int, rng: np.random.Generator) -> A:
    # Two opposed chords of unequal lengths, with skew controlled by cross-edge slack.
    margin = rng.uniform(0.,min(.025,.85*(.75-2*r)))
    hk = .5-r-margin
    hmin = np.sqrt(r-.25)
    h = rng.uniform(hmin,min(np.sqrt(r)-1e-4,hk/hmin))
    z = hk/h
    a,b = np.sqrt(r-h*h),np.sqrt(r-z*z)
    u = min(.64,margin/(a*b))*rng.uniform(.5,1.)
    ct = np.array([[a,0,h,0],[-a,0,h,0],
                   [b*u,b*np.sqrt(1-u*u),-z,0],[-b*u,-b*np.sqrt(1-u*u),-z,0]])
    return split(ct,r,j,k,rng)


@dataclass(frozen=True)
class Case:
    key: str
    x: A
    normals: A
    r: float
    k: int
    base_len: int
    mix: float = 0.
    rounded: bool = False


def complete(x: A, d: A, r: float, steer: A | None = None, fraction: float = 0.,
             drop: bool = False, fast: bool = False) -> tuple[A, A]:
    buf = np.empty((len(x)+2*len(d), 4))
    buf[:len(x)] = x
    d = np.ascontiguousarray(d)
    if steer is not None:
        steer = np.ascontiguousarray(steer)
    err = np.empty(len(d))
    n, dst, skipped = len(x), 0, []
    for _ in range(15):
        if dst >= len(d):
            break
        fn = (LIB.dense if fast else LIB.complete) if steer is None else LIB.steered
        extra = () if steer is None else (steer[dst:], fraction)
        code = fn(n, buf, len(d)-dst, d[dst:], r, err[dst:], *extra)
        if code >= 0:
            n += 2*(len(d)-dst)
            break
        if not drop:
            raise ValueError(f"query pair rejection: {dst-code-1} {err[dst-code-1]}")
        dst -= code
        n -= 2*(code+1)
        skipped.append(dst-1)
    else:
        raise ValueError("too many pair rejections")
    dd = np.delete(d, skipped, axis=0)
    assert n == len(x)+2*len(dd)
    return buf[:n], dd


def field(d: A, rng: np.random.Generator, mode: int, x: A) -> A:
    if mode == 0:
        a = rng.normal(size=(4, 4))
        h = d @ (a-a.T)
        return h*np.tanh(3*(d @ unit(rng.normal(size=4))))[:, None]
    if mode == 1:
        a = unit(rng.normal(size=(4, 4)))
        return (d@a.T)**4 @ a
    if mode == 2:
        a = unit(x)
        h = d@a.T
        return np.exp(-6*h*h) @ a
    return np.broadcast_to(unit(rng.normal(size=4)), d.shape)


def shell(ct: A, rng: np.random.Generator, r: float, n: int, mode: int) -> A:
    if n <= len(ct):
        return ct
    # Greedy lock a diameter-compatible patch at R, not just near R.
    # Proposals include tangent intersections for multiple owners and full polar caps.
    pool = []
    for m in range(1, 4):
        for tup in combinations(ct, m):
            a = np.stack(tup)
            b = np.linalg.lstsq(a, np.full(m, r-.5), rcond=None)[0]
            rad = r-b@b
            _, s, v = np.linalg.svd(a, full_matrices=True)
            rank = int(np.sum(s>1e-10))
            if rad<=1e-10 or len(v[rank:])==0 or np.max(abs(a@b-(r-.5)))>1e-9:
                continue
            z = unit(rng.normal(size=(1024//m, 4-rank))) @ v[rank:]
            pool.append(b+np.sqrt(rad)*z)
    pool.append(np.sqrt(r)*unit(rng.normal(size=(2048, 4))))
    y = np.vstack(pool)
    y = y[(y@ct.T).min(1) >= r-.5-2e-14]
    rng.shuffle(y)
    pole = unit(rng.normal(size=4))
    if mode == 1:
        pole = unit(np.array([0.,0.,0.,1.])+rng.normal(size=4)*rng.uniform(.02,.5))
        y = y[np.argsort(-y@pole)]
    if mode == 2:
        # Seed several interacting polar sectors, including reflection across the contact flat.
        t = unit(np.vstack((pole, 0.6*pole+[0,0,0,1.], 0.6*pole-[0,0,0,1.],
                           rng.normal(size=(2,4)))))
        rankscore = (y@t.T).max(1) - rng.uniform(.0,.3)*abs(y[:, 3])
        y = y[np.argsort(-rankscore)]
    if mode == 3:
        # Prefer multi-contact diameter owners, breaking ties by an oblique direction.
        s = np.sort(y@ct.T, axis=1)
        rankscore = s[:, 1]+rng.uniform(.02,.3)*(y@pole)
        y = y[np.argsort(rankscore)]
    if mode == 4:
        y = y[np.argsort(-(y@pole)**2)]
    if mode == 5:
        ax = np.linalg.qr(rng.normal(size=(4,4)))[0]
        v = y@ax
        score = (v[:,0]**2-v[:,1]**2)+rng.uniform(.02,.3)*v[:,2]
        y = y[np.argsort(-score)]
    if mode == 6:
        v = y@unit(rng.normal(size=(4,4))).T
        rr = rng.uniform(.14,.40,4)
        score = np.min(abs(abs(v)-rr),axis=1)-.13*(y@pole)
        y = y[np.argsort(score)]
    x = np.empty((n, 4))
    k = len(ct)
    x[:k] = ct
    for v in y:
        if k>=3*n//4:
            break
        a = x[:k]@v
        if a.min()>=r-.5-2e-14 and a.max()<r-2e-13:
            x[k] = v
            k += 1
    for u in unit(rng.normal(size=(n-k,4))):
        a = x[:k]@u
        b = min(np.sqrt(r), (a+np.sqrt(a*a+1-(x[:k]**2).sum(1))).min())
        x[k] = b*u
        k += 1
    return x


def generate(index: int, seed: int, size: int, extend: int = 0, patch: int = 512,
             fast: bool = False, cache: bool = False) -> Case:
    file = WORK/f"prefix-{index}-{seed}-{size}-{extend}-{patch}-{int(fast)}.npz"
    if cache and file.exists():
        with np.load(file) as s:
            return Case(str(index),s["x"],s["d"],float(s["r"]),int(s["k"]),int(s["n"]),float(s["mix"]))

    family, anchor = divmod(index,10000)
    rng = np.random.default_rng(seed+anchor)
    radii = (.3337, .337, .340, .343, .346, .349, .352, .355, .359, .3655)
    r = radii[anchor % len(radii)]
    j = anchor // len(radii)
    k = (4, 4, 4, 5, 4, 4, 5, 4)[j%8]
    noise = (0., 0., .15, .55, 1.8, 3.8)[(j//5+j)%6]
    mix = 0.
    if 1<=family<=5:
        mix = (.07,.16,.29,.41,.5)[family-1]
    mode = (j+j//6)%5
    if 6<=family<70:
        vrng = np.random.default_rng(seed+index)
        r = float(np.clip(r+vrng.normal(0.,.004),1/3+2e-6,.366))
        if family%3!=0:
            noise = float(max(0.,noise+vrng.normal(0.,.8)))
        if family%4==0:
            k = 5 if k==4 else 4
        if family%5==0:
            mix = float(vrng.uniform(0.,.3))
        if family>=26:
            mode = (family-26)%7
            patch = int(vrng.choice((256,384,512,768,1024)))
        if family>=45:
            rng = vrng
    if family>=70:
        rng = np.random.default_rng(seed+700000+anchor)
        r = float(rng.choice((.337,.342,.346,.349,.351,.353,.355,.357,.361)))+rng.uniform(-.001,.001)
        k = 5 if anchor%5==1 else 4
        mode = 0 if anchor%9!=0 else (3,5,6)[anchor%3]
        noise = float(rng.choice((0.,.1,.4,.7,1.,2.)))
        patch = int(rng.choice((320,448,512,768,1024)))
        mix = float(rng.uniform(0.,.16)) if anchor%11==0 else 0.
        if 71<=family<=76:
            r = float(np.clip(r+(-.003,.003,-.0015,.0015,-.0005,.0005)[family-71],.33335,.366))
        if family in (77,78):
            patch = int(patch*(.60 if family==77 else 1.60))
        if family in (79,80):
            mix = .10 if family==79 else .24
        if family==82:
            mode = 3
    ct = dual(r,j,k,rng) if family>=70 and anchor%3==0 else prefixes(r,noise,j,k,rng)
    base = shell(ct, rng, r, patch, mode)
    d = unit(rng.normal(size=(size, 4)))
    skew = field(d, rng, (j//3+j)%4, ct)
    f = (0., .65, .95, .38, .95, .82)[j%6]
    if family==81:
        f = .95-f
    x, ds = complete(base, d, r, skew, f, drop=True)
    if extend:
        ext = unit(np.random.default_rng(62529281+seed+index).normal(size=(extend, 4)))
        x, add = complete(x, ext, r, drop=True, fast=fast)
        ds = np.vstack((ds, add))
    if cache:
        np.savez(file,x=x,d=ds,r=r,k=k,n=len(base),mix=mix)
    return Case(str(index), x, ds, r, k, len(base), mix)


def det(x: NDArray[np.int64]) -> int:
    from math import prod
    n = len(x)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(int(x[i,p[i]]) for i in range(n)) for p in permutations(range(n)))


def exactseed(c: Case, file: Path) -> Case:
    # Rational noncontacts and exactly radial-normalized rational contact rays.
    S, B = 1<<30, 1<<50
    num = int((c.r-2e-8)*B)
    r = num/B
    x = c.x.copy()
    x[:c.k] *= np.sqrt(r/c.r)
    x[c.k:] *= 1-8e-8
    q = np.rint(S*x).astype(np.int64)
    prove_seed(q,c.k,num)
    np.savez(file,q=q,rnum=num,k=c.k)
    x = q.astype(float)/S
    x[:c.k] *= np.sqrt(r)/np.linalg.norm(x[:c.k],axis=1)[:,None]
    return Case(c.key,x,c.normals,r,c.k,c.base_len,c.mix,True)


def prove_seed(q: NDArray[np.int64], k: int, num: int) -> None:
    S = 1<<30
    assert k in (4,5) and k<=len(q) and 314*2**50<=1000*num<=366*2**50
    assert q.ndim==2 and q.shape[1]==4 and q.dtype==np.int64
    assert (q>=-5*S//8).all() and (q<=5*S//8).all()
    square = (q*q).sum(1)
    target = num<<10
    assert (square[k:]<=target).all()
    assert abs(square[:k]-target).max()<=4*S
    assert (square[:k]>S*S//4).all() and target>S*S//4
    if k==4:
        assert (q[:k,3]==0).all()
    co = [(-1)**i*det(np.delete(q[:k,:k-1],i,axis=0)) for i in range(k)]
    assert min(co)>0 or max(co)<0
    assert LIB.exactdiam(len(q),q,8)==1


def enclosure(c: Case, d: A, power: bool = False, sparse: bool = False) -> tuple[A, A, A, A]:
    flat = d.reshape(-1, 4)
    x = c.x
    lo = np.empty(len(flat))
    hi = np.empty_like(lo)
    cap = np.empty_like(flat)
    s = np.empty_like(lo)
    n = len(c.normals)
    pm = x[c.base_len::2]+x[c.base_len+1::2]
    if c.rounded:
        gd = 1-np.einsum("ij,ij->i",x[c.base_len::2]-x[c.base_len+1::2],c.normals)
        anchor = np.sqrt(np.maximum(0.,gd)+2e-12)
    else:
        anchor = np.zeros(len(pm))
    dt = cKDTree(np.vstack((c.normals,-c.normals)))
    block = min(96, max(6, 2500000//len(x))) if n<12288 else 192
    cc, ee = np.empty_like(cap), np.empty_like(s)
    for i in range(0, len(flat), block):
        v = flat[i:i+block]
        batch = np.arange(len(v))
        if n<12288:
            p = (x @ v.T).T
            j, k = p.argmax(axis=1), p.argmin(axis=1)
            pp, qm = x[j], x[k]
            dd, nn = dt.query(v, k=1, workers=1)
        else:
            dd2, nn2 = dt.query(v,k=96 if sparse else 32,workers=1)
            dd, nn = dd2[:,0], nn2[:,0]
            iset = np.concatenate((c.base_len+2*(nn2 % n), c.base_len+2*(nn2 % n)+1),axis=1)
            near = x[iset]
            if power and sparse:
                cand = np.concatenate((near,np.broadcast_to(x[:c.k],(len(v),c.k,4))),axis=1)
                assert LIB.sparse_lenses(cand.shape[1],cand,len(v),v,c.r,cc[i:i+len(v)],ee[i:i+len(v)])==0
            p = np.einsum("ijk,ik->ij",near,v)
            j,k = p.argmax(axis=1),p.argmin(axis=1)
            pp,qm = near[batch,j],near[batch,k]
        an,bn = p[batch,j],1+p[batch,k]
        lo[i:i+len(v)] = an
        hi[i:i+len(v)] = bn
        qq = qm+v
        mid = (pp+qq)/2
        esq = np.maximum(0.,bn-an-((pp-qq)**2).sum(1)/4)+2e-12
        # Firm non-expansiveness gives another enclosure ball.
        b2 = (dd/2+anchor[nn % n])**2+2e-12
        c2 = (pm[nn % n]+v)/2
        dsq = ((mid-c2)**2).sum(1)
        f = np.clip((esq-b2+dsq)/(2*np.maximum(dsq,1e-20)),0.,1.)
        cap[i:i+len(v)] = mid+f[:,None]*(c2-mid)
        s[i:i+len(v)] = np.maximum(0.,(1-f)*esq+f*b2-f*(1-f)*dsq)+2e-12
    if power:
        if not sparse or n<12288:
            assert LIB.lenses(len(x), x, len(flat), flat, c.r, cc, ee) == 0
        # Intersect the prior cap and the power ball; any convex mixture gives a ball.
        cc += flat/2
        e2 = ee*ee
        dsq = ((cap-cc)**2).sum(1)
        f = np.clip((s-e2+dsq)/(2*np.maximum(dsq,1e-20)),0.,1.)
        cap += f[:, None]*(cc-cap)
        s = np.maximum(0., (1-f)*s+f*e2-f*(1-f)*dsq)+2e-12
    return (cap.reshape(d.shape), np.sqrt(s).reshape(d.shape[:-1]),
            lo.reshape(d.shape[:-1]), hi.reshape(d.shape[:-1]))


def reflected(x: A) -> A:
    t = x.copy()
    t[...,3] *= -1
    return t


def combined(c: Case, d: A, power: bool, sparse: bool) -> tuple[A,A,A,A]:
    x, e, l, u = enclosure(c,d,power,sparse)
    if not c.mix:
        return x,e,l,u
    y, f, a, b = enclosure(c,reflected(d),power,sparse)
    t = c.mix
    return (1-t)*x+t*reflected(y),(1-t)*e+t*f,(1-t)*l+t*a,(1-t)*u+t*b


def draw(c: Case, p: A, n: int, seed: int) -> tuple[A, A]:
    # Pilot uses proposal weights from bracket midpoint; inverse correction is exact.
    score = np.empty((len(p), 5))
    v = p.reshape(-1, 4)
    x = c.x[:4096]
    for i in range(0, len(v), 128):
        b = x @ v[i:i+128].T
        s = (b.max(axis=0)+b.min(axis=0)+1)/2
        if c.mix:
            b = x @ reflected(v[i:i+128]).T
            s = (1-c.mix)*s + c.mix*(b.max(axis=0)+b.min(axis=0)+1)/2
        score.reshape(-1)[i:i+128] = s
    w = weight(score).reshape(n, -1)
    prob = w/w.sum(axis=1, keepdims=True)
    k = (prob.cumsum(1)<np.random.default_rng(seed).random((n, 1))).sum(1)
    j = np.arange(n)
    return p[j*prob.shape[1]+k], 1/(prob[j, k]*prob.shape[1])


def choose_cases(path: str) -> list[int]:
    if "," in path:
        return [int(t) for t in path.split(",")]
    return [int(path)]


def evaluate(c: Case, p: A, depth: int, budget: int, opt: str, sparse: bool = False) -> tuple[A,A,A,A,A,A,A,A,A]:
    d = dirs(p)
    cap, er, lo, hi = combined(c, d, opt in ("robust","slab"), sparse)
    xx = np.empty((len(p), 50, 4))
    if opt == "adapt":
        for i in range(len(p)):
            z, _ = complete(c.x, d[i], c.r)
            if c.mix:
                zz, _ = complete(c.x, reflected(d[i]), c.r)
                xx[i] = (1-c.mix)*z[-50:]+c.mix*reflected(zz[-50:])
            else:
                xx[i] = z[-50:]
    else:
        xx[:, 0::2] = cap
        xx[:, 1::2] = cap-d
    a = np.zeros((len(p), 44))
    LIB.joint(len(p), p, 50, xx, 50, np.sqrt(c.r), depth, budget, a)
    v = (p*xx[:, :10:2]).sum(axis=2)
    if opt == "adapt":
        assert np.min(v-lo[:, :5]) >= -2e-8 and np.max(v-hi[:, :5])<=2e-8
        assert abs(xx[:, 0::2]-xx[:, 1::2]-d).max()<2e-12
        for y in xx:
            assert cdist(y,y,"sqeuclidean").max()<=1+3e-10
    robust_l, robust_h = np.zeros_like(a), np.zeros_like(a)
    unary = np.full((len(p),5,2,4),np.nan)
    if opt in ("robust","slab"):
        e = np.repeat(er,2,axis=1)
        if opt == "robust":
            LIB.robust(len(p), p, 50, xx, 1-e, np.sqrt(c.r), depth, budget, robust_l)
            LIB.robust(len(p), p, 50, xx, 1+e, np.sqrt(c.r), depth, 0, robust_h)
            for i in range(len(p)):
                witness_check(robust_l[i], p[i], xx[i], 1-e[i], c.r)
        else:
            s = (cap*d).sum(axis=2)
            band = np.repeat(np.stack((lo-s-2e-10,hi-s+2e-10),axis=2),2,axis=1)
            LIB.lenscount(len(p), p, 50, xx, e, d, band, np.sqrt(c.r), depth, budget, 1, robust_l, unary)
            LIB.lenscount(len(p), p, 50, xx, e, d, band, np.sqrt(c.r), depth, 0, 2, robust_h, np.zeros_like(unary))
            for i in range(len(p)):
                witness_check(robust_l[i], p[i], xx[i], 1+e[i], c.r)
                k = int(robust_l[i,2])
                y = robust_l[i,4:4+8*k].reshape(-1,4)
                use = np.isfinite(unary[i,:,0,0])
                u = unary[i,use]
                assert use.sum()==int(robust_l[i,0])
                assert (np.linalg.norm(u[:,0]-u[:,1],axis=1)>1+1e-10).all()
                assert ((u*u).sum(2)<=c.r+2e-8).all()
                cc = u @ p[i].T
                assert (cc[np.arange(len(cc)),:,np.flatnonzero(use)]>=cc.max(2)-2e-8).all()
                y = np.vstack((y,u.reshape(-1,4)))
                n = np.repeat(d[i],2,axis=0)
                z = xx[i][None,:,:]-y[:,None,:]
                dp = (z*n).sum(axis=2)
                total = (z*z).sum(axis=2)
                f = e[i]*dp/np.sqrt(np.maximum(1e-32,total))
                t = np.clip(f,np.maximum(-e[i],band[i,:,0]),np.minimum(e[i],band[i,:,1]))
                b = np.sqrt(np.maximum(0,total-dp*dp))
                sd = total + e[i]**2 + 2*(dp*t+b*np.sqrt(np.maximum(0,e[i]**2-t*t)))
                assert not len(y) or sd.max()<=1+3e-9
    else:
        for i in range(len(p)):
            witness_check(a[i], p[i], xx[i], np.ones(50), c.r)
    return a, v, er, lo, hi, robust_l, robust_h, xx, unary


def witness_check(a: A, g: A, x: A, rad: A, r: float) -> None:
    k = int(a[2])
    if not k:
        return
    y = a[4:4+8*k].reshape(-1,4)
    assert np.max(cdist(y,x)-rad)<=2e-8
    assert np.max(cdist(y,y))<=1+2e-8
    assert abs(np.linalg.norm(y[0::2]-y[1::2],axis=1)-1).max()<=2e-8
    assert ((y*y).sum(1)).max()<=r+2e-8
    seen = int(a[3])
    labels = [i for i in range(5) if (seen>>i)&1]
    # DFS order can run backwards. A label must match both endpoints.
    s = (y@g.T).reshape(k,2,5)
    valid = (s>=s.max(2,keepdims=True)-2e-8).all(axis=1)
    from itertools import permutations
    assert any(all(valid[i,j] for i,j in enumerate(js)) for js in permutations(labels))


def bandstats(v: A, lo: A, hi: A, upper: bool) -> tuple[float,float]:
    a, b = 0., 5.
    for _ in range(40):
        m = (a+b)/2
        w = np.where((v>=m)==upper, hi, lo)
        if w@(v-m)>0:
            a = m
        else:
            b = m
    return stats(v,w)



def stats(v: A, w: A) -> tuple[float, float]:
    val = float(np.average(v, weights=w))
    return val, float(np.linalg.norm((v-val)*w)/w.sum())


def pscanf() -> argparse.Namespace:
    a = argparse.ArgumentParser()
    a.add_argument("tag")
    a.add_argument("--n", type=int, default=128)
    a.add_argument("--blocks", type=int, default=24)
    a.add_argument("--seed", type=int, default=116033701)
    a.add_argument("--body-seed", type=int, default=6102217)
    a.add_argument("--size", type=int, default=384)
    a.add_argument("--extend", type=int, default=0)
    a.add_argument("--patch", type=int, default=512)
    a.add_argument("--start", type=int, default=0)
    a.add_argument("--stop", type=int, default=10)
    a.add_argument("--keys", type=choose_cases)
    a.add_argument("--opt", choices=["adapt", "fixed", "robust", "slab"], default="adapt")
    a.add_argument("--save", action="store_true")
    a.add_argument("--fast", action="store_true")
    a.add_argument("--cache", action="store_true")
    a.add_argument("--exact-seed", action="store_true")
    a.add_argument("--sparse", action="store_true")
    a.add_argument("--refine", action="store_true")
    a.add_argument("--verify-seed", type=Path)
    a.add_argument("--audit-sample", type=Path)
    a.add_argument("--depth", type=int, default=100)
    a.add_argument("--budget", type=int, default=20)
    return a.parse_args()


def run(args: argparse.Namespace) -> None:
    t = monotonic()
    if args.verify_seed:
        with np.load(args.verify_seed) as p:
            k,r = int(p["k"]),int(p["rnum"])
            prove_seed(p["q"],k,r)
            print(f"certified prefix: {len(p['q'])} points, {k} contacts, R²={r}/2^50")
        return
    if args.audit_sample:
        with np.load(args.audit_sample) as p:
            lo,hi,iv = p["lo"][:,:5],p["hi"][:,:5],p["iv"]
            a,b = p["rl"],p["rh"]
            wl,wh = weight(lo)*iv,weight(hi)*iv
            print(f"inversions: weight {int((wl>wh).sum())} (max {max(0.,float((wl-wh).max())):.3g}), "
                  f"J/U {int((a[:,2]>a[:,0]).sum())}, lower/upper {int((a[:,0]>b[:,1]).sum())}, "
                  f"J/upper {int((a[:,2]>b[:,1]).sum())}")
            assert np.all(wl<=wh) and np.all(np.maximum(a[:,0],a[:,2])<=b[:,1])
            unary = np.isfinite(p["u"][:,:,0,0])
            assert (unary.sum(1)==a[:,0]).all()
            joint = (a[:,3].astype(np.uint32)[:,None]>>np.arange(5))&1
            u = (unary|joint).sum(1).astype(float)
            assert (u<=b[:,1]).all() and (joint.sum(1)==a[:,2]).all()
            print(f"N={len(iv)} U witnessed={int(u.sum())}, unknown={int((b[:,1]-u).sum())}, "
                  f"excluded={int((5-b[:,1]).sum())}, J witnessed={int(a[:,2].sum())}")
            print(f"union U lower, J lower, U upper: {bandstats(u,wl,wh,False)}, "
                  f"{bandstats(a[:,2],wl,wh,False)}, {bandstats(b[:,1],wl,wh,True)}")
        return
    p = frames(args.n*args.blocks, args.seed)
    with (ROOT/f"{args.tag}.tsv").open("w") as f:
        print("key\tr\tk\tN\tESS\tL\tLse\tJlow\tJse\tH\tHse\tunknown\tgap\tEerr\ttime"
              "\tRcL\tRcLse\tRcJ\tRcJse\tRcH\tRcHse",file=f)
        for j in args.keys if args.keys is not None else range(args.start, args.stop):
            try:
                c = generate(j, args.body_seed, args.size, args.extend, args.patch, args.fast, args.cache)
                if args.exact_seed:
                    c = exactseed(c,WORK/f"integer-{args.tag}-{c.key}.npz")
                assert abs((c.x[:c.k]**2).sum(1)-c.r).max()<1e-10
                alpha = np.linalg.lstsq(np.vstack((c.x[:c.k].T,np.ones(c.k))),[0.,0.,0.,0.,1.],rcond=None)[0]
                assert alpha.min()>0 and np.linalg.norm(alpha@c.x[:c.k])<1e-10
                if args.extend:
                    print(f"{j} prefix {len(c.x)} {'exact' if c.rounded else 'numeric'} in {monotonic()-t:.1f}s",flush=True)
                q, iv = draw(c, p, args.n, args.seed+1)
                e = evaluate(c, q, args.depth, args.budget, args.opt, args.sparse)
                a, h, er, lo, hi, rl, rh, xx, unary = e
                if args.refine:
                    assert args.sparse and args.opt=="slab"
                    pick = (rh[:,1]>rl[:,0]) | (rl[:,2]<rl[:,0])
                    print(f"{j} refine {int(pick.sum())}/{len(q)}",flush=True)
                    if pick.any():
                        refined = evaluate(c,q[pick],args.depth,args.budget,args.opt,False)
                        for x,y in zip(e,refined,strict=True):
                            x[pick] = y
            except ValueError as e:
                print(j, e, flush=True)
                continue
            w = weight(h)*iv
            row = [str(j),str(c.r),str(c.k),str(args.n),f"{w.sum()**2/(w@w):.1f}"]
            for i in (0, 2, 1):
                row.extend(f"{v:.6f}" for v in stats(a[:, i], w))
            row.extend(f"{v:.6f}" for v in (np.average(a[:, 1]-a[:, 0],weights=w),
                     np.average((hi-lo).mean(1),weights=w), np.average(er.mean(1),weights=w),monotonic()-t))
            out = row.copy()
            if args.opt in ("robust","slab"):
                wl, wh = weight(lo[:,:5])*iv, weight(hi[:,:5])*iv
                for v, up in ((rl[:,0],False),(rl[:,2],False),(rh[:,1],True)):
                    out.extend(f"{b:.6f}" for b in bandstats(v,wl,wh,up))
            print("\t".join(out),file=f,flush=True)
            print(" ".join(row[0:3]+row[5:11]+row[-1:]+out[15:]),flush=True)
            if args.save:
                np.savez_compressed(WORK/f"{args.tag}-{j}.npz",a=a,h=h,er=er,lo=lo,hi=hi,w=w,p=q,iv=iv,rl=rl,rh=rh,x=xx,u=unary)


if __name__ == "__main__":
    run(pscanf())
