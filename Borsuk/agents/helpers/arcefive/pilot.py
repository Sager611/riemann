"""Four fixed-frame E5 pilots. Outputs are numerical until checked by check.py."""
from itertools import permutations
from math import cos, sin, pi, sqrt
from pathlib import Path
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

A = NDArray[np.float64]
HOME = Path(__file__).resolve().parent
AGENTS = HOME.parents[1]
AXES = np.loadtxt(AGENTS / "borsukarc4/family.tsv")[0].reshape(5, 4)
T = .9999
CYCLES = [np.array([p for p in permutations(range(5), k) if p[0] == min(p)])
          for k in range(2, 6)]

def rot(t: float) -> A:
    a = np.eye(4)
    a[2:, 2:] = [[cos(t), sin(t)], [-sin(t), cos(t)]]
    return a

def offsets(w: A) -> tuple[float, A]:
    """Maximise the strict winning-score margin, independently at each angle."""
    m = min(float(w[c, np.roll(c, -1, axis=1)].sum(axis=1).min())/c.shape[1]
            for c in CYCLES)
    d = w-m
    np.fill_diagonal(d, 0.)
    b = np.zeros(5)
    for _ in range(4):
        b = np.minimum(b, np.min(b[:, None]+d, axis=0))
    return m, b-b[-1]

class Model:
    def __init__(self, code: int, n: int) -> None:
        self.code, self.n, self.count = code, n, 10*n
        self.r = 1/3 if code == 333 else .322
        g = sqrt(self.r)
        c = -.5 if code == 333 else 1-1/(2*self.r)
        h = g*sqrt(1-c*c)
        self.p = np.array([[g,0,0,0],[c*g,h,0,0],[c*g,-h,0,0]])
        self.angles = np.arange(n)*2*pi/n
        self.axes = np.array([AXES@rot(t) for t in self.angles])
        self.a, self.b = np.triu_indices(10*n, 1)
        self.dim = 44*n
        self.w = np.zeros((40*n, self.dim))
        row = 0
        for phase in range(n):
            for i in range(5):
                for hidx in range(2):
                    s = 40*phase+8*i+4*hidx
                    for j in range(5):
                        if i == j:
                            continue
                        self.w[row, s:s+4] = self.axes[phase,i]-self.axes[phase,j]
                        if i < 4:
                            self.w[row, 40*n+4*phase+i] = 1
                        if j < 4:
                            self.w[row, 40*n+4*phase+j] = -1
                        row += 1
        self.anchor = .25*np.repeat(self.axes-self.axes.mean(axis=1, keepdims=True),2,axis=1)
        self.anchor_z = self.with_offsets(self.anchor)

    def xy(self, z: A) -> A:
        return z[:4*self.count].reshape(self.count, 4)

    def at(self, x: A, j: int) -> tuple[float, A]:
        v = x.reshape(5,2,4)@self.axes[j].T
        w = (np.diagonal(v,axis1=0,axis2=2).T[:,:,None]-v).min(axis=1)
        return offsets(w)

    def with_offsets(self, x: A) -> A:
        x = x.reshape(self.n,10,4)
        return np.r_[x.ravel(), np.concatenate([self.at(v,j)[1][:4] for j,v in enumerate(x)])]

    def values(self, z: A) -> tuple[A,A,A,A,A,A,A,A]:
        x = self.xy(z)
        v = x[:,None]-self.p
        d = x[self.a]-x[self.b]
        h = x[::2]-x[1::2]
        return (np.einsum("ij,ij->i",x,x),v,np.einsum("ijk,ijk->ij",v,v),
                d,np.einsum("ij,ij->i",d,d),h,np.einsum("ij,ij->i",h,h),self.w@z)

    def penalty(self, z: A, target: float, steps: int, hinge: bool) -> tuple[float,A]:
        def loss(u: A) -> tuple[float,A]:
            norms,v,contacts,d,far,h,short,score = self.values(u)
            r = np.maximum(0,norms-self.r+2e-6)
            c = np.maximum(0,contacts-1+2e-6)
            f = np.maximum(0,far-1+2e-6)
            s = np.minimum(0,score-2e-6)
            l = short-target
            if hinge:
                l = np.minimum(0,l)
            energy = r@r+np.sum(c*c)+f@f+4*(s@s)+l@l
            g = r[:,None]*self.xy(u)+np.einsum("ij,ijk->ik",c,v)
            mask = f > 0
            k = f[mask,None]*d[mask]
            a,b = self.a[mask],self.b[mask]
            if len(a):
                for i in range(4):
                    g[:,i] += np.bincount(a,k[:,i],self.count)-np.bincount(b,k[:,i],self.count)
            g[::2] += l[:,None]*h
            g[1::2] -= l[:,None]*h
            j = 2*(self.w.T@s)
            j[:4*self.count] += g.ravel()
            return float(energy)/4,j
        res = minimize(loss,z,jac=True,method="L-BFGS-B",
                       options={"maxiter":steps,"ftol":2e-16,"gtol":3e-9,"maxcor":16})
        return float(res.fun),res.x

    def feasible(self, z: A, gap: float=2e-9) -> A:
        z = self.with_offsets(self.xy(z))
        s, a = self.w@z, self.w@self.anchor_z
        bad = s < 2*gap
        if bad.any():
            blend = float(np.max((2*gap-s[bad])/(a[bad]-s[bad])))+1e-12
            z = (1-blend)*z+blend*self.anchor_z
        u,v,w,d,f,h,l,s = self.values(z)
        cap = min(1.,sqrt((self.r-gap)/u.max()),sqrt((1-gap)/f.max()))
        xp = self.xy(z)@self.p.T
        denom = np.sqrt(xp*xp+u[:,None]*(1-self.r-gap))-xp
        root = (1-self.r-gap)/max(1e-100,float(denom.max()))
        return z*min(cap,root)

    def describe(self, z: A) -> A:
        u,v,w,d,f,h,l,s = self.values(z)
        return np.array([sqrt(l.min()),self.r-u.max(),1-w.max(),1-f.max(),s.min()])

    def polish(self, z: A, rounds: int=3, padding: float=2e-7) -> A:
        """Max-min SLSQP with violated global distances added back each round."""
        best = z
        z = np.r_[z, self.describe(z)[0]**2]
        n, D = self.count, self.dim
        sel = self.values(z[:-1])[4] > .96
        count = np.arange(n)
        ki = 4*count[:,None]+np.arange(4)
        for _ in range(rounds):
            a,b = self.a[sel], self.b[sel]
            L = 4*n+len(a)+len(self.w)
            def cv(u: A) -> A:
                norms,v,con,d,far,h,short,s = self.values(u[:-1])
                return np.r_[self.r-norms,1-con.ravel(),1-far[sel],s,short-u[-1]]-padding
            def cj(u: A) -> A:
                x = self.xy(u)
                v = x[:,None]-self.p
                d,h = x[a]-x[b], x[::2]-x[1::2]
                j = np.zeros((L+n//2,D+1))
                j[count[:,None],ki] = -2*x
                j[n+np.arange(3*n)[:,None],ki.repeat(3,axis=0)] = -2*v.reshape(-1,4)
                ii = 4*n+np.arange(len(a))[:,None]
                j[ii,ki[a]] = -2*d
                j[ii,ki[b]] = 2*d
                j[4*n+len(a):L,:D] = self.w
                ii = L+np.arange(n//2)[:,None]
                j[ii,ki[::2]] = 2*h
                j[ii,ki[1::2]] = -2*h
                j[L:,-1] = -1
                return j
            jac = np.zeros(D+1)
            jac[-1] = -1
            res = minimize(lambda u: (-u[-1],jac),z,jac=True,method="SLSQP",
                           constraints=[{"type":"ineq","fun":cv,"jac":cj}],
                           options={"maxiter":105,"ftol":2e-11})
            z = res.x
            repaired = self.feasible(z[:-1])
            desc = self.describe(repaired)
            print(f" polish status={res.status} it={res.nit} raw={sqrt(max(0,z[-1])):.10f}"
                  f" feasible={desc[0]:.10f}", flush=True)
            if desc[0] > self.describe(best)[0]:
                best = repaired
            far = self.values(z[:-1])[4]
            add = (far > 1-padding) & ~sel
            if not add.any():
                break
            sel |= add
        return best

def warm(code: int) -> list[tuple[A,A]]:
    ref = AGENTS / "borsukdirect4"
    out = []
    for line in (ref/"multi.tsv").read_text().splitlines():
        c,n,*p = map(int,line.split())
        if c==code:
            out.append((np.arange(n)*2*pi/n,np.array(p).reshape(n,10,4)/1e10))
    for line in (ref/"blocks.tsv").read_text().splitlines():
        c,t,g,f,*p = map(int,line.split())
        if c==code and g==f==1 and t>=0:
            out.append((np.array([0.,t*pi/180]),np.array(p).reshape(2,10,4)/1e10))
    return out

def transfer(src: A, ts: A, dst: A, fraction: float) -> A:
    ds = (dst[:,None]-ts+pi)%(2*pi)-pi
    k = np.abs(ds).argmin(axis=1)
    return np.array([src[ix]@rot(fraction*ds[j,ix]) for j,ix in enumerate(k)])

def initial(m: Model, k: int, previous: list[tuple[A,A]]) -> A:
    rng = np.random.default_rng(4517+101*k)
    pool = warm(m.code)
    if k < 8:
        if k >= 6 and previous:
            src, his = previous[-1 if k==6 else 0]
        else:
            src, his = pool[k%len(pool)]
        x = transfer(his,src,m.angles,[0.,.45,.8,1.][k%4])
        if k >= 2:
            x += rng.normal(0,.015 if k<6 else .007,x.shape)
    else:
        d = rng.normal(size=(1 if k<16 else m.n,5,4))
        d /= np.linalg.norm(d,axis=2,keepdims=True)
        s = .44*np.stack([d,-d],axis=2).reshape(-1,10,4)
        if k<16:
            if k%2:
                x = np.array([s[0]@rot(t) for t in m.angles])
            else:
                x = np.repeat(s,m.n,axis=0)
            x += rng.normal(0,.05,x.shape)
        else:
            x = s
        if k%3==0:
            x += m.anchor*2
    return m.with_offsets(x)

def print_adjacent(m: Model, z: A) -> None:
    print(" adjacent (score margin; columns previous,next):", flush=True)
    for i,x in enumerate(m.xy(z).reshape(m.n,10,4)):
        print(f"   {i}: " + " ".join(f"{m.at(x,(i+j)%m.n)[0]:+.9f}" for j in (-1,1)),
              flush=True)

def save(m: Model, z: A, tag: str="best") -> None:
    np.savetxt(HOME/f"{tag}-{m.code}-{m.n}.tsv",
               np.rint(1e10*m.xy(z)).astype(np.int64),fmt="%d",delimiter="\t")

def main() -> None:
    previous: list[tuple[A,A]] = []
    for code,n in [(333,5),(333,6),(322,5),(322,6)]:
        m = Model(code,n)
        fits: list[tuple[float,float,A,A]] = []
        bestlen = -1.
        def keep_adjacent(z: A, tag: str) -> None:
            if m.describe(z)[0] <= T:
                return
            if any(m.at(x,(i+j)%n)[0] >= 0
                   for i,x in enumerate(m.xy(z).reshape(n,10,4)) for j in (-1,1)):
                save(m,z,tag)
        for k in range(24):
            z = initial(m,k,previous)
            if k in (3,7,11,15,19,23):
                _,z = m.penalty(z,.982,450,True)
            f,z = m.penalty(z,.99994,1000,k%3!=0)
            v = m.feasible(z)
            d = m.describe(v)
            fits.append((f,float(d[0]),z,v))
            keep_adjacent(v,f"adj{k:02d}")
            if d[0] > bestlen:
                bestlen = float(d[0])
                save(m,v)
            print(f"{code} {n} start {k:02d} loss={f:.6g} fit={m.describe(z)[0]:.10f}"
                  f" feasible={d[0]:.10f}",flush=True)
        by_loss = sorted(fits,key=lambda x:x[0])
        by_len = sorted(fits,key=lambda x:x[1],reverse=True)
        best = by_len[0][3]
        for idx,cand in enumerate([by_len[0],*([] if by_len[0] is by_loss[0] else [by_loss[0]])]):
            if cand[1]<.985 and cand[0]>2e-5:
                continue
            z = m.polish(cand[3])
            keep_adjacent(z,f"adjp{idx}")
            if m.describe(z)[0] > m.describe(best)[0]:
                best = z
                save(m,z)
        print(f"{code} {n} BEST len/radius/contact/diam/score " +
              " ".join(f"{v:.13g}" for v in m.describe(best)),flush=True)
        print_adjacent(m,best)
        previous.append((m.angles,m.xy(best).reshape(n,10,4)))

if __name__ == "__main__":
    main()
