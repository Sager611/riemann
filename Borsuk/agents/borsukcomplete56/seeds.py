"""Unit-diameter inputs. All contact coordinates have rational squares."""
from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction as Q
from math import asin, cos, isqrt, pi, sin, sqrt
from pathlib import Path
import json
import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent

A = NDArray[np.float64]
I = NDArray[np.int64]
M = 10**7

@dataclass(frozen=True)
class Case:
    n: int
    r: Q
    m: int
    name: str
    mode: int
    seed: int
    h: Q = Q(0)

    @property
    def key(self) -> str:
        return f'{self.n}-{self.m}-{self.name}-{self.r.numerator}_{self.r.denominator}-{self.mode}-{self.seed}'


def helm(m: int) -> A:
    a = np.zeros((m,m-1))
    for j in range(1,m):
        a[:j,j-1]=1
        a[j,j-1]=-j
        a[:,j-1] /= sqrt(j*(j+1))
    return a


def sites(c: Case) -> tuple[A,I]:
    # Centre zero, exact block Helmert coefficients; second return encloses
    # every coordinate to <1 unit on the 1e-8 lattice, rounded toward zero.
    n,m,r,h = c.n,c.m,c.r,c.h
    b = m-int(h>0)
    z = r*(1-h*h)
    assert 0<z<=Q(b-1,2*b) and b>=2 and b<=n+1
    assert h>=0 and (h==0 or 2*r*(1+h)<=1)
    p = np.zeros((m,n))
    w = np.zeros((m,n),dtype=np.int64)
    def put(i: int,j: int,num: int,q: Q) -> None:
        p[i,j] = num*sqrt(q)
        d = q*num**2*(10*M)**2
        w[i,j] = (1 if num>=0 else -1)*isqrt(d.numerator//d.denominator)
    for j in range(1,b):
        for i in range(j+1):
            put(i,j-1,1 if i<j else -j,z*b/((b-1)*j*(j+1)))
    if h:
        for i in range(b):
            put(i,b-1,-1,r*h*h)
        put(b,b-1,1,r)
    if c.name=='far':
        # The original triangle in the first two coordinates; the fourth
        # contact in dimension six is a pole normal to the entire old space.
        p.fill(0);w.fill(0)
        put(0,1,1,Q(1,3))
        for i in (1,2):
            put(i,0,2*i-3,Q(1,4))
            put(i,1,-1,Q(1,12))
        if n==6:
            for i in range(4):
                put(i,5,1 if i<3 else -3,Q(1,24))
    return p,w


def audit(x: I,c: Case) -> None:
    assert x.shape[1]==c.n and np.abs(x).max()<=M
    assert (x*x).sum(1).max()<=int(c.r*M*M)
    if c.mode<0:
        return
    _,w = sites(c)
    for q in w:
        d=10*x-q
        assert (d*d).sum(1).max()<=(10*M-3)**2


def smooth(c: Case,n: int) -> A:
    # Antisymmetric bump on cyclic directions. Fixed fan unchanged at all extrema.
    rng=np.random.default_rng(c.seed)
    u=rng.normal(size=(n,c.n))
    u/=np.linalg.norm(u,axis=1)[:,None]
    f=helm(c.n+1)
    cycle=(f-np.roll(f,1,axis=0))/sqrt(2)
    u[:len(cycle)] = cycle
    u[len(cycle):2*len(cycle)] = -cycle
    x=.5*u
    eps=sqrt(c.r)-.5
    for v in cycle:
        for s in (-1,1):
            z=u@(s*v)
            keep=z>.90
            t=.1/(z[keep]-.90)
            b=np.exp(1-t)
            g=b*t*t/.1
            x[keep]+=s*eps*(b[:,None]*u[keep]+g[:,None]*(s*v-z[keep,None]*u[keep]))
    return x


def hall() -> A:
    # q10deep2 two-sided 249-point mesh.
    p=np.sqrt(1.5)*helm(3)
    v=1/8
    rad=sqrt(47)/8
    r=sqrt(3)/2
    t0,t2=asin(9/(16*rad)),asin(3*sqrt(3)/(8*rad))
    out=[np.r_[a,0.,0.,0.] for a in p]
    for sign in (-1,1):
        out.append(np.r_[-p[0]/2,0.,0.,sign*r])
        for a in p[1:]:
            out.append(np.r_[a/4,0.,0.,sign*(3*sqrt(5)/4-r)])
        def unit(i: int,t: float) -> A:
            return np.array([cos(t)*cos(i*pi/24),cos(t)*sin(i*pi/24),sign*sin(t)])
        u=[unit(i,t0) for i in range(48)]
        edges=[(i,(i+1)%48) for i in range(48)]
        for i in range(0,48,8):
            k=len(u)
            u.extend([unit(i,(t0+t2)/2),unit(i,t2)])
            edges.extend([(i,k),(k,k+1)])
        out.extend(np.r_[v*p[0],rad*z] for z in u)
        for i,j in edges:
            mid=u[i]+u[j];mid/=np.linalg.norm(mid)
            g=u[i]@mid
            out.append(np.r_[-v*p[0],-rad*(sqrt(3+g*g)-g)*mid])
    assert len(out)==249
    return np.array(out)/sqrt(3)


def ring() -> A:
    # 71-site two-latitude ring, with contacts, apex and pins.
    p=np.sqrt(1.5)*helm(3)
    v=[np.r_[a,0.,0.,0.] for a in p]
    v.append(np.array([0.,0.,0.,0.,-1.]))
    v.extend(np.r_[a*sqrt(3)/2,0.,0.,.5] for a in p)
    delta=pi/32
    lo,hi=1279/2048,5/8
    for _ in range(55):
        t=(lo+hi)/2
        if 5-8*t-2*(2-2*t-t*t)*(1-cos(delta))>0:
            lo=t
        else:
            hi=t
    q=sqrt(2-2*t-t*t)
    for i in range(64):
        v.append((-1)**i*np.array([0.,0.,q*cos(i*delta),q*sin(i*delta),t]))
    return np.array(v)/sqrt(3)


def core(c: Case,N: int) -> A:
    if c.mode<0:
        return smooth(c,N)
    p,_=sites(c)
    if c.name=='far':
        z=json.loads((ROOT.parent/'rows58/cert/far090.json').read_text())
        a=np.array([[float(Q(v)) for v in x] for x in z['points']])
        if c.n==6:
            a=np.column_stack((a,np.full(len(a),sqrt(1/24))))
        return np.vstack((p,a))
    if c.name=='join':
        m=c.n+2-c.m
        return np.vstack((p,np.pad(helm(m)/sqrt(2),((0,0),(c.m-1,0)))))
    if c.name=='hall249':
        return hall()
    if c.name=='ring71':
        return ring()
    if c.name in ('reserve25','fibres38','lists18','protected110','mixed146','orbit86'):
        return np.array(json.loads((ROOT/'cores.json').read_text())[c.name],dtype=float)
    return p


def grid() -> Iterator[Case]:
    rows={5:('.295','.32','1/3','.355','.375','.39','.4','.4065'),
          6:('.286','.31','1/3','.355','.375','.39','.4','.41','5/12','.4278')}
    for n,vals in rows.items():
        for i,key in enumerate(vals):
            r=Q(key)
            for m in range(3,n+2):
                if r>Q(m-1,2*m):
                    continue
                seed=1031*n+101*i+7*m
                yield Case(n,r,m,'regular',0,seed)
                # The smallest admissible height on the .001 grid, or regular at Jung.
                h=next((Q(j,1000) for j in range(10,501)
                        if r*(1-Q(j,1000)**2)<=Q(m-2,2*(m-1))
                        and Q(j,1000)<=Q(1,m-1)),Q(1,m-1))
                yield Case(n,r,m,'thin',3,seed+1,h)


def controls() -> Iterator[Case]:
    for n in (5,6):
        for key,z in [('ball',5000),('smooth1',5005),('smooth2',5010)]:
            for seed in (917,2171,6811):
                yield Case(n,Q(z,10000)**2,0,key,-1,seed)


def hard() -> Iterator[Case]:
    for n in (5,6):
        yield Case(n,Q(3,8),4,'join',3,819+n)
    for key in ('hall249','reserve25','ring71'):
        yield Case(5,Q(1,3),3,key,3,736)
    for key in ('fibres38','lists18','protected110','mixed146','orbit86'):
        yield Case(6,Q(3,8),4,key,3,736)

def far() -> Iterator[Case]:
    for n in (5,6):
        yield Case(n,Q(n-3,2*(n-2)),n-2,'far',3,819+n)


def finalists() -> Iterator[Case]:
    # Before observing the fine level: include upper and lower band endpoints,
    # leaders from both regular and stressed sweeps, and hard fixtures.
    for sample in controls():
        if sample.seed==917 and sample.name!='smooth1':
            yield sample
    for sample in grid():
        if sample.seed in (5197,5904,5393,5277,6228,7144,6337):
            yield sample
    for sample in hard():
        if sample.name in ('join','hall249','fibres38','mixed146'):
            yield sample
