"""Two-sided numerical screens for pair exclusions. See METHODS.md."""
from itertools import combinations, groupby
from math import sqrt,pi
import sys
from pathlib import Path
import numpy as np
from numpy.typing import NDArray
from attack import A, basis

B = -basis(4)
PAIRS = list(combinations(range(5),2))
LABELS = [(i,j) for i,j in combinations(range(10),2) if not set(PAIRS[i])&set(PAIRS[j])]
RAYS = np.array([B[i]+B[j] for i,j in PAIRS])/sqrt(1.2)
TAN = np.array([B[i]-B[j] for i,j in PAIRS])/sqrt(2)
P = RAYS[LABELS[0][0]]
Q = (3*RAYS[LABELS[0][1]]+2*P)/sqrt(5)
FRAME = np.column_stack((P,Q,*TAN[list(LABELS[0])]))
Bool = NDArray[np.bool_]
Ints = NDArray[np.int64]


def torus(t: A,u: A,frame: A=FRAME) -> A:
    a = np.zeros((len(t),4,4))
    for j,w in enumerate((t,u)):
        k = 2*j
        a[:,k,k] = a[:,k+1,k+1] = np.cos(w)
        a[:,k,k+1] = -np.sin(w)
        a[:,k+1,k] = np.sin(w)
    return frame @ a @ frame.T


def family(r: float, mesh: int=1) -> A:
    # Rows (label, shape, endpoint, coordinate), unit chords.
    # alpha,beta = angular offsets on two disjoint edges.
    x,y = RAYS[np.array(LABELS)].transpose(1,0,2)
    s,t = TAN[np.array(LABELS)].transpose(1,0,2)
    out = [np.stack((x,y),1)*sqrt(.3)]
    if r>.3:
        for i in range(-mesh,mesh+1):
            for j in range(-mesh,mesh+1):
                if abs(i)+abs(j)!=mesh and not (abs(i)==abs(j)==mesh):
                    continue
                m = (1/(2*r)-1)*1.5
                q = abs(i)/(abs(i)+abs(j))
                if m<.62:
                    cap = np.log(.62)/np.log(m)
                    q = min(cap,max(1-cap,q))
                a,b = m**q,m**(1-q)
                assert min(a,b)>sqrt(3/8)
                u = (-1 if i<0 else 1)*sqrt(max(0,1-a*a))
                v = (-1 if j<0 else 1)*sqrt(max(0,1-b*b))
                out.append(np.stack((x*a+s*u,y*b+t*v),1)*sqrt(r))
        lo = sqrt(1-5*r/9)-2*sqrt(r)/3
        out.extend([np.stack((x*lo,y*sqrt(r)),1),np.stack((x*sqrt(r),y*lo),1)])
    ans = np.stack(out,1)
    assert np.abs(np.linalg.norm(ans[:,:,0]-ans[:,:,1],axis=2)-1).max()<2e-10
    assert (ans**2).sum(3).max()<=r+1e-10
    for i,(p,q) in enumerate(LABELS):
        for j,k in enumerate((p,q)):
            score = ans[i,:,j] @ B.T
            assert np.all(np.sort(score.argsort(1)[:,-2:],axis=1)==PAIRS[k])
    return ans


def cost(x: A,y: A) -> A:
    # Max squared cross distance minus one; batch, prototypes, two endpoints.
    w = np.sum(x*x,axis=-1)
    v = np.sum(y*y,axis=-1)
    dots = x.reshape(len(x),-1,4) @ y.reshape(len(y),-1,4).transpose(0,2,1)
    d = (w.reshape(len(x),-1,1)-1)+v.reshape(len(y),1,-1)-2*dots
    return d.reshape(-1,x.shape[1],2,y.shape[1],2).max(axis=(2,4))


def screen(rot: A,r: float,mesh: int=1) -> A:
    # Upper bound on minimum possible violation using only explicit witnesses.
    z = family(r,mesh)
    ii,jj = np.indices((15,15))
    best = np.empty((len(rot),15,15))
    for k,g in enumerate(rot):
        h = z @ g.T
        best[k] = cost(z[None,:,0],h[None,:,0])[0]
        a,b = ii[best[k]>1e-10], jj[best[k]>1e-10]
        if len(a):
            best[k,a,b] = cost(z[a],h[b]).min(axis=(1,2))
    return best


def necessary(rot: A,r: float) -> A:
    # Xiang's localization: project all endpoint boxes on the rigid separation.
    assert .3<=r<=.30922
    m = 1/(2*r)-1
    amin = 1.5*m*sqrt(r)
    p = np.array(LABELS)
    w = RAYS[p].reshape(30,4)
    t = TAN[p].reshape(30,4)
    z = (2*w+3*RAYS[p[:,::-1]].reshape(30,4))/sqrt(5)
    f = TAN[p[:,::-1]].reshape(30,4)
    y = w @ rot.transpose(0,2,1)
    i,j,k = np.nonzero(w @ y.transpose(0,2,1) < -2/3+1e-10)
    norm = w[j]-y[i,k]
    norm /= np.linalg.norm(norm,axis=1)[:,None]

    def project(h: Ints,n: A) -> A:
        d0 = np.sum(w[h]*n,1)*amin
        d1 = np.abs(np.sum(t[h]*n,1))
        d2 = np.maximum(0,-np.sum(z[h]*n,1)+sqrt(3)*np.abs(np.sum(f[h]*n,1)))
        err = np.zeros_like(d0)
        for s in np.linspace(0,.1,41)[:-1]:
            u = s+.0025
            l = 4-20*s+40*s*s-m*m*(9-30*s+45*s*s)
            if l < -1e-12:
                continue
            den = sqrt(r/(9-30*u+30*u*u))
            err = np.maximum(err,d1*min(sqrt(max(0.,r-amin*amin)),sqrt(max(0.,l))*den/m)
                             + d2*sqrt(5)*u*den)
        return d0-err

    ans = np.full((len(rot),30,30),-1.)
    ans[i,j,k] = project(j,norm)+project(k,-np.einsum("ni,nij->nj",norm,rot[i]))-1
    return ans.reshape(len(rot),15,2,15,2).max(axis=(2,4))


def dump(r: float,n: int) -> None:
    t = np.arange(n)*2*pi/n
    h = torus(t,np.zeros(n))
    possible = screen(h,r)<=1e-10
    for v in (.305,.30922,.314,.32,1/3,.345):
        if v<r-1e-10:
            possible |= screen(h,v)<=1e-10
    excl = necessary(h,r)>1e-10 if r<=.30922 else np.zeros_like(possible)
    if r==.3:
        excl = ~possible
    assert not np.any(excl & possible)
    print(r,'unresolved or excluded',(~possible).sum(),'excluded',excl.sum(),
          'always compatible diagonal',np.nonzero(possible.all(0).diagonal())[0])
    x = np.where(possible,'.',np.where(excl,'X','?'))
    if n==360:
        # Run lengths from 0 to 359 degrees by zero-based label number.
        with Path(__file__).with_name('grid.tsv').open('a') as f:
            for i,j in np.ndindex(15,15):
                runs = ''.join(v+str(len(list(g))) for v,g in groupby(x[:,i,j]))
                print(r,i,j,runs,sep='\t',file=f)
    else:
        print(''.join(x[:,0,0]))


if __name__=='__main__':
    if int(sys.argv[1])==360:
        Path(__file__).with_name('grid.tsv').write_text('')
    for s in sys.argv[2:]:
        dump(float(s),int(sys.argv[1]))
