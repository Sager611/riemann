"""Lower bounds on the label-phase independent-set relaxation; numerical."""
from collections.abc import Iterator
from math import pi
import sys
import numpy as np
from scipy.spatial.transform import Rotation
from phases import A, Ints, Bool, FRAME, LABELS, PAIRS, torus, screen


def poly(name: str) -> tuple[A,Ints]:
    # Left multiplication by the binary tetrahedral, octahedral or icosahedral group.
    q = Rotation.create_group(name).as_quat()
    q = np.vstack((q,-q))
    q[[0,np.argmax(q[:,3])]]=q[[np.argmax(q[:,3]),0]]
    g = np.array([[[d,-c,b,a],[c,d,-a,b],[-b,a,d,c],[-a,-b,-c,d]] for a,b,c,d in q])
    vals = (g.transpose(0,2,1)[:,None] @ g[None,:]).reshape(len(g),len(g),16)
    z = vals @ g.reshape(len(g),16).T
    assert np.abs(z.max(2)-4).max()<1e-8
    return g,z.argmax(2)


def solve(ok: Bool, diff: Ints, tries: int=20) -> Ints | None:
    # Construct one chosen label at each group element. No exact negative claims.
    n = len(diff)
    rng = np.random.default_rng(23)
    for it in range(tries):
        avail = np.broadcast_to(np.diag(ok[0]),(n,15)).copy()
        ans = np.full(n,-1)
        for k in range(n):
            sizes = avail.sum(1)
            sizes[ans>=0]=16
            fewest = sizes.min()
            if fewest==0:
                break
            pos = np.flatnonzero(sizes==fewest)
            i = int(rng.choice(pos)) if it else int(pos[0])
            choices = np.flatnonzero(avail[i])
            if len(choices)==1:
                take = choices[0]
            else:
                rem = ans<0
                rel = diff[i,rem]
                # Drop the fewest options in nearby small domains.
                vals = (ok[rel[:,None],choices] & avail[rem,None,:]).sum(2)
                score = np.log(np.maximum(1e-6,vals)).sum(0)
                take = choices[np.argmax(score+rng.gumbel(size=len(choices))*it/4)]
            avail &= ok[diff[i],take]
            ans[i] = take
        if ans.min()>=0:
            assert ok[diff,ans[:,None],ans].all()
            return ans
    return None


def cyclic(n: int) -> Ints:
    return (np.arange(n)[None,:]-np.arange(n)[:,None])%n


def groups(n: int) -> Iterator[tuple[str,A,Ints]]:
    t = np.arange(n)*2*pi/n
    for i,j in ((1,0),(0,1),(1,1),(1,2),(2,3)):
        yield f'circle{i}{j}',torus(i*t,j*t),cyclic(n)
    for name in 'TOI':
        g,d = poly(name)
        yield name,g,d


def pack(r: float,n: int) -> None:
    for name,h,d in groups(n):
        ok = screen(h,r)<=1e-10
        a = solve(ok,d)
        print(name,r,len(h),'found' if a is not None else 'open',
              np.bincount(a,minlength=15) if a is not None else '',flush=True)


def strips(r: float,n: int,frame: A=FRAME) -> None:
    print('labels',[(PAIRS[i],PAIRS[j]) for i,j in LABELS])
    e,d = np.indices((n,n)).reshape(2,-1)*2*pi/n
    ok = (screen(torus(d,e,frame),r)<=1e-10).reshape(n,n,15,15)
    for axis in (1,0):
        s = ok.all(axis)
        print('strip',axis,'hist',s.sum(0).diagonal())
        print('strip cover',solve(s,cyclic(n)))
        if axis==1:
            for j in [1,3,4,5,7,9]:
                print('4 to',j,''.join('.' if v else 'X' for v in s[:,4,j]))
    m = np.arange(n*n)
    a = m//n
    b = m%n
    if n<=24:
        diff = ((a-a[:,None])%n)*n+(b-b[:,None])%n
        x = solve(ok.reshape(n*n,15,15),diff,tries=3)
        print('torus',r,n,'found' if x is not None else 'open',
              np.bincount(x,minlength=15) if x is not None else '')


if __name__=='__main__':
    for s in sys.argv[3:]:
        (strips if sys.argv[1]=='strips' else pack)(float(s),int(sys.argv[2]))
