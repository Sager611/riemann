"""Numerical, until exact geometry and full frame-space replay."""
from itertools import permutations, product
from math import pi, sqrt
from sys import argv

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

Array = NDArray[np.float64]
H = .4
R = sqrt(3)/2
A = np.array([[1.,0.],[-.5,R],[-.5,-R]])
F = np.column_stack((A,np.zeros(3)))
PERM = np.array(list(permutations(range(3))))
WW = A[PERM].transpose(0,2,1)@A*2/3
INV = np.argsort(PERM,axis=1)
SIGN = np.array(list(product((-1,1),repeat=3)))
EXTRA = np.array([
    [-.47735532,-.64322338,.57637543,.01407958,-.07024174,.70976605,.16487054,-.03278247,-.005,.68228048],
    [.87209097,-.03293084,.03171249,.39179810,.23230257,-.60360922,.00066034,-.38487710,-.28647593,-.20080025],
    [.31642637,-.54806627,-.28321743,-.38626013,.02394341,-.49849744,.70037521,.50889505,.00005178,-.00083530],
    [.79701070,.04042309,.13318666,-.30695624,-.41502579,-.48608989,-.56833869,-.62745184,.10794354,.06700038],
])
GAP = np.array([[[-.83257279,.54836604,-.07821279],[.38305246,.46799080,-.79640155],[-.40011670,-.69302186,-.59968936]],
                [[-.33790583,.92264399,.18587017],[.28381262,-.08840476,.95479579],[.8973684,.37538336,-.23198552]]])


def orbit(e: Array, *, exact_edge: bool = True) -> Array:
    y = e.reshape(2,5)
    if exact_edge:
        y = y*(sqrt(3)/np.linalg.norm(y[0]-y[1]))
    w = (y[:,:2] @ WW.transpose(0,2,1))[:,None,:,:]*np.ones((1,8,1,1))
    b = y[:,2:][:,INV].transpose(1,0,2)[:,None,:,:]*SIGN[None,:,None,:]
    return np.concatenate((w,b),axis=3).reshape(-1,2,5)


class Shell:
    def __init__(self, u: float, n_v: int, n_t: int) -> None:
        v = np.linspace(0,.91,n_v)
        n = (3+v*v)/4
        p = (3-n-R*R-u*u-2*u*v)/(2*R)
        k2 = n-v*v-p*p
        good = (k2>=0) & (p>=0)
        self.v, self.p, self.k = v[good],p[good],np.sqrt(k2[good])
        theta = np.arange(n_t)*2*pi/n_t
        self.cos, self.sin = np.cos(theta), np.sin(theta)
        self.u = u

    def diagnostic(self, extra: Array) -> str:
        e = extra.reshape(-1,5)
        w,b = e[:,:2],e[:,2:]
        n = np.sum(e*e,axis=1)
        a = w@A.T
        p = np.abs(b)
        k = np.sqrt(np.maximum(0,n[:,None]-np.sum(w*w,axis=1)[:,None]-p*p))
        sh = n[:,None,None]+(3+self.v**2)[None,None,:]/4-2*a[:,:,None]*self.v+2*(p[:,:,None]*self.p+k[:,:,None]*self.k)
        return f"N={max(n):.8f} tip={np.max(n[:,None]+R*R+self.u*self.u+2*self.u*a+2*R*p):.8f} shell={np.max(sh):.8f} all={np.max(np.sum((e[:,None,:]-e[None,:,:])**2,axis=2)):.8f}"

    def score(self, r: Array) -> float:
        f = F @ r.T
        c = r[:,2]
        bb = R*np.r_[np.eye(3),-np.eye(3)]
        proj = bb@f.T
        loss = np.max(proj,axis=1)[:,None]-proj
        top_tip = H-self.u/2+proj-(bb@c)[:,None]
        best = -.5
        b1 = self.k[:,None]*self.cos
        b2 = self.k[:,None]*self.sin
        for tip in np.argsort(-np.max(top_tip,axis=1)):
            bound = float(np.max(top_tip[tip]))
            if bound<=best:
                continue
            i,sg = (tip,1) if tip<3 else (tip-3,-1)
            d,e = (i+1)%3,(i+2)%3
            b0 = -sg*self.p[:,None]
            for j in np.argsort(loss[tip]):
                skip = float(loss[tip,j])
                # A clipped loss of zero is used only for ties, not failure scores.
                if skip>max(0,bound):
                    break
                h = f[j]-c
                t = H-self.v[:,None]+b0*h[i]+b1*h[d]+b2*h[e]
                for j1 in ((j+1)%3,(j+2)%3):
                    h = f[j]-f[j1]
                    t = np.minimum(t,b0*h[i]+b1*h[d]+b2*h[e])
                m = min(float(top_tip[tip,j]),float(np.max(t)))
                bound = min(bound, max(skip,m) if skip>1e-10 else m)
                if bound<=best:
                    break
            best = max(best,bound)
        return best


def test() -> None:
    rng = np.random.default_rng(111)
    s = float(argv[1]) if len(argv)>1 else .5
    idx = [int(i) for i in argv[2:]] if len(argv)>2 else [0,1]
    shell = Shell(s,39,96)
    xs = np.concatenate([orbit(EXTRA[i]) for i in idx],axis=0)
    print("tip offset",s,"pair IDs",idx,shell.diagnostic(xs),flush=True)
    b = xs[:,:,2:]
    l = np.max(xs[:,:,:2]@A.T,axis=2)

    def ev(r: Array) -> tuple[float,float]:
        t = b@r
        f = t@F.T
        g = np.minimum(H+f-(l+t[:,:,2])[:,:,None],f-np.maximum(np.roll(f,1,axis=2),np.roll(f,-1,axis=2)))
        return shell.score(r), float(np.max(np.min(g,axis=1)))

    for g in GAP:
        print("gap shell/extra",ev(g))
    frames = Rotation.random(4000,random_state=rng).as_matrix()
    samples = np.array([max(ev(r)) for r in frames])
    print("sample min/negative",min(samples),sum(samples<0),flush=True)
    for i in np.argsort(samples)[:6]:
        r = frames[i]
        fit = minimize(lambda z: max(ev(r @ Rotation.from_rotvec(z).as_matrix())),np.zeros(3),method="Nelder-Mead",options={"maxiter":210,"initial_simplex":np.r_[np.zeros((1,3)),.025*np.eye(3)]})
        print("local",float(fit.fun),r @ Rotation.from_rotvec(fit.x).as_matrix(),flush=True)


def third() -> None:
    rng = np.random.default_rng(121)
    r0 = np.array([[.24358251,-.55552707,-.79502028],[.89103151,.45192072,-.04278445],[.38305406,-.69796657,.60507210]])
    r1 = np.array([[.81199482,-.54080618,.21952925],[-.06185261,.29427350,.95371765],[-.58037804,-.78799225,.20549828]])
    frames = np.r_[r0[None],r1[None],GAP]
    v = np.linspace(0,.91,101)
    n = (3+v*v)/4
    p = (2-v-n)/sqrt(3)
    k = np.sqrt(n-v*v-p*p)
    old = np.concatenate([orbit(EXTRA[i]) for i in (0,1)]).reshape(-1,5)
    ow,ob = old[:,:2],old[:,2:]
    use = np.ones((6,2,2),dtype=bool)
    use[0,0,1] = use[0,1,0] = False

    def geom(z: Array) -> Array:
        y = z[:10].reshape(2,5)
        w,b = y[:,:2],y[:,2:]
        aa = w@A.T
        bb = np.abs(b)
        nn = np.sum(y*y,axis=1)[:,None]
        kk = np.sqrt(np.maximum(0,np.sum(b*b,axis=1)[:,None]-bb*bb))
        ds = nn[:,:,None]+n[None,None,:]-2*aa[:,:,None]*v[None,None,:]+2*(bb[:,:,None]*p[None,None,:]+kk[:,:,None]*k[None,None,:])
        cw = w @ WW.transpose(0,2,1)
        cb = bb[:,INV].transpose(1,0,2)
        d = np.sum((w[None,:,None,:]-cw[:,None,:,:])**2,axis=3)+np.sum((bb[None,:,None,:]+cb[:,None,:,:])**2,axis=3)
        d1 = np.sum((w[:,None,:]-ow[None,:,:])**2,axis=2)+np.sum((bb[:,None,:]+np.abs(ob)[None,:,:])**2,axis=2)
        return np.r_[(.998-nn).ravel(),(1.998-nn+2*aa).ravel(),(1.998-nn-aa-sqrt(3)*bb).ravel(),(2.998-ds).ravel(),(2.998-d[use]).ravel(),(2.998-d1).ravel(),-b[0]*b[1]-.00002]

    def signs(z: Array, r: Array) -> Array:
        a = orbit(z[:10],exact_edge=False)
        b = a[:,:,2:] @ r
        f = b@F.T
        l = np.max(a[:,:,:2]@A.T,axis=2)
        g = np.minimum(.4+f-(b[:,:,2]+l)[:,:,None],f-np.maximum(np.roll(f,1,axis=2),np.roll(f,-1,axis=2)))
        return np.min(g,axis=1)

    best: tuple[float,Array] = (-1.,np.zeros(10))
    for j in range(3):
        def margin(z: Array) -> Array:
            a = z[:10].reshape(2,5)
            b = a[:,2:]@r0
            l = np.max(a[:,:2]@A.T,axis=1)
            f = b@F.T
            return np.r_[.4+f[:,j]-l-b[:,2]-z[-1],(f[:,j,None]-np.delete(f,j,axis=1)-z[-1]).ravel()]
        for _ in range(8):
            res = minimize(lambda z:-z[-1],rng.normal(size=11)*.3,method="SLSQP",constraints=[{"type":"eq","fun":lambda z:np.sum((z[:5]-z[5:10])**2)-3},{"type":"ineq","fun":geom},{"type":"ineq","fun":margin}],options={"maxiter":210,"ftol":1e-10})
            if res.success and res.x[-1]>best[0]:
                best = float(res.x[-1]),res.x[:10]
                print("new best",j,best,"other frames",[float(np.max(signs(res.x,r))) for r in frames],flush=True)
    print("result",best)


if __name__ == "__main__":
    third() if len(argv)>1 and argv[1]=="third" else test()
