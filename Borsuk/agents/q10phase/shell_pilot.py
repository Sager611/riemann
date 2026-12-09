"""Numerical falsification pilot for the three axial tip-neighbor shells."""
from itertools import permutations, product
from math import pi, sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

Array = NDArray[np.float64]
F = np.array([[1.,0.,0.],[-.5,sqrt(3)/2,0.],[-.5,-sqrt(3)/2,0.]])
V = np.array([0., .15, .275, .4, .5, .7, .84])[:,None]
P = (5-4*V-V*V)/(4*sqrt(3))
K = np.sqrt(3*(1-V*V)/4-P*P)
THETA = np.arange(192)*2*pi/192
COS, SIN = np.cos(THETA), np.sin(THETA)


def one(t: float, f_cos: float, sig: int) -> tuple[float,float]:
    s = sqrt(max(0.,1-t*t))
    f_sin = sqrt(max(0.,1-f_cos*f_cos))
    y = min(.15+sqrt(3)/2*(s*f_cos-sig*t), sqrt(3)*s*(3*f_cos-sqrt(3)*f_sin)/4)
    x_l = -P*s-sig*K*t*COS
    x_v = K*SIN
    x_z = -sig*P*t+K*s*COS
    ux = f_cos*x_l+f_sin*x_v
    vx = -f_sin*x_l+f_cos*x_v
    x = float(np.max(np.minimum(.4+ux-x_z-V, (3*ux-sqrt(3)*np.abs(vx))/2)))
    return min(y,x), x


def cover(r: Array, *, debug: bool = False) -> float:
    c = r[:,2]
    f = F @ r.T
    vals: list[tuple[float,int,int,float,float]] = []
    for i in range(3):
        t = abs(c[i]); s = sqrt(max(0.,1-t*t))
        orient = 1 if c[i] >= 0 else -1
        for sign in (-1,1):
            f_cos = float(np.clip(np.max(orient*sign*f[:,i])/s,.5,1.)) if s>1e-10 else 1.
            score, onlyx = one(float(t),f_cos,sign)
            vals.append((score,i,sign,f_cos,onlyx))
    if debug:
        print("c/f", c, f, "scores", vals)
    return max(v[0] for v in vals)


def main() -> None:
    frames = Rotation.random(2000, random_state=np.random.default_rng(111)).as_matrix()
    scores = np.array([cover(r) for r in frames])
    print("sample min", min(scores))
    best = (999., np.eye(3))
    for i in np.argsort(scores)[:8]:
        r = frames[i]
        fit = minimize(lambda t: cover(r @ Rotation.from_rotvec(t).as_matrix()), np.zeros(3), method="Nelder-Mead",
                       options={"maxiter":250,"xatol":1e-8,"fatol":1e-8,"initial_simplex":np.r_[np.zeros((1,3)),.04*np.eye(3)]})
        if fit.fun < best[0]:
            best = (float(fit.fun),r @ Rotation.from_rotvec(fit.x).as_matrix())
    print("best", best)
    cover(best[1], debug=True)


def polar() -> None:
    r = np.array([[-.83257279,.54836604,-.07821279],[.38305246,.46799080,-.79640155],[-.40011670,-.69302186,-.59968936]])
    old = np.array([[-.47735532,-.64322338,.57637543,.01407958,-.07024174],[.70976605,.16487054,-.03278247,-.005,.68228048]])
    c = r[:,2]
    f = F@r.T
    a = F[:,:2]
    v = np.linspace(0,1,41)
    n = (3+v*v)/4
    p = (2-v-n)/sqrt(3)
    k = np.sqrt(np.maximum(0,n-v*v-p*p))
    rng = np.random.default_rng(112)
    perm = np.array(list(permutations(range(3))))
    rr = a[perm].transpose(0,2,1)@a*(2/3)
    inv = np.argsort(perm,axis=1)
    qw = old[:,:2] @ rr.transpose(0,2,1)
    qb = np.abs(old[:,2:][:,inv]).transpose(1,0,2)

    def obj(z: Array) -> float:
        return -float(np.sum((z[:5]-z[5:])**2))

    for j in range(3):
        def cons(z: Array) -> Array:
            y = z.reshape(2,5)
            w,b = y[:,:2],y[:,2:]
            n0 = np.sum(y*y,axis=1)[:,None]
            b2 = b*b
            bt = np.sqrt(np.maximum(0, np.sum(b2,axis=1)[:,None]-b2))
            aw = w@a.T
            ff = b@f.T
            h = .4+ff[:,j]-b@c
            ds = (n0+1+aw+sqrt(3)*np.abs(b))
            sh = n0[:,:,None]+n[None,None,:]-2*aw[:,:,None]*v[None,None,:]+2*(np.abs(b)[:,:,None]*p[None,None,:]+bt[:,:,None]*k[None,None,:])
            pw = w @ rr.transpose(0,2,1)
            pb = np.abs(b[:,inv]).transpose(1,0,2)
            og = np.sum((w[None,:,None,:]-pw[:,None,:,:])**2,axis=3)+np.sum((np.abs(b)[None,:,None,:]+pb[:,None,:,:])**2,axis=3)
            cross = np.sum((w[None,:,None,:]-qw[:,None,:,:])**2,axis=3)+np.sum((np.abs(b)[None,:,None,:]+qb[:,None,:,:])**2,axis=3)
            return np.r_[(.998-n0).ravel(), (1.998-n0+2*aw).ravel(), (2.998-ds).ravel(), (2.998-sh).ravel(), (3-og).ravel(), (2.998-cross).ravel(), (h[:,None]-aw-.01).ravel(), (ff[:,j,None]-np.delete(ff,j,axis=1)-.01).ravel()]

        best = (0., np.zeros(10))
        for _ in range(16):
            fit = minimize(obj, rng.normal(size=10)*.3, method="SLSQP", constraints=[{"type":"ineq", "fun":cons}], options={"maxiter":220,"ftol":1e-9})
            if min(cons(fit.x)) >= -1e-7 and -fit.fun > best[0]:
                best = (float(-fit.fun), fit.x)
        print("polar", j, best)


def extend_pilot() -> None:
    a = F[:,:2]
    base = np.array([
        [-.55178581,-.57970361,.45972303,.08714491,-.09231658,.68233584,.16518313,-.07038380,-.05633190,.69539444],
        [.88933985,-.05453888,.02216278,.42694029,.11493576,-.65290644,0.,-.28641730,-.22573247,-.19699209],
    ])
    base = np.array([
        [-.47735532,-.64322338,.57637543,.01407958,-.07024174,.70976605,.16487054,-.03278247,-.005,.68228048],
        [-.55800821,-.13781778,.50681592,.32378832,-.07504776,.82584110,-.05578974,-.09042223,-.50268809,.12110482],
        [.79701070,.04042309,.13318666,-.30695624,-.41502579,-.48608989,-.56833869,-.62745184,.10794354,.06700038],
    ])
    frames = Rotation.random(6500, random_state=np.random.default_rng(115)).as_matrix()
    seed = np.array([cover(r) for r in frames])
    pairs: list[tuple[Array,Array]] = []
    for row in base:
        dat: list[Array] = []
        for perm in permutations(range(3)):
            dest = np.array(perm)
            rr = a[dest].T@a*(2/3)
            for signs in product((-1,1),repeat=3):
                v = row.reshape(2,5)
                w = v[:,:2]@rr.T
                b = v[:,2:][:,np.argsort(dest)]*signs
                dat.append(np.c_[w,b])
        x = np.array(dat).reshape(-1,5)
        l = np.max(x[:,:2]@a.T,axis=1)

        pairs.append((x[:,2:],l))

    def ag(r: Array, rec: list[tuple[Array,Array]]) -> float:
        bb = np.concatenate([b for b,_ in rec])@r
        l = np.concatenate([l for _,l in rec])
        f = bb@F.T
        g = np.minimum(.4+f-(bb[:,2]+l)[:,None], f-np.maximum(np.roll(f,1,axis=1),np.roll(f,-1,axis=1)))
        return float(np.max(np.minimum(g[::2],g[1::2])))

    for m in (1,2,3):
        rec = [pairs[0],pairs[m-1]]
        score = np.maximum(seed,np.array([ag(r,rec) for r in frames]))
        print("augmented",m,"min/negative", min(score), sum(score<0))
        for i in np.argsort(score)[:4]:
            r = frames[i]
            fit = minimize(lambda t: max(cover(r@Rotation.from_rotvec(t).as_matrix()), ag(r@Rotation.from_rotvec(t).as_matrix(),rec)),
                           np.zeros(3), method="Nelder-Mead",options={"maxiter":250,"initial_simplex":np.r_[np.zeros((1,3)),.04*np.eye(3)]})
            print("local", fit.fun, r@Rotation.from_rotvec(fit.x).as_matrix())


def tune() -> None:
    a = F[:,:2]
    perm = np.array(list(permutations(range(3))))
    rr = a[perm].transpose(0,2,1)@a*(2/3)
    inv = np.argsort(perm,axis=1)
    sign = np.array(list(product((-1,1),repeat=3)))
    v = np.linspace(0,1,81)
    n = (3+v*v)/4
    p = (2-v-n)/sqrt(3)
    k = np.sqrt(np.maximum(0,n-v*v-p*p))
    z0 = np.array([-.55178581,-.57970361,.45972303,.08714491,-.09231658,.68233584,.16518313,-.07038380,-.05633190,.69539444,0.])
    use_orb = np.ones((6,2,2),dtype=bool)
    use_orb[0,0,1] = use_orb[0,1,0] = False
    signs = np.sign(z0[:10].reshape(2,5)[:,2:])
    frames = Rotation.random(6000, random_state=np.random.default_rng(111)).as_matrix()
    seed = np.array([cover(r) for r in frames])
    active = frames[seed<.025]
    print("active",len(active))

    def cov_extra(z: Array, r: Array) -> Array:
        y = z[:10].reshape(2,5)
        pw = y[:,:2] @ rr.transpose(0,2,1)
        pb = y[:,2:][:,inv].transpose(1,0,2)[:,None,:,:]*sign[None,:,None,:]
        l = np.max(pw@a.T,axis=2)
        bb = (pb.reshape(-1,3) @ r).reshape(len(r),6,8,2,3)
        ff = bb@F.T
        h = .4+ff-(bb[:,:,:,:,2]+l[None,:,None,:])[:,:,:,:,None]
        g = np.minimum(h,ff-np.maximum(np.roll(ff,1,axis=4),np.roll(ff,-1,axis=4)))
        return np.max(np.min(g,axis=3),axis=(1,2,3))

    def geom(z: Array) -> Array:
        y = z[:10].reshape(2,5)
        w,b = y[:,:2],y[:,2:]
        n0 = np.sum(y*y,axis=1)[:,None]
        b2 = b*b
        see = np.abs(b)
        bt = np.sqrt(np.maximum(0,np.sum(b2,axis=1)[:,None]-b2))
        aw = w@a.T
        sh = n0[:,:,None]+n[None,None,:]-2*aw[:,:,None]*v[None,None,:]+2*(see[:,:,None]*p[None,None,:]+bt[:,:,None]*k[None,None,:])
        pw = w @ rr.transpose(0,2,1)
        pb = see[:,inv].transpose(1,0,2)
        og = np.sum((w[None,:,None,:]-pw[:,None,:,:])**2,axis=3)+np.sum((see[None,:,None,:]+pb[:,None,:,:])**2,axis=3)
        return np.r_[(.998-n0).ravel(),(1.998-n0+2*aw).ravel(),(1.998-n0-aw-sqrt(3)*see).ravel(),(2.998-sh).ravel(),(2.998-og[use_orb]).ravel(),(b*signs-.005).ravel()]

    def eq(z: Array) -> float:
        return float(np.sum((z[:5]-z[5:10])**2)-3)

    for _ in range(3):
        fit = minimize(lambda z: -z[-1],z0,method="SLSQP",constraints=[{"type":"eq","fun":eq},{"type":"ineq","fun":geom},
                    {"type":"ineq","fun":lambda z: cov_extra(z,active)-z[-1]}],options={"maxiter":110,"ftol":1e-10})
        z0 = fit.x
        print("tuned",fit.success,z0,"slack",float(min(geom(z0))), flush=True)
        score = np.maximum(seed,cov_extra(z0,frames))
        print("all samples",min(score),sum(score<0), flush=True)
        rs: list[Array] = []
        for i in np.argsort(score)[:8]:
            r = frames[i]
            def fun(t: Array) -> float:
                q = r @ Rotation.from_rotvec(t).as_matrix()
                return max(cover(q),float(cov_extra(z0,q[None,:,:])[0]))
            res = minimize(fun,np.zeros(3),method="Nelder-Mead",options={"maxiter":180,"initial_simplex":np.r_[np.zeros((1,3)),.015*np.eye(3)]})
            rs.append(r@Rotation.from_rotvec(res.x).as_matrix())
            print(round(float(res.fun),8),end=" ",flush=True)
        print(flush=True)
        active = np.r_[active,rs]


def diag() -> None:
    for r in [np.array([[-.83257279,.54836604,-.07821279],[.38305246,.46799080,-.79640155],[-.40011670,-.69302186,-.59968936]]),
              np.array([[-.33790583,.92264399,.18587017],[.28381262,-.08840476,.95479579],[.8973684,.37538336,-.23198552]])]:
        print("sparse",cover(r,debug=True))
        global V,P,K,COS,SIN
        ov,op,ok,oc,os=V,P,K,COS,SIN
        V = np.linspace(0,1,501)[:,None]
        P = (5-4*V-V*V)/(4*sqrt(3))
        K = np.sqrt(np.maximum(0,3*(1-V*V)/4-P*P))
        tt = np.arange(1024)*2*pi/1024
        COS,SIN = np.cos(tt),np.sin(tt)
        print("dense",cover(r,debug=True))
        V,P,K,COS,SIN=ov,op,ok,oc,os
    polar()


if __name__ == "__main__":
    diag()
