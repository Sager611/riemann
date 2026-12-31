"""Cross-phase symmetric blocker attack. Each row generates its entire O(2) orbit."""
import numpy as np
from scipy.optimize import minimize
from block import RADII,N,triangle,A,Model

def symmetries(group:int)->list[A]:
    result=[np.eye(2)]
    if group>0:result.append(np.diag([1.,-1.]))
    if group==2:
        for i in [1,2]:
            t=i*2*np.pi/3
            q=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
            result.extend([q,np.diag([1.,-1.])@q])
    return result

def solve(r:float,p:A,group:int,seed:int,slack:float=1.e-5)->tuple[float,float,A]:
    rng=np.random.default_rng(seed)
    maps=symmetries(group)
    n=10
    init=rng.normal(size=35)*.16
    init[20:30]=rng.uniform(.15,.43,10)
    init[30:34]=0
    init[34]=.71
    angles=rng.uniform(-np.pi,np.pi,5)
    b=np.stack((np.cos(angles),np.sin(angles)),axis=1)
    # Opposite directions for each designated pair. Treat angles as free variables.
    z0=np.r_[init,angles]
    a,j=np.triu_indices(10)
    ix=np.arange(n)
    e=np.arange(0,n,2)
    batch=np.arange(len(a))
    h=Model(r,p,[N]).h
    g=np.zeros(len(z0));g[34]=-1
    cache=np.empty(0)
    jac=np.zeros((10+30+len(a)*len(maps)+5+40,len(z0)))
    last=np.empty(0)
    def f(z:A)->tuple[A,A]:
        nonlocal cache,last
        if np.array_equal(cache,z):return last,jac
        cache=z.copy()
        x=z[:20].reshape(n,2)
        t=z[20:30]
        angles=z[35:]
        b=np.stack((np.cos(angles),np.sin(angles)),axis=1)
        u=np.repeat(b,2,axis=0)
        u[1::2]*=-1
        sites=np.column_stack((x,u*t[:,None]))
        pp=x[:,None,:]-p[None,:,:2]
        vals=[r-(x*x).sum(axis=1)-t*t,(1-(pp*pp).sum(axis=2)-t[:,None]**2).ravel()]
        jac[ix[:,None],2*ix[:,None]+np.arange(2)]=-2*x
        jac[ix,20+ix]=-2*t
        pidx=10+3*ix[:,None]+np.arange(3)
        jac[pidx[:,:,None],2*ix[:,None,None]+np.arange(2)]=-2*pp
        jac[pidx,20+ix[:,None]]=-2*t[:,None]
        k=40
        for mat in maps:
            dx=x[a]-x[j]@mat
            ht=t[a]+t[j]
            vals.append(1-(dx*dx).sum(axis=1)-ht*ht)
            jac[k:k+len(a)]=0
            jac[k+batch[:,None],2*a[:,None]+np.arange(2)]=-2*dx
            jac[k+batch[:,None],2*j[:,None]+np.arange(2)]+=2*dx@mat.T
            jac[k+batch,20+a]=-2*ht
            jac[k+batch,20+j]+=-2*ht
            k+=len(a)
        dx=x[e]-x[e+1]
        ht=t[e]+t[e+1]
        vals.append((dx*dx).sum(axis=1)+ht*ht-z[34])
        for off in (0,1):
            jac[k+np.arange(5)[:,None],2*(e[:,None]+off)+np.arange(2)]=(2-4*off)*dx
            jac[k+np.arange(5),20+e+off]=2*ht
        jac[k:k+5,34]=-1
        k+=5
        vals.append(h@np.r_[sites.ravel(),z[30:35]]-slack)
        # Gradient of score comparisons through site parametrization
        w=h[:,:40].reshape(40,10,4)
        jac[k:,:20]=w[:,:,:2].reshape(40,20)
        jac[k:,20:30]=(w[:,:,2:]*u).sum(axis=2)
        jac[k:,30:34]=h[:,40:44]
        dp=t[:,None]*np.column_stack((-u[:,1],u[:,0]))
        jac[k:,35:]=(w[:,:,2:]*dp).sum(axis=2).reshape(40,5,2).sum(axis=2)
        last=np.concatenate(vals)
        return last,jac
    res=minimize(lambda z:-z[34],z0,method="SLSQP",jac=lambda z:g,
                 bounds=[(None,None)]*20+[(0.,.5)]*10+[(None,None)]*10,
                 constraints={"type":"ineq","fun":lambda z:f(z)[0],"jac":lambda z:f(z)[1]},
                 options={"maxiter":180,"ftol":1.e-10})
    return float(res.x[34]),float(f(res.x)[0].min()),res.x

if __name__=="__main__":
    for group in (1,0,2):
        for code,ex in [(333,0),(322,1)]:
            if group==2 and ex:continue
            r=RADII[code]
            p=triangle(r,bool(ex));best=0.
            for j in range(24):
                d,h,z=solve(r,p,group,j)
                print(group,code,j,d,h,flush=True)
                if h>=-1.e-7 and d>best:
                    best=d
                    np.savetxt(f"work/{group}-{code}.ring",z)
                if best>.9999:break
