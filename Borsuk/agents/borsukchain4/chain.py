"""Short nonoverlap and transition tests. Equality of angular starts allowed."""
import numpy as np
from math import pi,acos
from scipy.optimize import minimize
from gates import contacts,A,R,T
class Chain:
    def __init__(self,r:float,ex:int,g:float,n:int=3)->None:
        self.n=n
        self.r=r
        self.g=g
        self.alpha=acos(1-1/(2*r))
        self.beta=2*pi-2*self.alpha
        a=self.alpha;b=self.beta
        self.a,self.b=[(2*pi/3,2*pi/3),(a,a),(a,b),(a,a)][ex]
        self.ex=ex
        self.p=contacts(r,self.a,self.b)
        self.idx=np.arange(2*n)
        self.E=self.idx[::2]
        self.u,self.v=np.triu_indices(2*n,1)
        self.pairs=np.all(self.u[:,None]!=self.E,axis=1)|(self.v!=self.u+1)
        self.O=2*n
    def objective(self,z:A)->float:return -float(z[-1])
    def data(self,z:A)->tuple[A,A,A]:
        s=z[:-1].reshape(self.O,4)
        x=s[:,:2]
        h=s[:,2]
        a=s[:,3]
        X=np.column_stack((x,h*np.cos(a),h*np.sin(a)))
        jac=np.zeros((self.O,4,4))
        jac[:,0,0]=1;jac[:,1,1]=1
        jac[:,2,2]=np.cos(a)
        jac[:,3,2]=np.sin(a)
        jac[:,2,3]=-X[:,3];jac[:,3,3]=X[:,2]
        return X,jac,a
    def evaluate(self,z:A)->tuple[A,A]:
        if np.array_equal(self.cache,z):return self.last,self.J
        self.cache=z.copy()
        p=self.p
        X,J,a=self.data(z)
        n=self.n;d=len(z)
        norm=(X*X).sum(axis=1)
        offset=X[:,None,:2]-p
        dxy=X[self.u]-X[self.v]
        y=X[self.E]-X[self.E+1]
        sq=(y*y).sum(axis=1)
        diff=(p[0]-p[1:]).T
        own=X[4:6,:2]@diff
        gaps=np.r_[np.diff(a),2*pi-a[-1]]
        cons=[self.r-norm,(1-norm[:,None]-self.r+2*X[:,:2]@p.T).ravel(),1-(dxy*dxy).sum(axis=1),sq-z[-1],own.ravel(),gaps]
        M=np.zeros((sum(len(v) for v in cons),d))
        i=0
        def put(t:int,ix:A,A0:A)->None:
            r=np.arange(len(ix))
            M[t+r[:,None],4*ix[:,None]+np.arange(4)]=np.einsum("ij,ijk->ik",A0,J[ix])
        put(i,self.idx,-2*X)
        i+=self.O
        v=np.repeat(X[:,None,:],3,axis=1)
        v[:,:,:2]=offset
        put(i,np.repeat(self.idx,3),-2*v.reshape(-1,4))
        i+=3*self.O
        put(i,self.u,-2*dxy);put(i,self.v,2*dxy)
        i+=len(self.u)
        put(i,self.E,2*y);put(i,self.E+1,-2*y)
        M[i:i+n,-1]=-1
        i+=n
        for j in range(2):M[i+2*j:i+2*j+2,16+4*j:18+4*j]=diff.T
        i+=4
        M[i+self.idx,4*self.idx+3]=-1
        M[i+self.idx[:-1],4*self.idx[1:]+3]=1
        self.last=np.concatenate(cons)
        self.J=M
        return self.last,M
    def solve(self,seed:int)->tuple[float,float,A]:
        self.cache=np.empty(0)
        rng=np.random.default_rng(seed)
        z=rng.uniform(-.22,.22,4*self.O+1)
        z[2:-1:4]=rng.uniform(self.g,.54,self.O)
        z[3:-1:4]=np.array([0,95,115,210,220,350])*pi/180
        z[-1]=.9
        b=[(-.58,.58),(-.58,.58),(self.g,.578),(0.,2*pi)]*self.O+[(.1,1.01)]
        b[3]=(0.,0.)
        grad=np.zeros(len(z));grad[-1]=-1
        ans=minimize(self.objective,z,bounds=b,jac=lambda z:grad,method="SLSQP",
                     constraints={"type":"ineq","fun":lambda z:self.evaluate(z)[0],"jac":lambda z:self.evaluate(z)[1]},
                     options={"ftol":1.e-10,"maxiter":160})
        return -ans.fun,float(self.evaluate(ans.x)[0].min()),ans.x
if __name__=="__main__":
    for r in R:
        for ex in range(3):
            c=Chain(r,ex,.27)
            for s in range(12):
                val,h,z=c.solve(369+s)
                print(r,ex,s,val,h,*z[:-1],flush=True)
                if h>=-1.e-7 and val>.9999999:break
