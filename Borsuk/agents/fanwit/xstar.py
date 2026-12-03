
# fanwit: best fully set-dependent fan on the contact star X_0 = {p_0} u Sigma_0 at r = 1/3 (numerical, sampled)
# and best 4-cell max-affine partition of S^2 (radius 1/2) -- is the tetrahedral value 0.88807 beatable?
import numpy as np, math, sys
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)

def simplex4():
    E = np.eye(5) - 0.2*np.ones((5,5))
    B = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T)[0][:,1:5]
    return (E @ B) * math.sqrt(5)/2
U = simplex4()

def fib_sphere(n):
    i = np.arange(n)+0.5
    phi = np.arccos(1-2*i/n); th = math.pi*(1+5**0.5)*i
    return np.stack([np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi), np.cos(phi)],1)

h = -1/(2*math.sqrt(3))
p0 = np.array([1/math.sqrt(3),0,0,0])
def X0(n):
    Y = 0.5*fib_sphere(n)
    S = np.hstack([np.full((n,1),h), Y])
    return np.vstack([p0, S])

def skew6(t):
    A = np.zeros((4,4)); idx = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    for k,(i,j) in enumerate(idx): A[i,j]=t[k]; A[j,i]=-t[k]
    return A

def maxcell(X, V, b):
    S = X @ V.T + b[None,:]
    lab = S.argmax(1)
    best = 0.0
    for s in range(V.shape[0]):
        P = X[lab==s]
        if len(P) >= 2:
            G = P @ P.T; n2 = np.diag(G)
            D2 = n2[:,None]+n2[None,:]-2*G
            best = max(best, D2.max())
    return math.sqrt(max(best,0))

# base rotation Q0: Q0 u_0 = e_1
def rot_to(a, b):
    # orthogonal map sending unit a to unit b (Householder)
    v = a - b
    if np.linalg.norm(v) < 1e-14: return np.eye(len(a))
    v = v/np.linalg.norm(v); return np.eye(len(a)) - 2*np.outer(v,v)
Q0 = rot_to(U[0], np.array([1.,0,0,0]))

Xs = X0(1200); Xf = X0(5000)
def obj(z, X):
    Q = expm(skew6(z[:6])) @ Q0
    V = U @ Q.T
    c = z[6:10]
    b = -(V @ c)
    return maxcell(X, V, b)

z0 = np.zeros(10); z0[6] = 0.0
print("tetrahedral fan (apex 0): sample1500 %.5f  sample12000 %.5f  exact 0.88807" % (obj(z0,Xs), obj(z0,Xf)))
best = (9, None)
for start in range(16):
    if start < 6: z = z0 + rng.normal(0,0.02*(start+1),10)
    else: z = np.concatenate([rng.normal(0,1.2,6), rng.normal(0,0.15,4)])
    r = minimize(obj, z, args=(Xs,), method='Nelder-Mead', options={'maxfev':2500,'xatol':1e-6,'fatol':1e-7})
    r2 = minimize(obj, r.x, args=(Xs,), method='Nelder-Mead', options={'maxfev':1500,'xatol':1e-7,'fatol':1e-8})
    v = obj(r2.x, Xf)
    print("start %d: sampled %.5f  fine %.5f" % (start, r2.fun, v), flush=True)
    if v < best[0]: best = (v, r2.x)
print("BEST X_0 fan (fine sample):", best[0])

