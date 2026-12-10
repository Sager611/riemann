# fixed_test.py -- falsify the fixed normal-space family at the crux (FIXED_FAMILY.md)
# sample points of Omega' , conflict graph via lensconf, 5-colourability via CaDiCaL (pysat)
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, sys, os, time
from pysat.solvers import Cadical153
r = 1/3; R = np.sqrt(r)
P = np.array([[1/np.sqrt(3),0,0,0],[-1/(2*np.sqrt(3)),0.5,0,0],[-1/(2*np.sqrt(3)),-0.5,0,0]])
Ph = P/R
FRAME = os.environ.get('FRAME','0') == '1'
PF = np.array([[0,0,0.5,0],[0,0,-0.5,0],[0,0,0,-0.5]])
PB = np.vstack([P, PF]) if FRAME else P   # centres of the unit balls cutting Omega (frame: K contains +-e3/2, -e4/2)
BIN = os.environ.get('LENSCONF', os.path.join(os.path.dirname(os.path.abspath(__file__)), (_paths_os.environ.get('RIEMANN_PATH_C3AB2E4F82', 'input-c3ab2e4f82'))))
rng = np.random.default_rng(int(os.environ.get('SEED','1')))
def unit(N): d = rng.normal(size=(N,4)); return d/np.linalg.norm(d,axis=1,keepdims=True)
def in_omega(Y, tol=1e-12):
    return (np.sum(Y*Y,1) <= r+tol) & np.all(np.sum((Y[:,None,:]-PB[None])**2,2) <= 1+tol, 1)
def sample_sphere(N):
    out=[]
    while sum(len(o) for o in out) < N:
        U = unit(4*N); ok = np.all(U@Ph.T >= -0.5, 1); Y = R*U[ok]; out.append(Y[in_omega(Y)])
    return np.vstack(out)[:N]
def sample_contact_spheres(N):
    out=[]
    for k in range(3):
        cnt=0; acc=[]
        while cnt < N//3:
            U = unit(20*N); ok = U@Ph[k] >= np.cos(np.pi/6)
            Y = P[k]-U[ok]; Y = Y[in_omega(Y)]; acc.append(Y); cnt += len(Y)
        out.append(np.vstack(acc)[:N//3])
    return np.vstack(out)
def sample_shell(N, s2lo=0.22):
    out=[]; cnt=0
    while cnt < N:
        U = unit(8*N); s = np.sqrt(rng.uniform(s2lo, r, size=(8*N,1))); Y = U*s
        Y = Y[in_omega(Y)]; out.append(Y); cnt += len(Y)
    return np.vstack(out)[:N]
def sample_near_contacts(N):
    out=[]; cnt=0
    while cnt < N:
        k = rng.integers(0,3,size=8*N); d = unit(8*N); t = np.exp(rng.uniform(np.log(0.005), np.log(0.25), size=(8*N,1)))
        Y = P[k] + t*d; Y = Y[in_omega(Y)]; out.append(Y); cnt += len(Y)
    return np.vstack(out)[:N]
def sample_partner_near_contacts(N):
    # points of the partner ball D_j = p_j - cap(p_j^, 30deg) close to another contact p_k (p_k in D_j)
    out=[]; cnt=0
    while cnt < N:
        j = rng.integers(0,3,size=8*N); k = (j + rng.integers(1,3,size=8*N)) % 3
        base = P[j]-P[k]  # unit vector, at 30deg from p_j^
        t = np.exp(rng.uniform(np.log(0.005), np.log(0.4), size=(8*N,1)))
        U = base + t*unit(8*N); U /= np.linalg.norm(U,axis=1,keepdims=True)
        ok = np.sum(U*Ph[j],1) >= np.cos(np.pi/6)
        Y = (P[j]-U)[ok]; Y = Y[in_omega(Y)]; out.append(Y); cnt += len(Y)
    return np.vstack(out)[:N]
def write_pts(fn, X):
    with open(fn,'w') as f:
        f.write(f"{r!r} {len(PB)}\n")
        for p in PB: f.write(' '.join(repr(float(t)) for t in p)+'\n')
        f.write(f"{len(X)}\n")
        for x in X: f.write(' '.join(repr(float(t)) for t in x)+'\n')
def conflicts(X, tag):
    fn = f'{_paths_os.path.join(_paths_tmp(), "n4_")}{tag}.pts'; out = f'{_paths_os.path.join(_paths_tmp(), "n4_")}{tag}.edges'
    write_pts(fn, X)
    subprocess.run([BIN,'pairs',fn,out], check=True, stderr=subprocess.DEVNULL)
    if os.path.getsize(out)==0: return np.zeros((0,4))
    E = np.fromfile(out, sep=' ').reshape(-1, 4)
    return E
def colour5(n, E, fix=(0,1,2)):
    s = Cadical153()
    v = lambda i,c: 5*i+c+1
    for i in range(n): s.add_clause([v(i,c) for c in range(5)])
    for (i,j) in E:
        i=int(i); j=int(j)
        for c in range(5): s.add_clause([-v(i,c),-v(j,c)])
    for k,i in enumerate(fix): s.add_clause([v(int(i),k)])
    ok = s.solve(); col=None
    if ok:
        m = s.get_model(); col = np.array([next(c for c in range(5) if m[v(i,c)-1]>0) for i in range(n)])
    s.delete(); return ok, col
if __name__ == '__main__':
    n1,n2,n3 = [int(t) for t in sys.argv[1:4]]
    X = np.vstack([P, sample_sphere(n1), sample_contact_spheres(n2), sample_shell(n3)])
    t0=time.time(); E = conflicts(X, 'a'); t1=time.time()
    far = int(np.sum(E[:,3]==1)); par = len(E)-far
    print(f"n={len(X)} edges={len(E)} far={far} parallel={par} conflict time {t1-t0:.1f}s", flush=True)
    ok, col = colour5(len(X), E[:,:2].astype(int)); print('5-colourable' if ok else 'UNSAT', f"{time.time()-t1:.1f}s", flush=True)
    okf, _ = colour5(len(X), E[E[:,3]==1][:,:2].astype(int)); print('far-only:', '5-colourable' if okf else 'UNSAT')
    np.save((_paths_os.path.join(_paths_tmp(), 'n4_X.npy')), X)
