# cegar_fixed.py -- CEGAR for the conflict graph of lenses (fixed normal-space family at the crux)
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, sys, os, time
import fixed_test as ft
from pysat.solvers import Cadical153
INC = os.environ.get('INC','0') == '1'
BIN = ft.BIN
rng = np.random.default_rng(int(os.environ.get('SEED','7'))); ft.rng = rng
TAG = os.environ.get('TAG','c1')
NC = int(os.environ.get('NCAND','20000')); B = int(os.environ.get('BATCH','60')); MAXN = int(os.environ.get('MAXN','3000'))
TL = float(os.environ.get('TL','5400'))
MIX = [float(t) for t in os.environ.get('MIX','1,1,1,1').split(',')]
def write_c(fn, C):
    with open(fn,'w') as f:
        f.write(f"{len(C)}\n")
        for x in C: f.write(' '.join(repr(float(t)) for t in x)+'\n')
def kills_of(W, col, C):
    fw=f'{_paths_os.path.join(_paths_tmp(), "n4_")}{TAG}_W.pts'; fc=f'{_paths_os.path.join(_paths_tmp(), "n4_")}{TAG}_C.pts'; fo=f'{_paths_os.path.join(_paths_tmp(), "n4_")}{TAG}_K.txt'; fcol=f'{_paths_os.path.join(_paths_tmp(), "n4_")}{TAG}_col.txt'
    ft.write_pts(fw, W); write_c(fc, C)
    with open(fcol,'w') as f: f.write('\n'.join(str(int(c)) for c in col)+'\n')
    subprocess.run([BIN,'kill',fw,fcol,fc,fo], check=True, stderr=subprocess.DEVNULL)
    K = {}
    with open(fo) as f:
        for line in f:
            a = [int(t) for t in line.split()]; K[a[0]] = a[2:]
    return K
PERT = float(os.environ.get('PERT','0'))
recent = []
def perturb(N):
    if not recent: return np.zeros((0,4))
    base = np.array(recent)[rng.integers(0, len(recent), size=4*N)]
    Y = base + rng.normal(scale=float(os.environ.get('PSIG','0.03')), size=base.shape)
    # project to circumsphere / contact sphere with prob 1/3 each
    k = rng.integers(0,3,size=len(Y))
    nrm = np.linalg.norm(Y,axis=1,keepdims=True); Ys = Y/nrm*ft.R
    Y = np.where((k==0)[:,None], Ys, Y)
    d = Y-ft.P[0]; Yc = ft.P[0]+d/np.linalg.norm(d,axis=1,keepdims=True)
    Y = np.where(((k==1)&(rng.random(len(Y))<1/3))[:,None], Yc, Y)
    Y = Y[ft.in_omega(Y)]
    return Y[:N]
def sample_mix0(N):
    MX = MIX + [0]*(6-len(MIX))
    w = np.array(MX)/sum(MX); k = (w*N).astype(int)
    parts = [ft.sample_sphere(k[0]) if k[0] else None, ft.sample_contact_spheres(k[1]) if k[1] else None,
             ft.sample_shell(k[2], 0.26) if k[2] else None, ft.sample_shell(k[3], 0.18) if k[3] else None,
             ft.sample_near_contacts(k[4]) if k[4] else None, ft.sample_partner_near_contacts(k[5]) if k[5] else None]
    return np.vstack([p for p in parts if p is not None and len(p)])
def sample_mix(N):
    npert = int(PERT*N)
    Pp = perturb(npert)
    return np.vstack([sample_mix0(N-len(Pp)), Pp]) if len(Pp) else sample_mix0(N)
t0=time.time()
W = np.vstack([ft.P] + ([ft.PF] if ft.FRAME else []) + [sample_mix(int(os.environ.get('N0','300')))])
E = [tuple(e) for e in ft.conflicts(W, TAG)[:,:2].astype(int)]
S = None; nE_added = 0; nV_added = 0; col = None
def inc_solve():
    global S, nE_added, nV_added, col
    v = lambda i,c_: 5*i+c_+1
    if S is None:
        S = Cadical153()
        for k in range(3): S.add_clause([v(k,k)])
    for i in range(nV_added, len(W)): S.add_clause([v(i,c_) for c_ in range(5)])
    for (i,j) in E[nE_added:]:
        i=int(i); j=int(j)
        for c_ in range(5): S.add_clause([-v(i,c_), -v(j,c_)])
    nV_added = len(W); nE_added = len(E)
    if col is not None:
        S.set_phases([v(i,int(col[i])) for i in range(len(col))])
    ok = S.solve()
    if not ok: return False, None
    m = S.get_model(); return True, np.array([next(c_ for c_ in range(5) if m[v(i,c_)-1]>0) for i in range(len(W))])
while True:
    if INC: ok, col = inc_solve()
    else: ok, col = ft.colour5(len(W), E)
    if not ok:
        print(f"UNSAT n={len(W)} edges={len(E)} t={time.time()-t0:.0f}s", flush=True)
        np.save(f'Borsuk_n4_{TAG}_W_unsat.npy', W); break
    C = sample_mix(NC)
    K = kills_of(W, col, C)
    print(f"n={len(W)} edges={len(E)} kills={len(K)}/{len(C)} t={time.time()-t0:.0f}s", flush=True)
    if not K:
        print("STALL (colouring extends to all candidates)", flush=True)
        np.save(f'Borsuk_n4_{TAG}_W_stall.npy', W); np.save(f'Borsuk_n4_{TAG}_col_stall.npy', col); break
    keys = list(K.keys()); pick = rng.choice(keys, size=min(B,len(keys)), replace=False)
    recent.extend(list(C[keys][:500])); del recent[:-2000]
    base = len(W); newp = C[pick]
    for k,c in enumerate(pick):
        for j in K[c]: E.append((j, base+k))
    if len(newp)>1:
        Enew = ft.conflicts(newp, TAG+'n')
        if Enew.size: 
            for a,b2 in Enew[:,:2].astype(int): E.append((base+a, base+b2))
    W = np.vstack([W, newp])
    np.save(f'Borsuk_n4_{TAG}_W.npy', W)
    if len(W) > MAXN or time.time()-t0 > TL:
        print("LIMIT", flush=True); break
