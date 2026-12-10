# exact_fixed.py -- exact certificate for the fixed-family obstruction (FIXED_FAMILY.md)
# usage: python exact_fixed.py W.npy OUTPREFIX
# 1. rationalise the points in xi-coordinates (xi1 = sqrt3*x1), denominator D, strictly inside Omega (except exact contacts)
# 2. recompute every conflict exactly: far (|y-y'|^2 >= 1) or a rational u (denominator E) with A u >= b, |u|^2 <= 1
# 3. write the CNF (5-colouring, contacts fixed to colours 1,2,3) and a JSON with points, edges, witnesses
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, json, subprocess, os
from fractions import Fraction as Fr
import fixed_test as ft
D = 2**24; E = 2**34
S3 = np.sqrt(3.0)
W = np.load(sys.argv[1]); pref = sys.argv[2]
# exact contacts in xi*D (integers): p=(1,0,0,0), q=(-1/2,1/2,0,0), r=(-1/2,-1/2,0,0)
PC = [(D,0,0,0), (-D//2, D//2, 0, 0), (-D//2, -D//2, 0, 0)]
def Qi(a, b):  # 3 * <a,b> for integer xi-vectors (unscaled): a1 b1 + 3(a2b2+a3b3+a4b4)
    return a[0]*b[0] + 3*(a[1]*b[1]+a[2]*b[2]+a[3]*b[3])
def in_omega(Y):  # Y integer xi*D ; |y|^2 <= 1/3 : Qi(Y,Y)/(3 D^2) <= 1/3 ; |y-p|^2 <= 1
    if Qi(Y,Y) > D*D: return False
    for pc in PC:
        d = tuple(Y[t]-pc[t] for t in range(4))
        if Qi(d,d) > 3*D*D: return False
    return True
pts = []
for i, x in enumerate(W):
    if i < 3: pts.append(PC[i]); continue
    xi = np.array([S3*x[0], x[1], x[2], x[3]])
    t = 0.0
    while True:
        Y = tuple(int(round(v*D*(1-t))) for v in xi)
        if in_omega(Y): break
        t = 1e-7 if t == 0 else 2*t
    pts.append(Y)
n = len(pts)
print('points', n, flush=True)
# constraint rows in exact rational form: for point Y, rows (a, beta) meaning <a,u> >= beta, with <.,.> the true inner product
def rows(Y, sign):
    # returns list of (a_int, num, den): constraint Qi(a_int, U)/(3*D*E) >= num/den  (U = u_xi * E integer)
    out = []
    # ball: <y,u> >= (|y|^2 + 2/3)/2 ; |y|^2 = Qi(Y,Y)/(3D^2)
    a = tuple(sign*v for v in Y)
    out.append((a, Fr(Qi(Y,Y), 3*D*D)/2 + Fr(1,3)))
    for pc in PC:
        d = tuple(Y[t]-pc[t] for t in range(4))
        a = tuple(sign*v for v in d)
        out.append((a, Fr(Qi(d,d), 3*D*D)/2))
    return out
def check_u(Y1, Y2, U):
    if Qi(U,U) > 3*E*E: return False
    for (a, beta) in rows(Y1, 1) + rows(Y2, -1):
        if Fr(Qi(a, U), 3*D*E) < beta: return False
    return True
# float data for witnesses
X = np.array([[p[0]/D/S3, p[1]/D, p[2]/D, p[3]/D] for p in pts])
fn = f'{_paths_os.path.join(_paths_tmp(), "")}{os.path.basename(pref)}_exact.pts'; ft.write_pts(fn, X)
eo = f'{_paths_os.path.join(_paths_tmp(), "")}{os.path.basename(pref)}_exact.edges'
subprocess.run([ft.BIN, 'pairs', fn, eo], check=True, stderr=subprocess.DEVNULL)
Ef = np.loadtxt(eo, ndmin=2)
edges = []; wit = {}; dropped = 0
BIN1 = ft.BIN
for (i, j, v, far) in Ef:
    i = int(i); j = int(j)
    d = tuple(pts[i][t]-pts[j][t] for t in range(4))
    if Qi(d, d) >= 3*D*D: edges.append((i, j)); continue
    # witness: run lensconf one-pair solve in float, scale, round, check exactly (both orientations)
    ok = False
    for (a_, b_) in ((i, j), (j, i)):
        out = subprocess.run([BIN1, 'one', fn, str(a_), str(b_)], capture_output=True, text=True).stdout.split()
        val = float(out[0]); u = np.array([float(t) for t in out[2:6]])
        if val > 1: continue
        for s in (1+1e-9, 1+1e-7, 1+1e-5):
            us = u*s; uxi = (S3*us[0], us[1], us[2], us[3])
            U = tuple(int(round(c*E)) for c in uxi)
            if check_u(pts[a_], pts[b_], U):
                ok = True; wit[f'{a_},{b_}'] = U; break
        if ok:
            edges.append((a_, b_)); break
    if not ok: dropped += 1
print('edges exact', len(edges), 'dropped', dropped, flush=True)
with open(pref+'.cnf', 'w') as f:
    v = lambda i, c: 5*i+c+1
    cl = [[v(i,c) for c in range(5)] for i in range(n)]
    for (i, j) in edges:
        for c in range(5): cl.append([-v(i,c), -v(j,c)])
    for k in range(3): cl.append([v(k,k)])
    f.write(f'p cnf {5*n} {len(cl)}\n')
    for c in cl: f.write(' '.join(map(str, c))+' 0\n')
json.dump({'D': D, 'E': E, 'xi': 'xi = (sqrt3*x1, x2, x3, x4); <a,b> = a1 b1/3 + a2b2 + a3b3 + a4b4',
           'points_xiD': pts, 'edges': edges, 'witnesses_xiE': wit}, open(pref+'.json', 'w'))
print('wrote', pref+'.cnf', pref+'.json')
