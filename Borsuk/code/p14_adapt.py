# P14 rigorous prototype for ONE outer body: adaptive dyadic cells + point-level CSP (kissat), refined where the adversary's
# solution lies, until UNSAT.  Exact data: dyadic cell corners (<= 2^-20), fan apex/directions rounded to 2^-20, outer body
# Omega = B(0, sqrt(R2)) ∩ ⋂ B(Pt_i, sqrt(r2_i)) ∩ {x4 <= 1/2} with dyadic centres and rational radii^2 enclosing H(u).
# All box tests are exact in float64 (dyadic coordinates with few bits).  Soundness: a blocking X gives one cell pair per
# fan (cells containing its points) that satisfies every clause.
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, time, subprocess, os
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); fanfile = sys.argv[2]; maxit = int(sys.argv[3]); s0 = int(sys.argv[4])   # initial side 2^-s0
B = 20; q = lambda x: np.round(np.asarray(x, float) * 2 ** B) / 2 ** B
rho, P, cuts = body({'u': u})
R2 = float(np.ceil(rho * 2 ** 40 * (1 + 1e-12)) / 2 ** 40)
Pt = q(P); r2 = float(np.ceil((1 + 4 * 2 ** -B) ** 2 * 2 ** 40) / 2 ** 40)    # |P - Pt| <= 2^-B sqrt 4 = 2^(1-B): radius 1 + 2^(2-B) suffices
fans = np.load(fanfile); F = []
for z in fans:
    c = q(z[6:]); E = q(SIMP @ rot(z[:6]).T); F.append((c, E))
m = len(F)
def meets_omega(lo, hi):
    def mind2(lo, hi, p): g = np.maximum(0, np.maximum(lo - p, p - hi)); return (g * g).sum(-1)
    ok = (mind2(lo, hi, np.zeros(4)) <= R2) & (lo[:, 3] <= 0.5)
    for p in Pt: ok &= mind2(lo, hi, p) <= r2
    return ok
def cone_mask(lo, hi, c, E, j):   # cell may meet cone j: for every k, max over cell of <x - c, E_j - E_k> >= 0
    ok = np.ones(len(lo), bool)
    for k in range(5):
        if k == j: continue
        w = E[j] - E[k]; mx = np.where(w > 0, hi, lo) @ w - c @ w; ok &= mx >= 0
    return ok
# initial cells covering [-0.7, 0.7]^4 at side 2^-s0
side0 = 2.0 ** -s0; g = np.arange(-0.75, 0.75, side0); grid = np.stack(np.meshgrid(g, g, g, g, indexing='ij'), -1).reshape(-1, 4)
LO = grid; S_ = np.full(len(LO), side0); keep = meets_omega(LO, LO + side0); LO, S_ = LO[keep], S_[keep]
t0 = time.time()
for it in range(maxit):
    HI = LO + S_[:, None]; n = len(LO)
    # pairs per fan
    pairs = []
    for (c, E) in F:
        fp = []
        for j in range(5):
            idx = np.flatnonzero(cone_mask(LO, HI, c, E, j))
            A0, A1 = LO[idx], HI[idx]
            for i0 in range(0, len(idx), 80):
                a0, a1 = A0[i0:i0 + 80], A1[i0:i0 + 80]
                mx = np.maximum(np.abs(a1[:, None, :] - A0[None]), np.abs(A1[None] - a0[:, None, :])); mx = (mx * mx).sum(-1)
                aa, bb = np.nonzero(mx >= 1.0); sel = idx[i0 + aa] < idx[bb]
                fp.append(np.c_[idx[i0 + aa[sel]], idx[bb[sel]]])
        fp = np.concatenate(fp) if fp else np.zeros((0, 2), int); fp = np.unique(fp, axis=0); pairs.append(fp)
    if any(len(p) == 0 for p in pairs):
        print(json.dumps({'it': it, 'result': 'UNSAT (a fan has no zone pair)', 'cells': n})); break
    used = np.unique(np.concatenate([p.ravel() for p in pairs])); vid = -np.ones(n, np.int64); vid[used] = np.arange(len(used)); nU = len(used)
    fn = (_paths_os.path.join(_paths_tmp(), 'p14a_%d.cnf')) % os.getpid(); ncl = 0; nvar = nU
    with open(fn, 'w') as fh:
        fh.write('p cnf 0 0\n')
        U0, U1 = LO[used], HI[used]
        for i0 in range(0, nU, 80):
            gmin = np.maximum(0, np.maximum(U0[i0:i0 + 80, None, :] - U1[None], U0[None] - U1[i0:i0 + 80, None, :])); mn = (gmin * gmin).sum(-1)
            aa, bb = np.nonzero(mn > 1.0); sel = (i0 + aa) < bb
            if sel.any(): np.savetxt(fh, np.c_[-(i0 + aa[sel] + 1), -(bb[sel] + 1), np.zeros(int(sel.sum()), int)], fmt='%d'); ncl += int(sel.sum())
        for p in pairs:
            t = nvar + 1 + np.arange(len(p)); nvar += len(p); fh.write(' '.join(map(str, t)) + ' 0\n'); ncl += 1
            np.savetxt(fh, np.c_[-t, vid[p[:, 0]] + 1, np.zeros(len(p), int)], fmt='%d'); np.savetxt(fh, np.c_[-t, vid[p[:, 1]] + 1, np.zeros(len(p), int)], fmt='%d'); ncl += 2 * len(p)
    with open(fn) as fh: fh.readline(); rest = fh.read()
    with open(fn, 'w') as fh: fh.write('p cnf %d %d\n' % (nvar, ncl)); fh.write(rest)
    del rest
    r = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=3600)
    os.path.exists(fn) and os.remove(fn)
    if r.returncode == 20:
        print(json.dumps({'it': it, 'result': 'UNSAT', 'cells': n, 'zone_cells': nU, 'vars': nvar, 'clauses': ncl, 'min_side': float(S_.min()), 'sec': round(time.time() - t0)}), flush=True); break
    lits = set(int(x) for l in r.stdout.splitlines() if l.startswith('v') for x in l[1:].split() if int(x) > 0)
    # cells used by the chosen pair variables
    chosen = set(); off = nU
    for p in pairs:
        for k in range(len(p)):
            if off + k + 1 in lits: chosen.add(int(p[k, 0])); chosen.add(int(p[k, 1])); break
        off += len(p)
    ch = np.array(sorted(chosen)); print(json.dumps({'it': it, 'cells': n, 'zone_cells': nU, 'clauses': ncl, 'refine': len(ch), 'min_side': float(S_[ch].min()), 'sec': round(time.time() - t0)}), flush=True)
    # refine chosen cells into 16 children each
    newlo, newS = [], []
    for k in ch:
        h = S_[k] / 2
        for bits in range(16):
            off4 = np.array([(bits >> d) & 1 for d in range(4)]) * h; newlo.append(LO[k] + off4); newS.append(h)
    newlo = np.array(newlo); newS = np.array(newS); kk = meets_omega(newlo, newlo + newS[:, None])
    mask = np.ones(n, bool); mask[ch] = False
    LO = np.vstack([LO[mask], newlo[kk]]); S_ = np.r_[S_[mask], newS[kk]]
