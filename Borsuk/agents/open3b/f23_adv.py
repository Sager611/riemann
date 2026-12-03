r"""f23_adv.py - CEGAR adversary against F23 (F23.md) with EXACT witnessed cells.  State: admissible X (contacts + points).
cell(y) = unit directions y - z over unit partners z (|y - z| = 1 within 1e-9) plus y/R if |y| = R.  Choice = (k0, phi on a grid).
Blocked iff some cell misfits every O-set.  Step: pick an unblocked choice; SLSQP-place a gadget = sphere point y (|y| = R) with M new
unit partners z_i (|y - z_i| = 1, z_i in Omega_3), all within distance 1 of X and of each other, maximising the misfit depth of cell(y)
(its partners in X count too).  Add if depth > 0.  Usage: f23_adv.py STEP M ITERS SEED [START.npy]"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
src = open('Borsuk/agents/open3b/f23.py').read().split('# test bodies')[0].replace('STEP, NA = float(sys.argv[1]), int(sys.argv[2])', 'STEP = 0; NA = 0')
exec(src)
STEP, M, ITERS, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(SEED)
X = [p for p in P]
if len(sys.argv) > 5: X += [x for x in np.load(sys.argv[5])[3:, :4]]
PHIS = np.arange(0, 120, STEP); CH = [(k0, a) for k0 in range(3) for a in range(len(PHIS))]
FR = {(k0, a): (lambda V: (V, caps_for(V, k0), make_pn(V)))(frame23(k0, PHIS[a])) for k0, a in CH}
def cells_of(Xa):
    sq = (Xa * Xa).sum(1); out = []
    for i in range(len(Xa)):
        d2 = ((Xa - Xa[i]) ** 2).sum(1); dirs = [Xa[i] - Xa[j] for j in np.flatnonzero(np.abs(d2 - 1) < 1e-9)]
        if abs(np.sqrt(sq[i]) - R) < 1e-9: dirs.append(Xa[i] / R)
        if dirs: out.append(np.array(dirs) / np.linalg.norm(dirs, axis=1, keepdims=True))
    return out
def slacks(U, ch):
    V, caps, pn = FR[ch]
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(U, k), 0, 1))) for k in range(5)], 1)
    for k, (cc, rho) in enumerate(caps):
        if rho > 0: sl[:, k] = np.maximum(sl[:, k], rho - np.degrees(np.arccos(np.clip(U @ PH[cc], -1, 1))))
    return sl                                     # (len(U), 5): >= 0 means direction u lies in O_k
def misfit(U, ch): return float(-(slacks(U, ch).min(0).max()))       # > 0: no O_k contains all of U
def blocked_all(Xa):
    cs = cells_of(Xa); blk = np.zeros(len(CH), bool)
    for t, ch in enumerate(CH): blk[t] = any(misfit(c, ch) > 0 for c in cs)
    return blk
def gadget(ch, Xa):
    nv = 4 * (1 + M)
    def unpack(z): return z[:4], z[4:nv].reshape(M, 4), z[nv]
    def cons(z):
        y, Z, t = unpack(z); out = [y @ y - R * R, R * R - y @ y]
        for zi in Z:
            out += [((y - zi) ** 2).sum() - 1, 1 - ((y - zi) ** 2).sum(), R * R - zi @ zi] + list(1 - ((zi[None] - P) ** 2).sum(1))
            out += list(1 - ((Xa - zi) ** 2).sum(1) - 1e-7)
        out += list(1 - ((Xa - y) ** 2).sum(1) - 1e-7)
        for a in range(M):
            for b in range(a + 1, M): out.append(1 - ((Z[a] - Z[b]) ** 2).sum())
        U = [y - zi for zi in Z] + [y / R] + [y - x for x in Xa[np.abs(((Xa - y) ** 2).sum(1) - 1) < 1e-6]]
        U = np.array(U); U /= np.linalg.norm(U, axis=1, keepdims=True)
        sl = slacks(U, ch)                                                    # misfit >= t  <=>  for every k some u has slack <= -t
        sm = -0.5 * np.log(np.exp(-sl / 0.5).sum(0))                          # smooth min over directions (deg)
        out += list(-sm - t)
        return np.array(out)
    best = (-1, None)
    for s in range(8):
        y0 = rng.normal(size=4); y0 *= R / np.linalg.norm(y0)
        Z0 = []
        for i in range(M):
            u = rng.normal(size=4); u -= (u @ y0) / (y0 @ y0) * y0 * 0.3; u /= np.linalg.norm(u); Z0.append(y0 - u)
        z0 = np.r_[y0, np.array(Z0).ravel(), 0.0]
        r = minimize(lambda z: -z[-1], z0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        c = cons(r.x)
        if c[:-5].min() >= -1e-9 and r.x[-1] > best[0]: best = (r.x[-1], r.x)
    return best
t0 = time.time(); Xa = np.array(X); blk = blocked_all(Xa); fails = 0
print(f'start: n {len(Xa)}, blocked {blk.sum()}/{len(CH)}', flush=True)
for it in range(ITERS):
    open_ = np.flatnonzero(~blk)
    if len(open_) == 0: print('ALL CHOICES BLOCKED', flush=True); break
    ch = CH[rng.choice(open_)]; t, z = gadget(ch, Xa)
    if z is None or t <= 0.05: fails += 1
    else:
        y = z[:4]; Z = z[4:4 * (1 + M)].reshape(M, 4)
        Xn = np.vstack([Xa, y[None], Z])
        D2 = ((Xn[:, None] - Xn[None]) ** 2).sum(-1)
        if D2.max() <= 1 + 1e-9: Xa = Xn; blk = blocked_all(Xa)
        else: fails += 1
    if it % 5 == 0: print(f'it {it}: n {len(Xa)}, blocked per circle {[int(blk[k * len(PHIS):(k + 1) * len(PHIS)].sum()) for k in range(3)]}/{len(PHIS)}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(f'Borsuk/agents/open3b/out/f23adv_s{SEED}.npy', Xa)
print(f'FINAL n {len(Xa)}: blocked per circle {[int(blk[k * len(PHIS):(k + 1) * len(PHIS)].sum()) for k in range(3)]}/{len(PHIS)}', flush=True)
