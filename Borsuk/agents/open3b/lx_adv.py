r"""lx_adv.py - CEGAR adversary for robust Lemma X with far points (far-only Theorem R, rule A; PATCH.md §4).
Choice = (ordered contacts p != q, rotation phi on a grid, quarter colours j != j').  It is BLOCKED if some edge (|y - z| >= T) joins
S_p ∩ Q_j and S_q ∩ Q_j', where S_v = far points (|b| >= beta) T-far from contact v.  Loop: pick an unblocked choice, solve (SLSQP,
multistart) for a pair y, z blocking it (b-angles inside the quarters with margin M deg), admissible with the current set; add it.
Usage: lx_adv.py T beta STEP M ITERS SEED [START.npy] -> out/lxadv_T{T}_b{beta}_s{SEED}.npy"""
import sys, itertools, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, BETA, STEP, M, ITERS, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
START = sys.argv[7] if len(sys.argv) > 7 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T
OUT = f'Borsuk/agents/open3b/out/lxadv_T{T}_b{BETA}_s{SEED}.npy'
PHIS = np.arange(0, 90, STEP)
CH = [(p, q, a, j, jp) for p, q in itertools.permutations(range(3), 2) for a in range(len(PHIS)) for j, jp in itertools.permutations(range(4), 2)]
X = [x for x in P]
if START is not None: X += [x for x in np.load(START)[3:, :4]]
def blocked_mask(Xa):
    n = len(Xa); b = Xa[:, 2:]; bn = np.linalg.norm(b, axis=1); ang = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    far = bn >= BETA; far[:3] = False
    D2 = ((Xa[:, None] - Xa[None]) ** 2).sum(-1); adj = D2 >= T2 - 1e-12
    S = [far & adj[:, k] for k in range(3)]
    blk = np.zeros(len(CH), bool)
    for a, phi in enumerate(PHIS):
        q = (((ang - phi) % 360) // 90).astype(int)
        for p, qq in itertools.permutations(range(3), 2):
            A_ = adj[np.ix_(S[p], S[qq])]
            if not A_.any(): continue
            qa, qb = q[S[p]], q[S[qq]]
            I, J = np.nonzero(A_)
            for j, jp in set(zip(qa[I].tolist(), qb[J].tolist())):
                if j != jp: blk[CH.index((p, qq, a, j, jp))] = True
    return blk
def solve_pair(p, q, phi, j, jp, Xa):
    lo1, hi1 = np.radians(phi + 90 * j + M), np.radians(phi + 90 * (j + 1) - M)
    lo2, hi2 = np.radians(phi + 90 * jp + M), np.radians(phi + 90 * (jp + 1) - M)
    c1, w1 = (lo1 + hi1) / 2, (hi1 - lo1) / 2; c2, w2 = (lo2 + hi2) / 2, (hi2 - lo2) / 2
    def cons(z):
        y, w, t = z[:4], z[4:8], z[8]
        out = [R * R - y @ y - t, R * R - w @ w - t,
               ((y - P[p]) ** 2).sum() - T2 - t, ((w - P[q]) ** 2).sum() - T2 - t,
               y[2:] @ y[2:] - BETA ** 2 - t, w[2:] @ w[2:] - BETA ** 2 - t,
               ((y - w) ** 2).sum() - T2 - t, 1 - ((y - w) ** 2).sum() - t,
               np.cos(np.arctan2(y[3], y[2]) - c1) - np.cos(w1) - t, np.cos(np.arctan2(w[3], w[2]) - c2) - np.cos(w2) - t]
        out += list(1 - ((Xa - y) ** 2).sum(1) - t) + list(1 - ((Xa - w) ** 2).sum(1) - t)
        return np.array(out)
    best = (-1, None)
    for s in range(6):
        y0 = np.r_[-P[p][:2] * 0.4 + rng.normal(scale=0.08, size=2), 0.35 * np.cos(c1), 0.35 * np.sin(c1)]
        w0 = np.r_[-P[q][:2] * 0.4 + rng.normal(scale=0.08, size=2), 0.35 * np.cos(c2), 0.35 * np.sin(c2)]
        r = minimize(lambda z: -z[8], np.r_[y0, w0, -0.3], constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', options={'maxiter': 400, 'ftol': 1e-12})
        if r.x[8] > best[0] and cons(r.x).min() >= -1e-12: best = (r.x[8], r.x)
    return best
t0 = time.time(); fails = 0
blk = blocked_mask(np.array(X))
for it in range(ITERS):
    open_ = np.flatnonzero(~blk)
    if len(open_) == 0: print(f'ALL {len(CH)} CHOICES BLOCKED at n {len(X)}', flush=True); break
    c = CH[rng.choice(open_)]
    t, z = solve_pair(c[0], c[1], PHIS[c[2]], c[3], c[4], np.array(X))
    if t is None or t < 1e-7:
        fails += 1
        if fails % 20 == 0: print(f'  it {it}: {fails} failed pair solves; open {len(open_)}', flush=True)
        if fails >= 400: break
        continue
    X += [z[:4], z[4:8]]; blk = blocked_mask(np.array(X))
    if it % 5 == 0: print(f'it {it}: n {len(X)}, blocked {blk.sum()}/{len(CH)} ({blk.mean():.3f}), slack {t:.2e}, fails {fails}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, np.array(X))
np.save(OUT, np.array(X))
Xa = np.array(X); print('final diameter', np.sqrt(((Xa[:, None] - Xa[None]) ** 2).sum(-1).max()))
blk = blocked_mask(np.array(X))
per = {pq: blk[[i for i, c in enumerate(CH) if c[:2] == pq]].mean() for pq in itertools.permutations(range(3), 2)}
print(f'FINAL n {len(X)}: blocked {blk.sum()}/{len(CH)}; per ordered pair {[(k, round(v, 3)) for k, v in per.items()]}; saved {OUT}', flush=True)
