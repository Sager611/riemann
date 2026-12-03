r"""rq_adv.py - greedy adversary against Claim ILQ (Rules A, B of PATCH.md §3): adds admissible points to X (start: contacts [+ START])
so as to invalidate as many (rotation, labelling, colour) choices as possible; validity is monotone (only class 5 can get an edge).
Choices: phi grid (STEP deg) x 6 labellings x (12 rule-A pairs + 24 rule-B triples).  Candidate pool per step: NC points from
contact-star slabs (far and near), poles, perturbations of current points, uniform points of Omega_3; all admissible.
Usage: rq_adv.py T BETA STEP NC STEPS SEED [START.npy]  -> out/rqadv_T{T}_b{BETA}_s{SEED}.npy (+ final report)"""
import sys, itertools, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
T, BETA, STEP, NC, NSTEP, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
START = sys.argv[7] if len(sys.argv) > 7 else None
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]; T2 = T * T - 1e-12
OUT = f'Borsuk/agents/open3b/out/rqadv_T{T}_b{BETA}_s{SEED}.npy'
PHIS = np.arange(0, 90, STEP)
ch = []                                                     # (phi index, pc[0..2])
for a, phi in enumerate(PHIS):
    for lab in itertools.permutations(range(3)):
        for j, jp in itertools.permutations(range(4), 2):
            pc = [0, 0, 0]; pc[lab[0]] = j; pc[lab[1]] = jp; pc[lab[2]] = 4; ch.append((a, pc))
        for cj in itertools.permutations(range(4), 3):
            pc = [0, 0, 0]
            for t in range(3): pc[lab[t]] = cj[t]
            ch.append((a, pc))
CH_A = np.array([c[0] for c in ch]); CH_PC = np.array([c[1] for c in ch]); NCH = len(ch)
Am = np.vstack([P.T[:2], np.ones(3)])                        # barycentric from W = (x1, x2)
def feats(x):
    b = x[2:]; far = np.linalg.norm(b) >= BETA
    mu = np.linalg.solve(Am, np.r_[x[:2], 1.0]); part = int(np.argmax(mu))
    ang = np.degrees(np.arctan2(b[1], b[0])) % 360; q = (((ang - PHIS) % 360) // 90).astype(int)
    return far, part, q
X = list(P); F = []; PART = []; Q = []
for x in X:
    f, p, q = feats(x); F.append(f); PART.append(p); Q.append(q)
valid = np.ones(NCH, bool); C5 = np.stack([CH_PC[:, PART[k]] == 4 for k in range(3)], 1)
def add_point(x, commit):
    """returns 10^4 * (#valid choices x would invalidate) + (growth of class 5 over valid choices); commits if asked"""
    global C5, valid, X, F, PART, Q
    Xa = np.array(X); a = ((Xa - x) ** 2).sum(1) >= T2
    f, p, q = feats(x); Fa = np.array(F); Pa = np.array(PART); Qa = np.array(Q)          # Qa: (n, nphi)
    v = np.flatnonzero(valid); C5v = C5[v]; pcv = CH_PC[v]; av = CH_A[v]
    if f:
        nearadj = np.array([np.any(a & ~Fa & (Pa == k)) for k in range(3)])
        inC5 = np.zeros(len(v), bool)
        for k in range(3):
            if nearadj[k]: inC5 |= pcv[:, k] == q[av]
        bad = inC5 & (C5v & a[None]).any(1)
        newcol_x = inC5; Mnew = None; growth = int(inC5.sum())
    else:
        col = pcv[:, p]; inC5 = col == 4
        bad = inC5 & (C5v & a[None]).any(1)
        Mnew = (Fa & a)[None] & (Qa[:, av].T == col[:, None]) & ~C5v & ~inC5[:, None]
        rows = np.flatnonzero(Mnew.any(1))
        if len(rows):
            Adj = ((Xa[:, None] - Xa[None]) ** 2).sum(-1) >= T2
            M = Mnew[rows]; U = C5v[rows] | M
            bad[rows] |= ((M.astype(np.float32) @ Adj.astype(np.float32)) * U).sum(1) > 0
        newcol_x = inC5; growth = int(inC5.sum() + Mnew.sum())
    if commit:
        X.append(x); F.append(f); PART.append(p); Q.append(q)
        C5 = np.hstack([C5, np.zeros((NCH, 1), bool)]); C5[v, -1] = newcol_x
        if Mnew is not None: C5[v, :-1] |= Mnew
        valid[v[bad]] = False
    return 10 ** 4 * int(bad.sum()) + growth
if START:
    for x in np.load(START)[3:, :4]:
        if all(((np.array(X) - x) ** 2).sum(1) <= 1 + 1e-12): add_point(x, True)
def in_omega(Y): return (np.sum(Y * Y, 1) <= R * R) & np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1, 1)
def pool():
    Xa = np.array(X); out = []
    # contact-star points (distance in [T, 1] from a contact), random b
    k = rng.integers(3, size=NC); u = rng.normal(size=(NC, 4)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    s = rng.uniform(T, 1, NC); Y = P[k] + s[:, None] * u; out.append(Y)
    # perturbations of current points
    i = rng.integers(len(Xa), size=NC); out.append(Xa[i] + rng.normal(scale=rng.choice([0.01, 0.05, 0.15], NC)[:, None], size=(NC, 4)))
    # uniform in the ball
    g = rng.normal(size=(NC, 4)); g /= np.linalg.norm(g, axis=1, keepdims=True); out.append(g * R * rng.uniform(0, 1, NC)[:, None] ** 0.25)
    # poles-ish: W small, |b| large
    th = rng.uniform(0, 2 * np.pi, NC); rr = rng.uniform(0.3, R, NC); w = rng.normal(scale=0.15, size=(NC, 2))
    out.append(np.c_[w, rr * np.cos(th), rr * np.sin(th)])
    Y = np.vstack(out); Y = Y[in_omega(Y)]
    Y = Y[np.all(((Y[:, None] - Xa[None]) ** 2).sum(-1) <= 1, 1)]
    return Y
t0 = time.time(); stall = 0
for step in range(NSTEP):
    Y = pool()
    if len(Y) == 0: stall += 1; continue
    sc = np.array([add_point(y, False) for y in Y])
    best = int(np.argmax(sc))
    if sc[best] < 10 ** 4 and rng.random() < 0.0: pass
    if sc[best] == 0:
        stall += 1
        if stall >= 40: break
        continue
    stall = 0; add_point(Y[best], True)
    if step % 10 == 0 or valid.sum() == 0:
        print(f'step {step}: n {len(X)}, valid choices {valid.sum()}/{NCH} ({valid.mean():.4f}), phis alive {len(set(CH_A[valid]))}/{len(PHIS)}, {time.time() - t0:.0f}s', flush=True)
        np.save(OUT, np.array(X))
    if valid.sum() == 0: break
np.save(OUT, np.array(X))
print(f'FINAL n {len(X)}, valid {valid.sum()}/{NCH}, phis alive {len(set(CH_A[valid]))}, saved {OUT}', flush=True)
