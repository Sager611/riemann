#!/usr/bin/env python3
"""cex4: structured E_1 maximiser along the Open3 row.  Building blocks (all on the circumsphere, R^2 = r, theta = theta_r):
  corner spheres S_k (points at angle theta from contact k; diametral to k) and cap spheres C_k (points at angle theta/2 from -k^;
  antipodal pairs diametral), k in {p, q, r}; at r = 1/3, S_k = C_k.  Each sphere is cut into NP patches (atoms; cap atoms come with
  their antipodal atom).  Choose atoms (contacts always present) with all cross distances <= 1 to maximise E_1 (training fans; T = 1
  pairs: (k, S_k) and antipodal pairs of C_k), greedy + 1-swap local search; report fresh E_1 of the result and of X_0(r).
Usage: atoms_search.py r NPTS NP NTRAIN NFRESH SEED OUT"""
import sys, json, time, numpy as np
r_, NPTS, NP, NTR, NFR, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(SEED); R = np.sqrt(r_); th = 2 * np.arcsin(1 / (2 * R)); t0 = time.time()
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def haar():
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]; Kh = CT / R
def sphere(center, rad, n):
    """points at angle rad from unit 'center' (on radius-R sphere), returned with antipodal structure: rows i and i + n//2 antipodal."""
    E = rng.normal(size=(n // 2, 4)); E -= (E @ center)[:, None] * center; E /= np.linalg.norm(E, axis=1, keepdims=True); E = np.vstack([E, -E])
    return R * (np.cos(rad) * center + np.sin(rad) * E), E
def patches(E, n):
    """cluster unit tangent dirs E (antipodally paired) into n atoms (n even): k-means on the first half, mirrored."""
    h = len(E) // 2; A = E[:h]; C = A[rng.choice(h, n // 2, replace=False)]
    for _ in range(15):
        lab = np.argmax(A @ C.T, 1); C = np.array([A[lab == j].mean(0) if (lab == j).any() else C[j] for j in range(n // 2)]); C /= np.linalg.norm(C, axis=1, keepdims=True)
    lab = np.argmax(A @ C.T, 1); return np.concatenate([lab, lab + n // 2])
blocks = []   # (kind, k, points, atom labels)
same = abs(r_ - 1 / 3) < 1e-12
for k in range(3):
    P, E = sphere(-Kh[k], np.pi - th, NPTS); blocks.append(('S', k, P, patches(E, NP)))
    if not same:
        P, E = sphere(-Kh[k], th / 2, NPTS); blocks.append(('C', k, P, patches(E, NP)))
# atoms
atoms = []; pts = []; owner = []
for b, (kind, k, P, lab) in enumerate(blocks):
    for a in range(NP):
        idx = np.flatnonzero(lab == a); atoms.append((b, a)); pts.append(P[idx]); owner.append(np.full(len(idx), len(atoms) - 1))
A_n = len(atoms); X = np.vstack(pts); own = np.concatenate(owner)
def anti(i):  # antipodal atom within the same block
    b, a = atoms[i]; return i - a + ((a + NP // 2) % NP)
# atom compatibility (all cross distances <= 1)
n2 = (X * X).sum(1); comp = np.ones((A_n, A_n), bool)
for s0 in range(0, len(X), 400):
    D2 = n2[s0:s0 + 400, None] + n2[None] - 2 * X[s0:s0 + 400] @ X.T
    ii, jj = np.nonzero(D2 > 1 + 1e-9); comp[own[ii + s0], own[jj]] = False
del D2
print('atoms', A_n, 'points', len(X), 'compat density %.3f' % comp.mean(), flush=True)
# events per fan: (fan, cell, atom1, atom2)  [atom2 = atom1 for corner events]
def events(nf):
    ev = []; out = []
    for f in range(nf):
        if len(ev) > 200000: out.append(np.unique(np.array(ev, dtype=np.int32).reshape(-1, 4), axis=0)); ev = []
        U = V5 @ haar().T; cx = np.argmax(X @ U.T, 1); cc = np.argmax(CT @ U.T, 1)
        for b, (kind, k, P, lab) in enumerate(blocks):
            base = sum(NP for _ in range(b)); sl = np.flatnonzero((own >= base) & (own < base + NP))
            if kind == 'S':
                hit = sl[cx[sl] == cc[k]]
                for at in np.unique(own[hit]): ev.append((f, cc[k], at, at))
            if kind == 'C' or (kind == 'S' and same):
                h = len(sl) // 2; i1 = sl[:h]; i2 = sl[h:]
                m = cx[i1] == cx[i2]
                for x1, x2 in zip(i1[m], i2[m]): ev.append((f, cx[x1], own[x1], own[x2]))
    out.append(np.array(ev, dtype=np.int32).reshape(-1, 4)); return np.unique(np.vstack(out), axis=0)
evT = events(NTR); print('train events', len(evT), round(time.time() - t0, 1), flush=True)
def E_of(sel, ev, nf):
    s = np.zeros(A_n, bool); s[list(sel)] = True; ok = s[ev[:, 2]] & s[ev[:, 3]]
    return len(np.unique(ev[ok][:, :2], axis=0)) / nf
NR = int(__import__('os').environ.get('NR', '1'))
def greedy(rand):
  sel = []
  if rand:   # seed with two compatible atoms from DIFFERENT contacts' blocks (tests mixed structures)
    for _ in range(200):
        i, j = rng.integers(0, A_n, 2)
        if blocks[atoms[i][0]][1] != blocks[atoms[j][0]][1] and comp[i, j]:
            sel = [int(i), int(j)]; break
  while True:
    cand = [i for i in range(A_n) if i not in sel and all(comp[i, j] for j in sel)]
    if not cand: break
    base = E_of(sel, evT, NTR); gains = []
    for i in cand:
        g = E_of(sel + [i] + ([anti(i)] if anti(i) in cand and comp[i, anti(i)] else []), evT, NTR) - base
        gains.append(g)
    gains = np.array(gains)
    if gains.max() <= 0: break
    order = np.argsort(-gains); pick = order[rng.integers(0, min(3, int((gains > 0).sum())))] if rand else order[0]
    i = cand[pick]; sel.append(i)
    if anti(i) not in sel and all(comp[anti(i), j] for j in sel): sel.append(anti(i))
  for i in range(A_n):
    if i not in sel and all(comp[i, j] for j in sel): sel.append(i)
  return sel
best_sel, best_E = None, -1
for rep in range(NR):
    s_ = greedy(rep > 0); e_ = E_of(s_, evT, NTR)
    print('restart', rep, 'atoms', len(s_), 'train E %.4f' % e_, round(time.time() - t0, 1), flush=True)
    if e_ > best_E: best_sel, best_E = s_, e_
sel = best_sel
def refill(sel):
    sel = list(sel)
    while True:
        cand = [i for i in range(A_n) if i not in sel and all(comp[i, j] for j in sel)]
        if not cand: return sel
        base = E_of(sel, evT, NTR); g = np.array([E_of(sel + [i], evT, NTR) - base for i in cand])
        if g.max() <= 0:
            return sel + [i for i in cand if all(comp[i, j] for j in sel)]
        sel.append(cand[int(np.argmax(g))])
if __import__('os').environ.get('SWAP') == '1':   # swap local search around the best selection: force in a foreign atom (+ antipode)
    cur, curE = list(sel), E_of(sel, evT, NTR); improved = True; it = 0
    while improved and it < 20:
        improved = False; it += 1; best = (curE, None)
        for a in range(A_n):
            if a in cur: continue
            force = [a] + ([anti(a)] if comp[a, anti(a)] else [])
            keep = [j for j in cur if all(comp[j, f] for f in force)]
            s2 = refill(keep + force); e2 = E_of(s2, evT, NTR)
            if e2 > best[0] + 1e-9: best = (e2, s2)
        if best[1] is not None: cur, curE = best[1], best[0]; improved = True
        print('swap iter', it, 'train E %.4f' % curE, 'atoms', len(cur), round(time.time() - t0, 1), flush=True)
    sel = cur
evF = events(NFR)
x0 = [i for i, (b, a) in enumerate(atoms) if blocks[b][1] == 0 and (blocks[b][0] == 'S' or True) and (same or blocks[b][0] in 'SC')]
x0 = [i for i in x0 if blocks[atoms[i][0]][1] == 0]
res = dict(r=r_, theta=float(np.degrees(th)), atoms=A_n, chosen=len(sel), E_fresh=E_of(sel, evF, NFR), E_X0_fresh=E_of(x0, evF, NFR),
           blocks_used={'%s%d' % (blocks[b][0], blocks[b][1]): int(sum(1 for i in sel if atoms[i][0] == b)) for b in range(len(blocks))}, sec=round(time.time() - t0, 1))
print(json.dumps(res), flush=True); json.dump(res, open(OUT + '.json', 'w')); np.save(OUT + '_X.npy', np.vstack([CT] + [pts[i] for i in sel]))
