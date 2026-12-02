#!/usr/bin/env python3
"""cex4: continuum 'partial corner stars' adversary for UB at r > 1/3 (contact-free UB, M3 test), on given exact contacts.
For each contact p_a its partner cap S_a = {y : |y - p_a| = 1, |y| <= R, |y - p_b| <= 1 for all b} (3-dim; rim on the circumsphere)
is sampled densely and cut into NP patches (atoms).  Choose atoms with all cross distances <= 1 maximising E_1 = expected number of
closed cells (Haar central simplex fan) holding a pair (p_a, y), y in a chosen atom of S_a (plus contact pairs at distance exactly 1);
greedy + restarts + swap local search on NTR training fans; fresh E on NFR fans.  Rim-biased sampling (radius near R).
Usage: atoms5.py CONTACTS.json NPTS NP NTR NFR SEED OUT      (CONTACTS.json: low5 exact format, keys R and contacts)"""
import sys, json, time, os, numpy as np
from fractions import Fraction as Fr
f, NPTS, NP, NTR, NFR, SEED, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
D = json.load(open(f)); r_ = float(Fr(D['R'])); R = np.sqrt(r_); CT = np.array([[float(Fr(t)) for t in p] for p in D['contacts']]); nC = len(CT)
rng = np.random.default_rng(SEED); t0 = time.time(); th = 2 * np.arcsin(1 / (2 * R))
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def haar():
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))
def d2(P, Q): return np.maximum((P * P).sum(1)[:, None] + (Q * Q).sum(1)[None] - 2 * P @ Q.T, 0)
blocks = []
for a in range(nC):
    got = []; n = 0; tries = 0
    while n < NPTS and tries < 300:
        tries += 1
        U = -CT[a] / R + 0.8 * rng.normal(size=(20000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Y = CT[a] + U
        ok = ((Y * Y).sum(1) <= r_ + 1e-12) & (d2(Y, CT) <= 1 + 1e-12).all(1)
        # bias toward the rim: keep with prob increasing in |y|
        keep = ok & (rng.uniform(size=len(Y)) < np.exp(-((R - np.linalg.norm(Y, axis=1)) / 0.02)))
        got.append(Y[keep]); n += keep.sum()
    Y = np.vstack(got)[:NPTS]; Uu = (Y - CT[a])
    C = Uu[rng.choice(len(Uu), NP, replace=False)]
    for _ in range(20):
        lab = np.argmax(Uu @ C.T, 1); C = np.array([Uu[lab == j].mean(0) if (lab == j).any() else C[j] for j in range(NP)]); C /= np.linalg.norm(C, axis=1, keepdims=True)
    lab = np.argmax(Uu @ C.T, 1); blocks.append((a, Y, lab))
    print('contact', a, 'partner samples', len(Y), 'radius range %.4f-%.4f' % (np.linalg.norm(Y, axis=1).min(), np.linalg.norm(Y, axis=1).max()), flush=True)
atoms = []; pts = []; own = []
for b, (a, Y, lab) in enumerate(blocks):
    for j in range(NP):
        idx = np.flatnonzero(lab == j)
        if len(idx): atoms.append((b, a)); pts.append(Y[idx]); own.append(np.full(len(idx), len(atoms) - 1))
A_n = len(atoms); X = np.vstack(pts); own = np.concatenate(own); n2 = (X * X).sum(1)
comp = np.ones((A_n, A_n), bool)
for s0 in range(0, len(X), 400):
    Dm = n2[s0:s0 + 400, None] + n2[None] - 2 * X[s0:s0 + 400] @ X.T; ii, jj = np.nonzero(Dm > 1 + 1e-9); comp[own[ii + s0], own[jj]] = False
print('atoms', A_n, 'points', len(X), 'compat density %.3f' % comp.mean(), round(time.time() - t0, 1), flush=True)
cc_unit = [(i, j) for i in range(nC) for j in range(i + 1, nC) if abs(np.sum((CT[i] - CT[j]) ** 2) - 1) < 1e-12]
def events(nf):
    ev = []
    for fi in range(nf):
        U = V5 @ haar().T; cx = np.argmax(X @ U.T, 1); cc = np.argmax(CT @ U.T, 1)
        for b, (a, Y, lab) in enumerate(blocks):
            hit = np.flatnonzero((cx == cc[a]) & np.isin(own, [i for i in range(A_n) if atoms[i][1] == a]))
            for at in np.unique(own[hit]): ev.append((fi, cc[a], at))
        for i, j in cc_unit:
            if cc[i] == cc[j]: ev.append((fi, cc[i], -1))
    return np.unique(np.array(ev, dtype=np.int64).reshape(-1, 3), axis=0)
evT = events(NTR); print('train events', len(evT), round(time.time() - t0, 1), flush=True)
def E_of(sel, ev, nf):
    s = np.zeros(A_n + 1, bool); s[list(sel)] = True; s[-1] = True; ok = s[ev[:, 2]]
    return len(np.unique(ev[ok][:, :2], axis=0)) / nf
def refill(sel, rand=False):
    sel = list(sel)
    while True:
        cand = [i for i in range(A_n) if i not in sel and all(comp[i, j] for j in sel)]
        if not cand: return sel
        base = E_of(sel, evT, NTR); g = np.array([E_of(sel + [i], evT, NTR) - base for i in cand])
        if g.max() <= 0: return sel + [i for i in cand if all(comp[i, j] for j in sel)]
        o = np.argsort(-g); sel.append(cand[o[rng.integers(0, min(3, int((g > 0).sum())))] if rand else o[0]])
best, bestE = None, -1
for rep in range(int(os.environ.get('NR', '4'))):
    s_ = refill([], rep > 0); e_ = E_of(s_, evT, NTR); print('restart', rep, 'atoms', len(s_), 'train E %.4f' % e_, round(time.time() - t0, 1), flush=True)
    if e_ > bestE: best, bestE = s_, e_
cur, curE = best, bestE
for it in range(int(os.environ.get('SWAPS', '3'))):
    imp = (curE, None)
    for a_ in range(A_n):
        if a_ in cur: continue
        keep = [j for j in cur if comp[j, a_]]; s2 = refill(keep + [a_]); e2 = E_of(s2, evT, NTR)
        if e2 > imp[0] + 1e-9: imp = (e2, s2)
    if imp[1] is None: break
    cur, curE = imp[1], imp[0]; print('swap', it, 'train E %.4f' % curE, 'atoms', len(cur), round(time.time() - t0, 1), flush=True)
evF = events(NFR); EF = E_of(cur, evF, NFR)
per = {int(a): int(sum(1 for i in cur if atoms[i][1] == a)) for a in range(nC)}
res = dict(r=r_, theta=float(np.degrees(th)), atoms=A_n, chosen=len(cur), E_train=curE, E_fresh=EF, se=float(np.sqrt(EF / NFR)), per_contact=per, sec=round(time.time() - t0, 1))
print(json.dumps(res), flush=True); json.dump(res, open(OUT + '.json', 'w')); np.save(OUT + '_X.npy', np.vstack([CT] + [pts[i] for i in cur]))
