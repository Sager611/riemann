#!/usr/bin/env python3
"""cex4 (cap's request, SPHERICAL.md §10): can unions of partial plane-stars with INTERMEDIATE offsets beat the contact star at r = 1/3?
Family (q, φ): pairs s_w = cos(60−φ) q + sin(60−φ) w, t_w = cos(60+φ) q − sin(60+φ) w (w ⊥ q unit), on S(0, R), exact 120° (= distance 1).
Candidate families: focal q ∈ {±p̂_k} ∪ NRAND random directions, φ ∈ PHIS; each family's w-sphere is cut into NP patches (atoms); atoms
of the same or different families must be compatible (all cross angles <= 120°); the equilateral contacts are fixed points (pairs
incompatible with them are dropped).  E_1 on Haar fans (cells holding a chosen pair, plus contact pairs); greedy + restarts + swaps;
the contact star X_0 (q = p̂, φ = 60 all w; q = −p̂, φ = 0 all w) is in the pool and its E is reported for comparison.
Usage: plane_atoms.py NRAND NPAIR NP NTR NFR SEED OUT [PHIS comma list]"""
import sys, os, json, time, itertools, numpy as np
NRAND, NPAIR, NP, NTR, NFR, SEED, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
PHIS = [float(x) for x in sys.argv[8].split(',')] if len(sys.argv) > 8 else [0, 15, 30, 45, 60]
rng = np.random.default_rng(SEED); t0 = time.time(); R = 1 / np.sqrt(3)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
def haar():
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
foc = [PH[k] for k in range(3)] + [-PH[k] for k in range(3)]
for _ in range(NRAND):
    v = rng.normal(size=4); foc.append(v / np.linalg.norm(v))
fams = []   # (q index, phi, S, T, lab)
for qi, q in enumerate(foc):
    for ph in PHIS:
        a, b = np.radians(60 - ph), np.radians(60 + ph)
        W = rng.normal(size=(NPAIR, 4)); W -= (W @ q)[:, None] * q; W /= np.linalg.norm(W, axis=1, keepdims=True)
        S = R * (np.cos(a) * q + np.sin(a) * W); T = R * (np.cos(b) * q - np.sin(b) * W)
        ok = ((S @ CT.T) / (R * R) >= -0.5 - 1e-12).all(1) & ((T @ CT.T) / (R * R) >= -0.5 - 1e-12).all(1)
        if ph == 60: ok = (T @ CT.T / (R * R) >= -0.5 - 1e-12).all(1) & (q @ PH.T >= -0.5 - 1e-12).all()
        S, T, W = S[ok], T[ok], W[ok]
        if len(W) < NP: continue
        C = W[rng.choice(len(W), NP, replace=False)]
        for _ in range(10):
            lab = np.argmax(W @ C.T, 1); C = np.array([W[lab == j].mean(0) if (lab == j).any() else C[j] for j in range(NP)]); C /= np.linalg.norm(C, axis=1, keepdims=True) + 1e-12
        fams.append((qi, ph, S, T, np.argmax(W @ C.T, 1)))
atoms = []; AS = []; AT = []
for fi, (qi, ph, S, T, lab) in enumerate(fams):
    for j in range(NP):
        idx = np.flatnonzero(lab == j)
        if len(idx): atoms.append((fi, qi, ph)); AS.append(S[idx]); AT.append(T[idx])
A_n = len(atoms); P = [np.vstack([AS[i], AT[i]]) for i in range(A_n)]
own = np.concatenate([np.full(len(P[i]), i) for i in range(A_n)]); X = np.vstack(P)
comp = np.ones((A_n, A_n), bool); n2 = (X * X).sum(1)
for s0 in range(0, len(X), 500):
    D = n2[s0:s0 + 500, None] + n2[None] - 2 * X[s0:s0 + 500] @ X.T; ii, jj = np.nonzero(D > 1 + 1e-9); comp[own[ii + s0], own[jj]] = False
print('families', len(fams), 'atoms', A_n, 'points', len(X), 'compat density %.3f' % comp.mean(), round(time.time() - t0, 1), flush=True)
SX = np.vstack(AS); TX = np.vstack(AT); pown = np.concatenate([np.full(len(AS[i]), i) for i in range(A_n)])
def events(nf):
    ev = []
    for f in range(nf):
        U = V5 @ haar().T; cs = np.argmax(SX @ U.T, 1); ct = np.argmax(TX @ U.T, 1); m = cs == ct
        for c_, a_ in set(zip(cs[m].tolist(), pown[m].tolist())): ev.append((f, c_, a_))
        cc = np.argmax(CT @ U.T, 1)
        for i in range(3):
            for j in range(i + 1, 3):
                if cc[i] == cc[j]: ev.append((f, cc[i], -1))
    return np.unique(np.array(ev, dtype=np.int64).reshape(-1, 3), axis=0)
evT = events(NTR); print('train events', len(evT), round(time.time() - t0, 1), flush=True)
def E_of(sel, ev, nf):
    s = np.zeros(A_n + 1, bool); s[list(sel)] = True; s[-1] = True; ok = s[ev[:, 2]]
    return len(np.unique(ev[ok][:, :2], axis=0)) / nf
def refill(sel, rand=False):
    sel = list(sel)
    while True:
        cand = [i for i in range(A_n) if i not in sel and (comp[i, sel].all() if sel else True)]
        if not cand: return sel
        base = E_of(sel, evT, NTR); g = np.array([E_of(sel + [i], evT, NTR) - base for i in cand])
        if g.max() <= 0: return sel + [i for i in cand if (comp[i, sel].all() if sel else True)]
        o = np.argsort(-g); sel.append(cand[o[rng.integers(0, min(3, int((g > 0).sum())))] if rand else o[0]])
star = [i for i, (fi, qi, ph) in enumerate(atoms) if (qi == 0 and ph == 60) or (qi == 3 and ph == 0)]
star_ok = all(comp[i, star].all() for i in star)
best, bestE = refill(star) if star_ok else [], -1
bestE = E_of(best, evT, NTR) if best else -1
print('star atoms', len(star), 'compatible', star_ok, 'star+fill train E %.4f' % bestE, flush=True)
for rep in range(int(os.environ.get('NR', '6'))):
    seed_sel = []
    if rep > 0:
        i0 = int(rng.integers(0, A_n)); seed_sel = [i0]
    s_ = refill(seed_sel, rep > 1); e_ = E_of(s_, evT, NTR)
    print('restart', rep, 'atoms', len(s_), 'train E %.4f' % e_, 'offsets', sorted(set(atoms[i][2] for i in s_)), round(time.time() - t0, 1), flush=True)
    if e_ > bestE: best, bestE = s_, e_
cur, curE = best, bestE
for it in range(int(os.environ.get('SWAPS', '3'))):
    imp = (curE, None)
    for a_ in range(A_n):
        if a_ in cur: continue
        keep = [j for j in cur if comp[j, a_]]; s2 = refill(keep + [a_]); e2 = E_of(s2, evT, NTR)
        if e2 > imp[0] + 1e-9: imp = (e2, s2)
    if imp[1] is None: break
    cur, curE = imp[1], imp[0]; print('swap', it, 'train E %.4f' % curE, round(time.time() - t0, 1), flush=True)
evF = events(NFR); EF = E_of(cur, evF, NFR); ES = E_of(star, evF, NFR) if star_ok else None
res = dict(E_fresh=EF, se=float(np.sqrt(EF / NFR)), E_star_fresh=ES, atoms=len(cur), families=sorted(set((atoms[i][1], atoms[i][2]) for i in cur)), sec=round(time.time() - t0, 1))
print(json.dumps(res), flush=True); json.dump(res, open(OUT + '.json', 'w'))
