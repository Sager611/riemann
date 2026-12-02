#!/usr/bin/env python3
"""cex4 (exact adversary of agent cap): multi-hub continuum adversary for E_1 at r <= 1/3.  X = contacts ∪ extra hubs ∪ chosen
partner patches.  Every hub h (contacts included) gets its partner cap S(h, 1) ∩ Ω (Ω = B(0,R) ∩ all B(hub, 1)), sampled with a
rim bias; hubs on the circumsphere get their rim sampled in exact antipodal pairs (at r = 1/3 the rim of a sphere hub is a
Σ-sphere, its antipodal pairs are diametral).  Patches (k-means) are atoms; chosen atoms must be pairwise compatible (all cross
distances <= 1).  E_1 is estimated on Haar fans from the diametral pairs (hub, partner), antipodal rim pairs and hub-hub unit
pairs.  Outer loop: random hub configurations (extra hubs on the sphere or interior, compatible with contacts and each other);
inner: greedy + 1 swap round.  Reports the best configuration's fresh E_1 and the contact star's (no extra hubs) for comparison.
Usage: hubs_search.py r NEXTRA NCONF NPTS NP NTR NFR SEED OUT"""
import sys, json, time, itertools, numpy as np
r_, NEX, NCONF, NPTS, NP, NTR, NFR, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
rng = np.random.default_rng(SEED); R = np.sqrt(r_); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def haar():
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))
def d2(P, Q): return np.maximum((P * P).sum(1)[:, None] + (Q * Q).sum(1)[None] - 2 * P @ Q.T, 0)
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
FT = [V5 @ haar().T for _ in range(NTR)]; FF = [V5 @ haar().T for _ in range(NFR)]
def build(hubs, sphere_flag):
    blocks = []
    for a, h in enumerate(hubs):
        got = []; n = 0; tries = 0
        while n < NPTS and tries < 200:
            tries += 1
            U = -h / max(np.linalg.norm(h), 1e-9) + 0.8 * rng.normal(size=(20000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Y = h + U
            ok = ((Y * Y).sum(1) <= r_ + 1e-12) & (d2(Y, hubs) <= 1 + 1e-12).all(1)
            keep = ok & (rng.uniform(size=len(Y)) < np.exp(-((R - np.linalg.norm(Y, axis=1)) / 0.02)))
            got.append(Y[keep]); n += keep.sum()
        Y = np.vstack(got)[:NPTS] if got else np.zeros((0, 4)); anti = None
        if sphere_flag[a] and abs(r_ - 1 / 3) < 1e-12:      # exact antipodal rim pairs of the Σ-sphere of a sphere hub
            hh = h / R; E = rng.normal(size=(NPTS // 4, 4)); E -= (E @ hh)[:, None] * hh; E /= np.linalg.norm(E, axis=1, keepdims=True)
            P1 = R * (-0.5 * hh + np.sqrt(3) / 2 * E); P2 = R * (-0.5 * hh - np.sqrt(3) / 2 * E)
            ok = (d2(P1, hubs) <= 1 + 1e-12).all(1) & (d2(P2, hubs) <= 1 + 1e-12).all(1)
            anti = (len(Y), int(ok.sum())); Y = np.vstack([Y, P1[ok], P2[ok]])
        if len(Y) < NP: blocks.append((a, Y[:0], np.zeros(0, int), None)); continue
        Uu = (Y - h) / np.linalg.norm(Y - h, axis=1, keepdims=True); C = Uu[rng.choice(len(Uu), NP, replace=False)]
        for _ in range(12):
            lab = np.argmax(Uu @ C.T, 1); C = np.array([Uu[lab == j].mean(0) if (lab == j).any() else C[j] for j in range(NP)]); C /= np.linalg.norm(C, axis=1, keepdims=True) + 1e-12
        blocks.append((a, Y, np.argmax(Uu @ C.T, 1), anti))
    atoms = []; pts = []; own = []
    for b, (a, Y, lab, anti) in enumerate(blocks):
        for j in range(NP):
            idx = np.flatnonzero(lab == j)
            if len(idx): atoms.append(a); pts.append(Y[idx]); own.append(np.full(len(idx), len(atoms) - 1))
    if not pts: return None
    X = np.vstack(pts); own = np.concatenate(own); A_n = len(atoms); n2 = (X * X).sum(1); comp = np.ones((A_n, A_n), bool)
    for s0 in range(0, len(X), 400):
        Dm = n2[s0:s0 + 400, None] + n2[None] - 2 * X[s0:s0 + 400] @ X.T; ii, jj = np.nonzero(Dm > 1 + 1e-9); comp[own[ii + s0], own[jj]] = False
    # antipodal pair index lists (global indices into X)
    offs = 0; AP = []
    base = 0
    for b, (a, Y, lab, anti) in enumerate(blocks):
        pass
    # rebuild global index for antipodal pairs: recompute by matching
    gi = 0; AP1 = []; AP2 = []
    order = []
    for b, (a, Y, lab, anti) in enumerate(blocks):
        for j in range(NP):
            order.append(np.flatnonzero(lab == j) + gi if len(Y) else np.zeros(0, int))
        gi += len(Y)
    allY = np.vstack([blk[1] for blk in blocks if len(blk[1])]) if any(len(blk[1]) for blk in blocks) else np.zeros((0, 4))
    perm = np.concatenate([o for o in order if len(o)]) if order else np.zeros(0, int)   # X = allY[perm]
    inv = np.empty(len(perm), int); inv[perm] = np.arange(len(perm))
    gi = 0
    for b, (a, Y, lab, anti) in enumerate(blocks):
        if anti is not None and anti[1] > 0:
            s, k = anti; AP1.append(inv[gi + s + np.arange(k)]); AP2.append(inv[gi + s + k + np.arange(k)])
        gi += len(Y)
    AP1 = np.concatenate(AP1) if AP1 else np.zeros(0, int); AP2 = np.concatenate(AP2) if AP2 else np.zeros(0, int)
    hub_atom = np.array(atoms)
    hh_unit = [(i, j) for i in range(len(hubs)) for j in range(i + 1, len(hubs)) if abs(np.sum((hubs[i] - hubs[j]) ** 2) - 1) < 1e-12]
    return dict(X=X, own=own, atoms=hub_atom, comp=comp, AP1=AP1, AP2=AP2, hh=hh_unit, A_n=A_n)
def events(S, hubs, fans):
    X, own = S['X'], S['own']; ev = []
    for fi, U in enumerate(fans):
        cx = np.argmax(X @ U.T, 1); ch = np.argmax(hubs @ U.T, 1)
        m = cx == ch[S['atoms'][own]]
        for c_, at in set(zip(cx[m].tolist(), own[m].tolist())): ev.append((fi, c_, at, at))
        if len(S['AP1']):
            mm = cx[S['AP1']] == cx[S['AP2']]
            for c_, a1, a2 in set(zip(cx[S['AP1']][mm].tolist(), own[S['AP1']][mm].tolist(), own[S['AP2']][mm].tolist())): ev.append((fi, c_, a1, a2))
        for i, j in S['hh']:
            if ch[i] == ch[j]: ev.append((fi, ch[i], -1, -1))
    return np.unique(np.array(ev, dtype=np.int64).reshape(-1, 4), axis=0)
def E_of(sel, ev, nf, A_n):
    s = np.zeros(A_n + 1, bool); s[list(sel)] = True; s[-1] = True; ok = s[ev[:, 2]] & s[ev[:, 3]]
    return len(np.unique(ev[ok][:, :2], axis=0)) / nf
def optimise(S, ev, nf):
    A_n, comp = S['A_n'], S['comp']
    def refill(sel):
        sel = list(sel)
        while True:
            cand = [i for i in range(A_n) if i not in sel and comp[i, sel].all()] if sel else list(range(A_n))
            if not cand: return sel
            base = E_of(sel, ev, nf, A_n); g = np.array([E_of(sel + [i], ev, nf, A_n) - base for i in cand])
            if g.max() <= 0: return sel + [i for i in cand if comp[i, sel].all()] if sel else sel
            sel.append(cand[int(np.argmax(g))])
    cur = refill([]); curE = E_of(cur, ev, nf, A_n)
    for a_ in range(A_n):
        if a_ in cur: continue
        keep = [j for j in cur if comp[j, a_]]; s2 = refill(keep + [a_]); e2 = E_of(s2, ev, nf, A_n)
        if e2 > curE + 1e-9: cur, curE = s2, e2
    return cur, curE
def rand_hubs():
    for _ in range(2000):
        H = [CT[k] for k in range(3)]; flags = [True] * 3
        for e in range(NEX):
            d = rng.normal(size=4); d /= np.linalg.norm(d); on = rng.uniform() < 0.5; rad = R if on else rng.uniform(0.53, R)
            H.append(d * rad); flags.append(on)
        H = np.array(H)
        if (d2(H, H) <= 1 + 1e-12).all() and (np.linalg.norm(H, axis=1) <= R + 1e-12).all(): return H, flags
    return None, None
best = (-1, None)
for conf in range(NCONF):
    if conf == 0: hubs, flags = CT.copy(), [True] * 3
    else:
        hubs, flags = rand_hubs()
        if hubs is None: continue
    S = build(hubs, flags)
    if S is None: continue
    ev = events(S, hubs, FT); sel, E = optimise(S, ev, NTR)
    log(conf=conf, hubs=len(hubs), extra_on_sphere=int(sum(flags[3:])), atoms=S['A_n'], chosen=len(sel), E_train=E)
    if E > best[0]: best = (E, (hubs, flags, S, sel))
E, (hubs, flags, S, sel) = best
evF = events(S, hubs, FF); EF = E_of(sel, evF, NFR, S['A_n'])
log(best_train=E, best_fresh=EF, se=float(np.sqrt(EF / NFR)), hubs=hubs.tolist(), flags=flags)
np.save(OUT + '_X.npy', np.vstack([hubs] + [S['X'][S['own'] == i] for i in sel]))
