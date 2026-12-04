"""adv_poly.py (NUMERICAL adversary search, falsification of first-order methods): constant-width bodies h = 1/2 + phi,
phi = a * P|_{S^3}, P an odd polynomial of degree <= 5 in R^4, a = 1/(2 max_u ||Hess_S P + P||) (largest admissible amplitude, checked
on a sample grid). Objective: 15 * E_d[psi_r(phi(d), |m_K(d)|) * forced(d)]  (Theorem L* integrand; forced = both ends of K's d-chord
in B(0,R), so every completion of X = K ∩ B(0,R) agrees there).  Search: (1+1)-ES with restarts in coefficient space.
Usage: python adv_poly.py r iters seed"""
import sys
import json
import itertools
import numpy as np

r, ITERS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
RQ = float(r) - 0.25
P = json.load(open(f"psi_{r}.json"))
S = np.array(P["S"])
L = np.array(P["L"])
PSI = np.zeros((len(S), len(L)))
for i, s in enumerate(S):
    for j, l in enumerate(L):
        PSI[i, j] = P["psi"].get(f"{s}_{l}", 0.0)


def psi_vec(s, ell):
    s = np.abs(s)
    out = np.zeros_like(s)
    ok = (s <= S[-1]) & (ell >= L[0]) & (ell <= L[-1])
    si, li = s[ok], ell[ok]
    i = np.clip(np.searchsorted(S, si, side="right") - 1, 0, len(S) - 2)
    j = np.clip(np.searchsorted(L, li, side="right") - 1, 0, len(L) - 2)
    ts = (si - S[i]) / (S[i + 1] - S[i])
    tl = (li - L[j]) / (L[j + 1] - L[j])
    v = (PSI[i, j] * (1 - ts) * (1 - tl) + PSI[i + 1, j] * ts * (1 - tl) + PSI[i, j + 1] * (1 - ts) * tl
         + PSI[i + 1, j + 1] * ts * tl)
    out[ok] = np.maximum(v, 0)
    return out


EXPS = [e for deg in (1, 3, 5) for e in itertools.product(range(deg + 1), repeat=4) if sum(e) == deg]
NB = len(EXPS)
rng = np.random.default_rng(SEED)


def sphere(n):
    g = rng.normal(size=(n, 4))
    return g / np.linalg.norm(g, axis=1, keepdims=True)


def feats(U, hess):
    n = len(U)
    V = np.ones((n, NB))
    Gd = np.zeros((n, 4, NB))
    Hd = np.zeros((n, 4, 4, NB)) if hess else None
    pw = [np.stack([U[:, k] ** p for p in range(6)], axis=1) for k in range(4)]
    for b, e in enumerate(EXPS):
        val = np.ones(n)
        for k in range(4):
            val = val * pw[k][:, e[k]]
        V[:, b] = val
        for i in range(4):
            if e[i] == 0:
                continue
            gi = e[i] * np.ones(n)
            for k in range(4):
                gi = gi * pw[k][:, e[k] - (1 if k == i else 0)]
            Gd[:, i, b] = gi
            if not hess:
                continue
            for j in range(4):
                ee = list(e)
                ee[i] -= 1
                if ee[j] == 0:
                    continue
                cc = e[i] * ee[j]
                ee[j] -= 1
                hij = cc * np.ones(n)
                for k in range(4):
                    hij = hij * pw[k][:, ee[k]]
                Hd[:, i, j, b] = hij
    return V, Gd, Hd


UE = sphere(20000)
UC = sphere(4000)
FE = feats(UE, False)
FC = feats(UC, True)
PT_C = np.eye(4)[None] - UC[:, :, None] * UC[:, None, :]
DEG1 = [b for b, e in enumerate(EXPS) if sum(e) == 1]


def body(c, F, U):
    V, Gd, Hd = F
    p = V @ c
    g = Gd @ c
    rad = np.einsum("ni,ni->n", g, U)
    gt = g - rad[:, None] * U
    return p, gt, rad, (None if Hd is None else Hd @ c)


def amplitude(c):
    cc = c.copy()
    cc[DEG1] = 0.0
    p, _, rad, H = body(cc, FC, UC)
    HS = PT_C @ H @ PT_C - (rad - p)[:, None, None] * PT_C
    ev = np.linalg.eigvalsh(HS)
    return 0.5 / max(1e-12, np.abs(ev).max())


def score(x):
    # x = [lin(4), t, shape(NB)] : phi = <lin,u> + t * a(shape) * shape(u), a = max admissible amplitude of the shape
    lin, t, c = x[:4], min(1.0, abs(x[4])), x[5:].copy()
    c[DEG1] = 0.0
    a = amplitude(c)
    p, gt, rad, _ = body(c, FE, UE)
    phi = t * a * p + UE @ lin
    grad = t * a * gt + (lin[None, :] - (UE @ lin)[:, None] * UE)
    ell = np.sqrt(np.einsum('ni,ni->n', grad, grad) + phi ** 2)
    forced = (ell ** 2 + np.abs(phi)) <= RQ
    return 15 * np.mean(psi_vec(phi, ell) * forced), t * a


if __name__ == '__main__':
    best_x, best_v = None, -1.0
    for restart in range(max(1, ITERS // 400)):
        x = np.concatenate([rng.normal(size=4) * 0.12, [rng.random()], rng.normal(size=NB) * (rng.random(NB) < 0.3)])
        v, a = score(x)
        step = 0.3
        for it in range(400):
            x2 = x.copy()
            mask = rng.random(len(x)) < 0.25
            x2[:5] += 0.05 * step * rng.normal(size=5) * mask[:5]
            x2[5:] += step * rng.normal(size=NB) * mask[5:]
            v2, a2 = score(x2)
            if v2 >= v:
                x, v, a = x2, v2, a2
                step *= 1.3
            else:
                step *= 0.92
            step = min(max(step, 1e-3), 3.0)
        print(f'restart {restart}: 15 E[psi] = {v:.4f} (amp {a:.4f}, |lin| {np.linalg.norm(x[:4]):.4f})', flush=True)
        if v > best_v:
            best_v, best_x = v, x.copy()
            json.dump({'r': r, 'exps': EXPS, 'x': [float(t) for t in best_x], 'val': float(best_v)},
                      open(f'advpoly_{r}_{SEED}.json', 'w'))
    print(f'BEST r={r} seed={SEED}: 15 E[psi] = {best_v:.4f}')
