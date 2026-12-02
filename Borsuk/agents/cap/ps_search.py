"""ps_search.py — adversarial search over unions of partial plane-stars (agent cap).  Decision: is the star (E = 0.405) beaten?

Family i = (q_i, phi_i, w0_i, rho_i): s_w = cos(60-phi) q + sin(60-phi) w, t_w = cos(60+phi) q - sin(60+phi) w, w in cap(w0, rho) of
the unit sphere of q^perp.  E_lower = E_Q[# distinct cells of the Haar fan that capture some family]  (each family can only be captured by
the cell containing q_i).  Admissibility checked on samples of every cap (all pairwise angles <= 120 deg).
Usage: uv run --no-project --with numpy python ps_search.py K NFANS STEPS SEED
"""
import sys

import numpy as np

from qphi import simplex4
from qw import polytope_meets_sphere, dphi

V = simplex4()


def haar(rng: np.random.Generator, n: int) -> np.ndarray:
    z = rng.standard_normal((n, 4, 4))
    q, r = np.linalg.qr(z)
    d = np.sign(np.diagonal(r, axis1=1, axis2=2))
    return q * d[:, None, :]


def basis_perp(q: np.ndarray) -> np.ndarray:
    """(3,4) orthonormal basis of q^perp."""
    m = np.linalg.svd(q[None, :])[2]
    return m[1:]


def cap_points(w0: np.ndarray, rho_deg: float, m: int = 160) -> np.ndarray:
    """unit vectors (in R^3) filling cap(w0, rho) incl. boundary ring."""
    rho = np.radians(min(rho_deg, 180.0))
    k = np.arange(m) + 0.5
    cz = 1 - (1 - np.cos(rho)) * k / m
    th = np.pi * (1 + 5 ** 0.5) * k
    sz = np.sqrt(1 - cz * cz)
    pts = np.stack([sz * np.cos(th), sz * np.sin(th), cz], axis=1)
    ring_t = np.linspace(0, 2 * np.pi, 48, endpoint=False)
    ring = np.stack([np.sin(rho) * np.cos(ring_t), np.sin(rho) * np.sin(ring_t), np.full(48, np.cos(rho))], axis=1)
    pts = np.concatenate([pts, ring], axis=0)
    # rotate e3 -> w0
    e3 = np.array([0.0, 0.0, 1.0])
    v = np.cross(e3, w0)
    c = float(e3 @ w0)
    if np.linalg.norm(v) < 1e-12:
        rot = np.eye(3) if c > 0 else np.diag([1.0, -1.0, -1.0])
    else:
        vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        rot = np.eye(3) + vx + vx @ vx / (1 + c)
    return pts @ rot.T


def family_points(fam: dict) -> np.ndarray:
    b = basis_perp(fam['q'])
    w3 = cap_points(fam['w0'], fam['rho'])
    w = w3 @ b
    a, bb = np.radians(60 - fam['phi']), np.radians(60 + fam['phi'])
    s = np.cos(a) * fam['q'][None, :] + np.sin(a) * w
    t = np.cos(bb) * fam['q'][None, :] - np.sin(bb) * w
    return np.concatenate([s, t], axis=0)


def violation(fams: list) -> float:
    pts = np.concatenate([family_points(f) for f in fams], axis=0)
    g = pts @ pts.T
    return float(max(0.0, -0.5 - g.min()))


def captures(fam: dict, qs: np.ndarray) -> tuple:
    """qs (N,4,4) fans.  Returns (cell index k (N,), captured bool (N,))."""
    q = fam['q']
    loc = np.einsum('nji,j->ni', qs, q)                       # Q^T q
    proj = loc @ V.T
    k = np.argmax(proj, axis=1)
    n = qs.shape[0]
    vk = V[k]
    others = np.array([[j for j in range(5) if j != kk] for kk in range(5)])[k]   # (N,4)
    nu_loc = vk[:, None, :] - V[others]
    nu_loc /= np.linalg.norm(nu_loc, axis=2, keepdims=True)
    nu = np.einsum('nij,nmj->nmi', qs, nu_loc)                # back to world coords (N,4,4)
    amat = np.einsum('nmi,i->nm', nu, q)                       # A_j > 0
    b = basis_perp(q)                                          # (3,4)
    nuq = np.einsum('nmi,ki->nmk', nu, b)                       # (N,4,3)
    phi = fam['phi']
    la, lb = np.radians(60 - phi), np.radians(60 + phi)
    lo = -amat / np.tan(la) if la > 1e-9 else np.full_like(amat, -2.0)
    hi = amat / np.tan(lb)
    if fam['rho'] < 179.0:
        w0 = np.broadcast_to(fam['w0'], (n, 3))
        gv = np.concatenate([nuq, w0[:, None, :]], axis=1)
        lo = np.concatenate([lo, np.full((n, 1), np.cos(np.radians(fam['rho'])))], axis=1)
        hi = np.concatenate([hi, np.full((n, 1), 2.0)], axis=1)
    else:
        gv = nuq
    return k, polytope_meets_sphere(gv, lo, hi)


def e_lower(fams: list, qs: np.ndarray) -> float:
    n = qs.shape[0]
    bad = np.zeros((n, 5), dtype=bool)
    for f in fams:
        k, c = captures(f, qs)
        bad[np.arange(n), k] |= c
    return float(bad.sum(axis=1).mean())


def rand_unit(rng: np.random.Generator, d: int) -> np.ndarray:
    x = rng.standard_normal(d)
    return x / np.linalg.norm(x)


def perturb(f: dict, rng: np.random.Generator, scale: float) -> dict:
    g = dict(f)
    q = f['q'] + scale * rng.standard_normal(4)
    g['q'] = q / np.linalg.norm(q)
    w0 = f['w0'] + scale * rng.standard_normal(3)
    g['w0'] = w0 / np.linalg.norm(w0)
    g['phi'] = float(np.clip(f['phi'] + 20 * scale * rng.standard_normal(), 0.0, 60.0))
    g['rho'] = float(np.clip(f['rho'] + 40 * scale * rng.standard_normal(), 1.0, dphi(g['phi']) / 2.0))
    return g


def shrink_to_admissible(fams: list, i: int) -> list | None:
    if violation(fams) <= 1e-12:
        return fams
    lo_r, hi_r = 0.0, fams[i]['rho']
    for _ in range(18):
        mid = (lo_r + hi_r) / 2
        trial = [dict(f) for f in fams]
        trial[i]['rho'] = mid
        if violation(trial) <= 1e-12:
            lo_r = mid
        else:
            hi_r = mid
    trial = [dict(f) for f in fams]
    trial[i]['rho'] = lo_r
    return trial if lo_r > 0.5 and violation(trial) <= 1e-12 else None


def main() -> None:
    kfam = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nf = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    steps = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = np.random.default_rng(seed)
    qs = haar(rng, nf)
    fresh = haar(np.random.default_rng(seed + 1000), 20000)
    p = rand_unit(rng, 4)
    star = [dict(q=p, phi=60.0, w0=np.array([0.0, 0.0, 1.0]), rho=180.0),
            dict(q=-p, phi=0.0, w0=np.array([0.0, 0.0, 1.0]), rho=90.0)]
    print(f"star baseline: violation {violation(star):.2e}  E_train {e_lower(star, qs):.4f}  E_fresh {e_lower(star, fresh):.4f}")
    best_all = (0.0, None)
    for restart in range(int(sys.argv[5]) if len(sys.argv) > 5 else 6):
        fams = []
        mode = restart % 3
        base = rand_unit(rng, 4)
        for i in range(kfam):
            phi = float(rng.choice([0.0, 60.0, rng.uniform(0, 60)]))
            if mode == 0:      # antipodal / shared focal points
                q = base if i % 2 == 0 else -base
            elif mode == 1:    # focal points near each other
                q = base + 0.6 * rng.standard_normal(4)
                q /= np.linalg.norm(q)
            else:
                q = rand_unit(rng, 4)
            fams.append(dict(q=q, phi=phi, w0=rand_unit(rng, 3), rho=float(dphi(phi) / 2)))
        # make admissible by shrinking
        for i in range(kfam):
            res = shrink_to_admissible(fams, i)
            if res is not None:
                fams = res
        if violation(fams) > 1e-12:
            continue
        cur = e_lower(fams, qs)
        scale = 0.15
        for step in range(steps):
            i = int(rng.integers(kfam))
            trial = [dict(f) for f in fams]
            trial[i] = perturb(fams[i], rng, scale)
            if rng.random() < 0.3:
                trial[i]['rho'] = dphi(trial[i]['phi']) / 2.0
            trial = shrink_to_admissible(trial, i)
            if trial is None:
                continue
            val = e_lower(trial, qs)
            if val >= cur:
                fams, cur = trial, val
            if step % 100 == 99:
                scale *= 0.7
        ef = e_lower(fams, fresh)
        desc = "; ".join(f"phi {f['phi']:.1f} rho {f['rho']:.1f}" for f in fams)
        print(f"restart {restart}: E_train {cur:.4f}  E_fresh {ef:.4f}  [{desc}]  q-angles(deg) {[round(float(np.degrees(np.arccos(np.clip(fams[a]['q'] @ fams[b]['q'], -1, 1)))), 1) for a in range(kfam) for b in range(a + 1, kfam)]}")
        sys.stdout.flush()
        if ef > best_all[0]:
            best_all = (ef, fams)
    print(f"BEST fresh E_lower {best_all[0]:.4f}")
    if best_all[1] is not None:
        np.save(f"ps_best_k{kfam}_s{seed}.npy", np.concatenate([np.concatenate([f['q'], [f['phi'], f['rho']], f['w0']]) for f in best_all[1]]))


if __name__ == "__main__":
    main()
