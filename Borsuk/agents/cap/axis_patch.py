"""axis_patch.py — pilot P-AXIS (agent cap): per-axis patch union bound on the contact star.

Star Y0 = {p} ∪ Σ, Σ = S(-p,60°), p = v_0.  Cells centred at axis a (angle alpha from p), rotation h about a (Haar SO(3)).
pi(alpha) = P_h(cell captures some diametral arc)  (exact union over a dense chord sample);
patch bound: pi <= min(1, sum_P b_P), b_P = P_h(cell captures some chord of patch P); patches = caps of radius delta in the
u-sphere (star chords (p, t(u)); Sigma chords (t(u), t(-u)), patch centres in a hemisphere).
E = (5/2pi^2) ∫ pi(alpha) 4pi sin^2(alpha) dalpha;  B(delta) likewise with the patch bound.
Usage: uv run --no-project --with numpy python axis_patch.py NU K NALPHA SEED
"""
import sys

import numpy as np

from qphi import simplex4

VORONOI = len(sys.argv) > 5 and sys.argv[5] == 'voronoi'


def fib_sphere(n: int) -> np.ndarray:
    k = np.arange(n) + 0.5
    z = 1 - 2 * k / n
    th = np.pi * (1 + 5 ** 0.5) * k
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(th), r * np.sin(th), z], axis=1)


def haar_so3(rng: np.random.Generator, n: int) -> np.ndarray:
    q = rng.standard_normal((n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([
        np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], axis=1),
        np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], axis=1),
        np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], axis=1)], axis=1)


def main() -> None:
    nu_n = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 1200
    nal = int(sys.argv[3]) if len(sys.argv) > 3 else 46
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = np.random.default_rng(seed)
    v = simplex4()
    p = v[0]
    nus = p[None, :] - v[1:]
    nus /= np.linalg.norm(nus, axis=1, keepdims=True)              # facet normals of T_0 (centre p)
    basis = np.linalg.svd(p[None, :])[2][1:]                       # (3,4) basis of p^perp
    e = basis[0]
    u3 = fib_sphere(nu_n)                                          # u in S^2 (coords in basis)
    u4 = u3 @ basis
    t = -0.5 * p[None, :] + (np.sqrt(3) / 2) * u4                  # Sigma points
    star_a = np.broadcast_to(p, t.shape)                           # star chords (p, t)
    sig_a, sig_b = t, -0.5 * p[None, :] - (np.sqrt(3) / 2) * u4    # Sigma chords (t(u), t(-u))
    deltas = [10.0, 15.0, 20.0, 30.0, 45.0, 60.0]
    patches = {}
    for d in deltas:
        npc = max(4, int(np.ceil(8.0 / np.radians(d) ** 2)))
        while True:
            cen = fib_sphere(npc)
            cosd = np.cos(np.radians(d))
            memb = (u3 @ cen.T) >= cosd
            if memb.any(axis=1).all():
                break
            npc = int(npc * 1.2) + 1
        sym = np.concatenate([cen, -cen], axis=0)
        upc = sym[sym[:, 2] >= 0]
        memb_sig = (np.abs(u3 @ upc.T) >= cosd)                    # Sigma: u ~ -u, centres from a symmetric cover
        assert memb_sig.any(axis=1).all()
        if VORONOI:
            own = np.argmax(u3 @ cen.T, axis=1)                        # nearest centre: a partition into tiles
            own_s = np.argmax(np.abs(u3 @ upc.T), axis=1)
            patches[d] = ([np.nonzero(own == j)[0] for j in range(cen.shape[0])],
                          [np.nonzero(own_s == j)[0] for j in range(upc.shape[0])])
        else:
            patches[d] = ([np.nonzero(memb[:, j])[0] for j in range(memb.shape[1])],
                          [np.nonzero(memb_sig[:, j])[0] for j in range(memb_sig.shape[1])])
        print(f"delta {d}: star patches {memb.shape[1]}, sigma patches {memb_sig.shape[1]}")
    hs = haar_so3(rng, k)                                          # rotations of p^perp
    # rotated facet normals for each h: nu_j -> p<p,nu> + B^T O B (nu - p<p,nu>)
    par = nus @ p
    perp3 = (nus - par[:, None] * p[None, :]) @ basis.T            # (4,3)
    rot_perp = np.einsum('kij,mj->kmi', hs, perp3)                 # (K,4,3)
    nu_h = par[None, :, None] * p[None, None, :] + np.einsum('kmi,ij->kmj', rot_perp, basis)   # (K,4,4)
    alphas = (np.arange(nal) + 0.5) * np.pi / nal
    pis = np.zeros(nal)
    bounds = {d: np.zeros(nal) for d in deltas}
    for ia, al in enumerate(alphas):
        # R_a maps p -> a = cos(al) p + sin(al) e ; capture test: <R_a^{-1} x, nu_h> >= 0
        def rinv(x: np.ndarray) -> np.ndarray:
            xp, xe = x @ p, x @ e
            rest = x - xp[:, None] * p[None, :] - xe[:, None] * e[None, :]
            np_ = np.cos(al) * xp + np.sin(al) * xe
            ne_ = -np.sin(al) * xp + np.cos(al) * xe
            return rest + np_[:, None] * p[None, :] + ne_[:, None] * e[None, :]
        def inside(x: np.ndarray) -> np.ndarray:
            y = rinv(x)
            return np.all(np.einsum('kmj,nj->knm', nu_h, y) >= 0, axis=2)   # (K,N)
        pin = inside(p[None, :])[:, 0]
        tin = inside(t)
        tin2 = inside(sig_b)
        cs = pin[:, None] & tin
        cg = tin & tin2
        pis[ia] = np.mean(cs.any(axis=1) | cg.any(axis=1))
        for d in deltas:
            ps, pg = patches[d]
            tot = np.zeros(k)
            for idx in ps:
                tot += cs[:, idx].any(axis=1)
            for idx in pg:
                tot += cg[:, idx].any(axis=1)
            bounds[d][ia] = np.mean(np.minimum(1.0, np.mean(tot)))  # min(1, sum_P b_P)
    w = 4 * np.pi * np.sin(alphas) ** 2 * (np.pi / nal)
    e_exact = 5 / (2 * np.pi ** 2) * np.sum(pis * w)
    print(f"exact E(star) via axis integral: {e_exact:.4f}")
    for d in deltas:
        print(f"delta {d:5.1f}: patch bound B = {5 / (2 * np.pi ** 2) * np.sum(bounds[d] * w):.4f}")
    for ia in range(0, nal, max(1, nal // 12)):
        print(f"  alpha {np.degrees(alphas[ia]):6.1f}: pi {pis[ia]:.3f}  " + "  ".join(f"{bounds[d][ia]:.3f}" for d in deltas))


if __name__ == "__main__":
    main()
