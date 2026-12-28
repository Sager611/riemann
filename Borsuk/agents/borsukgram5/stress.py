"""Numerical falsification only. Proofs use the integer replays."""

import json
from itertools import combinations, product

import numpy as np
from points import ROOT, A, P, model
from volume import LEFT, RIGHT, integrate


def matrix(x: A) -> A:
    z = np.zeros((len(x), 5, 5))
    z[:, LEFT, RIGHT] = x
    return z + z.transpose(0, 2, 1)


def axes() -> None:
    # Expose the unit-ball intersection in each support direction by
    # enumerating active sphere subsets in dimension four (KKT).
    records = [json.loads(f.read_text()) for f in sorted((ROOT / "supports").glob("*.json"))]
    n = np.array([v[0][0] for v in records], float)
    cap = np.array([v[1] / 1e7 for v in records])
    norm = np.linalg.norm(n, axis=1)
    n = n / norm[:, None]
    cap /= norm
    q = np.linalg.qr(P[:, :4])[0]
    minimal = 1.0
    for d in matrix(np.array(list(product([0.845, 1.0], repeat=10)))):
        eig, v = np.linalg.eigh(-0.5 * q.T @ d @ q)
        sites = q @ v @ np.diag(np.sqrt(eig)) @ v.T
        origin = -0.075 * d.sum(axis=1) @ q
        x = expose(sites, n @ q)
        diff = (cap - ((x + origin) * (n @ q)).sum(axis=1)).min()
        minimal = min(minimal, diff)
        assert diff >= -1e-10
    print("1024 corners: least observed support slack", minimal, flush=True)


def expose(p: A, d: A) -> A:
    values = np.full(len(d), -1.0)
    answer = np.zeros_like(d)
    for k in range(1, 5):
        for ids in combinations(range(5), k):
            a = p[ids[0]]
            V = p[list(ids[1:])] - a
            x = np.linalg.lstsq(V, (V * V).sum(1) / 2, rcond=None)[0] if k > 1 else np.zeros(4)
            if x @ x > 1:
                continue
            proj = d - (d @ V.T) @ np.linalg.pinv(V.T) if k > 1 else d
            t = np.sqrt(1 - x @ x) / np.maximum(np.linalg.norm(proj, axis=1), 1e-13)
            pts = a + x + t[:, None] * proj
            score = (pts * d).sum(axis=1)
            ok = ((np.linalg.norm(pts[:, None] - p, axis=2) <= 1 + 1e-10).all(axis=1)) & (
                score > values
            )
            answer[ok] = pts[ok]
            values[ok] = score[ok]
    assert values.min() > 0
    return answer


def boxes() -> None:
    for f in sorted((ROOT / "cert").glob("*.json")):
        tag, q, w, m, mode, sites, c, *_ = json.loads(f.read_text())
        r0, base, _ = model(q)
        center = base.mean(0)
        q0 = np.linalg.qr(P[:, :4])[0]
        zz = matrix(
            np.array(q)[None, :] / 1e8 + np.array(list(product([-1, 1], repeat=10))) * w / 1e6
        )
        H = -0.5 * q0.T @ zz @ q0
        e, v = np.linalg.eigh(H)
        Y = q0 @ ((v * np.sqrt(e)[:, None, :]) @ v.transpose(0, 2, 1))
        centres = np.linalg.solve(H, (-0.1 * zz.sum(axis=1) @ q0)[:, :, None]).reshape(-1, 4)
        u = np.einsum("bi,bij->bj", centres @ q0.T, Y)
        s, _, v0 = np.linalg.svd(q0.T @ base)
        O = s @ v0
        X = Y @ O
        shift = center - u @ O
        p = X + (center if mode else (u @ O)[:, None, :])
        r = np.sum((X + (u @ O)[:, None, :]) ** 2, axis=2)
        assert np.max(np.ptp(r, axis=1)) < 1e-8
        R, C = np.array(c) / 1e6
        # All corners for which the sites balance, even outside the [0,1] edge cube.
        weight = np.linalg.solve(1 - zz, np.ones((len(zz), 5, 1))).reshape(-1, 5)
        ok = weight.min(axis=1) > 0
        assert (
            np.max(
                (np.sqrt(r[:, 0]) + mode * np.linalg.norm(shift, axis=1)) ** 2 - R,
                where=ok,
                initial=-1,
            )
            < 1e-9
        )
        site = np.array(sites) / 1e5
        ub = (1 + np.linalg.norm(p - site, axis=2)) ** 2 - np.sum(site**2, axis=1)
        if not mode:
            ub = 1 - r + 2 * np.sqrt(R) * np.linalg.norm(p - site, axis=2)
        assert np.max(ub[ok] - C, initial=-1) < 1e-9
        print(tag, ok.sum(), "corners", flush=True)


def deletion() -> None:
    vals, _ = integrate(2**17, 651884)
    d = matrix(1 - vals[:, 4:])
    inv = np.linalg.inv(1 - d)
    b = inv.sum(1)
    g = 1 / b.sum(1)
    w = b * g[:, None]
    # Minimum distance to facet from the balanced origin.
    h2 = (
        w
        * w
        / (2 * (inv - b[:, :, None] * b[:, None, :] * g[:, None, None]).diagonal(axis1=1, axis2=2))
    ).min(1)
    r = vals[:, 0]
    assert np.all(h2 <= r * (vals[:, 1] / (1 - vals[:, 1])) ** 2 + 1e-10)
    assert np.all(h2 <= vals[:, 2] / 2 + 1e-10)
    best = np.ones_like(r)
    for idx in combinations(range(5), 3):
        q = np.linalg.inv(1 - d[:, idx, :][:, :, idx]).sum(1)
        S = (1 - 1 / q.sum(1)) / 2
        valid = q.min(axis=1) > 0
        best[valid] = np.minimum(best[valid], (r - S)[valid])
    assert np.all(best <= r / 9 + 8 * h2 / 9 + 1e-9)
    print(
        len(vals),
        "deletions; largest triple slack deficit",
        np.max(best - r / 9 - 8 * h2 / 9),
        flush=True,
    )


if __name__ == "__main__":
    axes()
    boxes()
    deletion()
