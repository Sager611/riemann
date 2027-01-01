"""Frame orbit extension. Lower joint counts store actual mutually compatible witnesses."""

from __future__ import annotations

import sys
from ctypes import c_double, c_int
from itertools import permutations
from time import monotonic

import numpy as np
from scipy.spatial.distance import cdist

from model import LIB, PTR, supports
from panels import ROOT, WORK, A, axes, frames, paired, repo, score

LIB.joint.argtypes = (c_int, PTR, c_int, PTR, c_int, c_double, c_int, c_int, PTR)
LIB.joint.restype = c_int


def orbit(p: A, limit: int) -> A:
    a = np.concatenate((p, axes(p, "edge"), axes(p, "mid")), axis=1)
    if limit > 20:
        v = np.stack([2 * p[:, i] + p[:, j] for i, j in permutations(range(5), 2)], 1) / 2
        a = np.concatenate((a, v), axis=1)
    if limit > 40:
        w = np.stack(
            [p[:, i] + p[:, j] - 2 * p[:, k] for i, j, k in permutations(range(5), 3) if i < j], 1
        )
        w /= np.sqrt(7.5)
        a = np.concatenate((a, w), axis=1)
    assert a.shape == (len(p), 5 + limit, 4) and abs((a * a).sum(2) - 1).max() < 2e-12
    return np.ascontiguousarray(a)


def names() -> list[str]:
    return ["sphere-blend", "sphere-pure", *(ROOT / "selected.txt").read_text().splitlines()]


def points(key: str, p: A, d: A, seed: int) -> tuple[A, float]:
    if key.startswith("sphere"):
        r = 1 / 3 if "pure" in key else (0.1 + 0.8 / np.sqrt(3)) ** 2
        x = supports(0, r, d)
        return np.stack((x[:, : d.shape[1]], x[:, d.shape[1] :]), 2), r
    c = next(repo.named({key}))
    r = float((c.x * c.x).sum(1).max())
    k = c.contacts
    a = c.x[:k]
    alpha = np.linalg.lstsq(np.vstack((a.T, np.ones(k))), [0.0, 0.0, 0.0, 0.0, 1.0], rcond=None)[0]
    assert (
        np.abs((a * a).sum(1) - r).max() < 1e-8
        and alpha.min() > 0
        and np.linalg.norm(alpha @ a) < 1e-8
    )
    # Match the earlier deterministic completion prefix, then realize all directions jointly.
    base = paired(c, 2048, 518500)
    dirs = d.reshape(-1, 4).copy()
    y = paired(base, len(dirs), seed, dirs)
    xx = y.x[len(base.x) :].reshape(len(p), d.shape[1], 2, 4)
    assert abs(xx[:, :, 0] - xx[:, :, 1] - d).max() < 1e-9
    return xx, r


def witness(key: str, p: A, x: A, r: float, d: int = 96, budget: int = 12) -> A:
    a = np.zeros((len(p), 44))
    joined = np.ascontiguousarray(x.reshape(len(p), -1, 4))
    n = joined.shape[1]
    LIB.joint(len(p), p, n, joined, n, np.sqrt(r), d, budget, a)
    assert np.min(a[:, 1] - a[:, 0]) >= 0 and np.min(a[:, 1] - a[:, 2]) >= 0
    for i, (row, q) in enumerate(zip(a, p, strict=True)):
        k = int(row[2])
        if not k:
            continue
        z = row[4 : 4 + k * 8].reshape(-1, 4)
        assert np.max(np.abs(np.linalg.norm(z[0::2] - z[1::2], axis=1) - 1)) <= 1e-8
        assert np.max((z * z).sum(1)) <= r + 2e-8
        assert np.max(cdist(z, joined[i])) <= 1 + 2e-8 and np.max(cdist(z, z)) <= 1 + 2e-8
        s = z @ q.T
        masks = (s >= s.max(1, keepdims=True) - 1e-8).reshape(k, 2, 5).all(1)
        assert any(all(masks[j, h] for j, h in enumerate(seq)) for seq in permutations(range(5), k))
    return a


def report(key: str, m: int, q: A, w: A, r: float) -> str:
    fields = [key, str(m), str(len(w)), f"{r:.9f}", f"{w.sum() ** 2 / (w @ w):.3f}"]
    for v in (q[:, 0], q[:, 2], q[:, 1]):
        val = np.average(v, weights=w)
        se = np.linalg.norm((v - val) * w) / w.sum()
        gain = w * (v == 0)
        loss = w * np.maximum(v - 1, 0)
        ratio = loss.mean() / max(gain.mean(), 1e-12)
        sd = np.linalg.norm(loss - gain * ratio) / max(gain.sum(), 1e-12)
        fields.extend(
            f"{x:.7f}" for x in (val, se, ratio, sd, gain.mean(), loss.mean(), np.mean(v == 0))
        )
    return "\t".join(fields)


def run(tag: str, N: int, seed: int, j: int, end: int, limit: int) -> None:
    start = monotonic()
    p = frames(N, seed)
    dirs = orbit(p, limit)
    out = ROOT / f"{tag}.tsv"
    cols = ["key", "m", "N", "r", "ESS"] + [
        name + s
        for name in ("separate", "joint", "upper")
        for s in ("", "SE", "Odds", "OddsSE", "Gain", "Loss", "P0")
    ]
    out.write_text("\t".join(cols) + "\n")
    for key in names()[j:end]:
        paired_file = WORK / f"{tag}.{key}.npz"
        if paired_file.exists():
            with np.load(paired_file) as data:
                assert data["seed"] == seed and data["N"] == N and data["limit"] == limit
                x, r = data["x"], float(data["r"])
        else:
            x, r = points(key, p, dirs, seed)
            np.savez(paired_file, x=x, r=r, seed=seed, N=N, limit=limit)
        w = score(p, x[:, :5, 0])
        print(key, "built", round(monotonic() - start, 1), flush=True)
        for m in (0, 10, 20, 40, 70):
            if m > limit:
                continue
            q = witness(key, p, x[:, : 5 + m], r)
            line = report(key, m, q, w, r)
            with out.open("a") as f:
                print(line, file=f, flush=True)
            print(
                m,
                *[line.split("\t")[k] for k in (5, 7, 12, 14, 19, 21)],
                round(monotonic() - start, 1),
                flush=True,
            )


if __name__ == "__main__":
    run(sys.argv[1], *[int(v) for v in sys.argv[2:]])
