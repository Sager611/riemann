"""Numerical discovery of exact old-cap probes for one added antipodal pair."""

import json
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection

from check_restricted import ALL, C, GAMMA, N, Ray, load

ROOT = Path(__file__).parent
Vec = NDArray[np.float64]


def poly(rows: list[tuple[Ray, float]]) -> tuple[Vec, Vec]:
    r = np.asarray([p for p, b in rows], dtype=np.float64)
    norm = np.linalg.norm(r, axis=1)
    a = (r[:, :-1] - r[:, -1:]) / norm[:, None]
    b = np.array([b for p, b in rows], dtype=np.float64)
    a = np.vstack((a, np.eye(N-1), -np.eye(N-1), np.ones((1, N-1)), -np.ones((1, N-1))))
    b = np.append(b, np.ones(2*N))
    return a, b


def pair_rows(data: list[tuple[Ray, int]], mask: int) -> list[tuple[Ray, float]]:
    comp = ALL ^ mask
    rows: list[tuple[Ray, float]] = []
    for r, a in data:
        s = tuple(-x for x in r)
        if a & mask:
            rows.append((s, float(C)))
        if a & comp:
            rows.append((r, float(C)))
        if a & mask == mask:
            rows.append((s, -float(GAMMA)))
        if a & comp == comp:
            rows.append((r, -float(GAMMA)))
    return rows


def vertices(a: Vec, b: Vec) -> Vec:
    # LP is only a heuristic to choose rational probes. No numeric trust in replay.
    mat = np.column_stack((a, np.linalg.norm(a, axis=1)))
    opt = linprog([0.]*(N-1) + [-1.], A_ub=mat, b_ub=b,
                  bounds=[(None,None)]*(N-1) + [(0, None)], method="highs")
    if not opt.success or opt.x[-1] <= 1e-10:
        return np.empty((0, N-1), dtype=np.float64)
    h = HalfspaceIntersection(np.column_stack((a, -b)), opt.x[:-1])
    return np.asarray(h.intersections, dtype=np.float64)


def main() -> None:
    data = load(ROOT / "jointpairs_free.json", {2, 3, 4, 5}, {2})
    raw = np.asarray([r for r, a in data], dtype=np.float64)
    u = -raw / np.linalg.norm(raw, axis=1, keepdims=True)
    i, j = np.where(np.triu(u @ u.T > -float(GAMMA), k=1))
    q = np.concatenate((u, u[i] + u[j]))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    omit = np.array([a for r, a in data], dtype=np.int64)
    bits = np.bitwise_or.reduce(np.where(q @ u.T > float(C) + 1e-9, omit[None,:], 0), axis=1)
    ranked: list[tuple[float, int]] = []
    for m in range(1, ALL):
        if m.bit_count() != 3:
            continue
        a, b = poly(pair_rows(data, m))
        v = vertices(a, b)
        nrm = np.sqrt((v*v).sum(1) + v.sum(1)**2)
        ranked.append((float(nrm.max(initial=0.0)), m))
    print(f"{len(q)} sample probes; weakest pair-only mask (norm, mask): {sorted(ranked)[:5]}", flush=True)
    for _, m in sorted(ranked)[:4]:
        a, b = poly(pair_rows(data, m))
        co = ALL ^ m
        ids = np.concatenate((np.flatnonzero(bits & m == m), np.flatnonzero(bits & co == co)))
        sizes = int(np.count_nonzero(bits & m == m))
        z = q[ids].copy()
        z[sizes:] *= -1
        za = z[:, :-1] - z[:, -1:]
        seen: set[int] = set()
        for k in range(12):
            v = vertices(a, b)
            nrm = np.sqrt((v*v).sum(1) + v.sum(1)**2)
            order = np.argsort(nrm)[-128:]
            peak = float(nrm.max(initial=0.0))
            print(f"mask={m} step={k} verts={len(v)} max norm={peak:.8f}", flush=True)
            if peak < .999:
                rows = np.round(q[ids[sorted(seen)]] * 10**8).astype(np.int64)
                rows[:, -1] = -rows[:, :-1].sum(1)
                table = {"mask": m, "probes": [[int(t >= sizes), row.tolist()] for t, row in zip(sorted(seen), rows, strict=True)]}
                (ROOT / "extension.json").write_text(json.dumps(table) + "\n", encoding="utf-8")
                return
            val = za @ v[order].T
            ii = np.unique(np.argmax(val, axis=0)[val.max(axis=0) > float(C) + 1e-8])
            new = sorted(set(int(t) for t in ii) - seen)
            if not new:
                break
            seen.update(new)
            a = np.vstack((a, za[new]))
            b = np.append(b, np.full(len(new), float(C)))


if __name__ == "__main__":
    main()
