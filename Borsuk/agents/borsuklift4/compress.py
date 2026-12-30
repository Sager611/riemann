"""Compress unit blockers by reusing pairs across offset assignments."""

import json

import numpy as np

from exact import ROOT, check, decode
from make import pack
from search import WORK, Attack


def run(seed: int):
    src = np.load(WORK / f"extended-reg.3333333333-all-0-{seed}.npz")
    p, x, w, ids, r = [src[k] for k in ("p", "x", "w", "ids", "r")]
    modes = src["modes"].tolist()
    path = ROOT / "tests.json"
    registry = json.loads(path.read_text())
    while len(x) > 10:
        body = Attack(modes, ids)
        vec = np.concatenate((body.mix @ p, 0.6 * body.height[:, :, None]), axis=2)
        score = x @ vec.transpose(0, 2, 1) + w[:, None, :]
        sep = score[:, :, :, None] - score[:, :, None, :]
        for c in range(5):
            sep[:, :, c, c] = 1.0
        slack = sep.min(3).reshape(len(modes), -1, 2, 5).min(2)
        costs = []
        for i in range(len(x) // 2):
            ii, jj = np.where(ids == i)
            gains = slack[ii, :, jj].copy()
            gains[:, i] = -9.0
            best = gains.argmax(1)
            merit = np.maximum(0, -gains.max(1) + 0.0001)
            costs.append((np.linalg.norm(merit), i, ii, jj, best))
        entered = False
        for merit, i, ii, jj, best in sorted(costs, key=lambda t: t[0])[:5]:
            new = ids.copy()
            new[ii, jj] = best
            if any(len(set(group)) != 5 for group in new):
                continue
            new[new > i] -= 1
            q = np.delete(x, [2 * i, 2 * i + 1], axis=0)
            a = Attack(modes, new)
            a.margin = 5.0e-6
            a.target = 1.0
            a.low = 0.316751
            a.high = 0.362999
            a.minweight = 0.0001
            v = a.encode(q, w, p)
            f, z = a.fit(v, 1400)
            if f > 1.0e-14:
                continue
            X, W, P, R, _ = a.decode(z)
            payload = dict(x=X, w=W, p=P, ids=new, modes=src["modes"], r=R, q=1.0)
            row = pack(payload)
            try:
                lo, g = check(decode(row))
            except AssertionError:
                continue
            assert lo == 1
            p, x, w, r, ids = P, X, W, R, new
            entered = True
            print(
                seed,
                len(x) + 4,
                round(r, 8),
                round(float(g), 9),
                round(float(merit), 6),
                flush=True,
            )
            np.savez(WORK / f"compact-{seed}.npz", **payload)
            registry[f"compact-{seed}"] = row
            path.write_text(json.dumps(registry, separators=(",", ":")) + "\n")
            break
        if not entered:
            break
    print(seed, len(x) + 4, "end", flush=True)


if __name__ == "__main__":
    for seed in range(2):
        run(seed)
