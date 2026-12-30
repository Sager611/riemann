"""Larger empirical controls using each arc4 continuation. No continuum conclusion."""

import json
import os
from itertools import product

import numpy as np
from scipy.spatial.distance import cdist

from repair import propose
from three import ARC, OUT, cases, eval_mask, masks, normals, read


def run(name, seed):
    key = f"{name}-{seed}"
    path = OUT / (key + ".fill")
    x, k = read(key)
    core = json.loads((OUT / (name + ".json")).read_text())
    for test in core:
        desc, w, high = test
        assert eval_mask(x[:k], [masks(x[:k], normals(*desc), w)])[0] == high
    desc, b, _ = core[1]
    raw = eval_mask(x, [masks(x, normals(*desc), b)])[0]
    if path.exists():
        a, d, w, keyvalue = json.loads(path.read_text())
        assert a == raw
        assert eval_mask(x, [masks(x, normals(*d), w)])[0] == keyvalue
        print(key, raw, keyvalue, d, flush=True)
        return
    best = [raw, desc, b, raw]
    # Fit a direction on a spread subset + add worst violations on the whole cloud.
    z = x / 1.0e8
    for target in (0.95, 0.965, 0.98, 0.99, 0.9998):
        if best[3] < target * 1.0e8:
            break
        ind = list(range(min(650, len(x))))
        for t, h, i, j in product(range(0, 359, 30), [120, 90, 150], range(1), range(1)):
            v = normals(t, h, i, j)
            train = z[ind]
            a, b = np.where(
                np.triu(cdist(train, train, "sqeuclidean"), 1) > 3 * target * target - 1.0e-6
            )
            y = z @ (v / 1.0e8).T
            for _ in range(10):
                w = propose(y, a, b)
                if w is None:
                    break
                mask = masks(x, v, w)
                u = []
                for c in range(5):
                    ids = np.flatnonzero(mask & (1 << c))
                    for s in range(0, len(ids), 160):
                        block = ids[s : s + 160]
                        d = cdist(z[block], z[ids], "sqeuclidean")
                        ii, jj = np.unravel_index(d.argmax(), d.shape)
                        if d[ii, jj] > 3 * target * target - 1.0e-6:
                            u.append((int(block[ii]), int(ids[jj])))
                if not u:
                    val = eval_mask(x, [mask])[0]
                    if val < best[3]:
                        best = [raw, [t, h, i, j], w, val]
                    break
                a = np.r_[a, [pair[0] for pair in u]]
                b = np.r_[b, [pair[1] for pair in u]]
            if best[3] < target * 1.0e8:
                break
    path.write_text(json.dumps(best, separators=(",", ":")) + "\n")
    print(key, raw, best[3], best[1], flush=True)


if __name__ == "__main__":
    os.chdir(ARC)
    for name in cases():
        for seed in [191, 747]:
            run(name, seed)
