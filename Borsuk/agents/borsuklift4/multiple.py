"""Warm the difficult height-copy cases from different seeds and signs."""

import numpy as np

from rise import load
from search import REG, WORK


def run(seed: int, mode: str, steps: int = 2000):
    body, v = load("float", mode)
    x, w, p, r, _ = body.decode(v)
    rng = np.random.default_rng(seed)
    body.margin = 3.0e-6
    body.minweight = 1.0e-4
    body.low = 0.316751
    body.high = 0.362999
    if seed % 3 == 0:
        q = REG * np.sqrt(3 * 0.325)
    else:
        q = p.copy()
    if seed % 3 == 1:
        x = x.copy().reshape(-1, 2, 4)
        for k in range(len(x)):
            if rng.random() < 0.5:
                x[k, :, 3] *= -1
        x = x.reshape(-1, 4)
    if seed % 3 == 2:
        x = rng.normal(size=x.shape) * 0.18
    start = body.encode(x + rng.normal(size=x.shape) * 0.025, w * 0.8, q)
    body.target = 0.988
    f, z = body.fit(start, steps)
    print(mode, seed, f, body.decode(z)[3], flush=True)
    if f < 1.0e-14:
        v = z
        for t in [0.99, 0.995, 0.999, 0.9999, 1.0]:
            body.target = t
            g, u = body.fit(v, steps)
            print("higher", t, g, flush=True)
            if g > 1.0e-14:
                break
            v = u
        x, w, p, r, _ = body.decode(v)
        np.savez(
            WORK / f"high-{mode}-{seed}.npz", ids=body.ids, modes=body.modes, r=r, p=p, w=w, x=x
        )


if __name__ == "__main__":
    for seed in range(18):
        for mode in ("sep", "all"):
            run(seed, mode)
