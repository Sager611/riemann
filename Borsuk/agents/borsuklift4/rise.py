"""Warm exact-oracle candidates at higher T. Float objectives are search only."""

import sys

import numpy as np

from search import MODES, WORK, Attack


def load(tag: str, mode: str, seed: int = 0):
    file = WORK / f"{tag}_{mode}_{seed}_ten-0_0.95.npz"
    a = np.load(file)
    ids = a["ids"]
    body = Attack([MODES[k] for k in a["select"]], ids, adaptive=tag.startswith("float"))
    body.init = a["p"]
    if tag.startswith("float") and tag != "float":
        t = float(tag[5:])
        body.low = t - 0.0004
        body.high = t + 0.0004
    return body, a["z"]


def climb(tag: str, mode: str) -> None:
    body, v = load(tag, mode)
    body.margin = 3.0e-5
    ok = 0.95
    for q in [0.96, 0.97, 0.98, 0.99, 0.995, 0.999, 0.99995, 1.0]:
        body.target = q
        gap, u = body.fit(v, 1400)
        if gap > 1e-14:
            break
        v = u
        ok = q
    if ok < 1.0:
        high = q
        for _ in range(5):
            q = round((ok + high) / 2, 7)
            body.target = q
            gap, u = body.fit(v, 1200)
            if gap < 1e-14:
                v = u
                ok = q
            else:
                high = q
    x, w, p, r, lam = body.decode(v)
    print(tag, mode, ok, round(r, 8), round(lam.min(), 6), flush=True)
    np.savez(
        WORK / f"best-{tag}-{mode}.npz", ids=body.ids, modes=body.modes, q=ok, r=r, p=p, w=w, x=x
    )


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        tag, mode = raw.split(":")
        climb(tag, mode)
