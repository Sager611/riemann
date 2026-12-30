import json

import numpy as np

from exact import ROOT, check, decode
from make import pack
from search import WORK, Attack


def run(seed: int, mode: int):
    data = np.load(WORK / f"near{seed}.npz")
    ids = data["ids"].copy()
    if mode == 1:
        pts = data["x"].reshape(-1, 2, 4)[ids.ravel()].reshape(-1, 4)
        ids = np.arange(50).reshape(10, 5)
    else:
        pts = data["x"]
    body = Attack(data["modes"].tolist(), ids)
    body.low = 0.316751
    body.high = 0.362999
    body.minweight = 0.0001
    body.margin = 3.0e-7
    z = body.encode(pts, data["w"], data["p"])
    path = ROOT / "tests.json"
    registry = json.loads(path.read_text())
    for goal in [
        0.9951,
        0.9953,
        0.9955,
        0.99575,
        0.996,
        0.9965,
        0.997,
        0.998,
        0.999,
        0.9998,
        0.99999,
        1.0,
    ]:
        body.target = goal
        f, v = body.fit(z, 3600)
        if f > 1.0e-14:
            body.margin = 4.0e-8
            f, v = body.fit(z, 4200)
        if f > 1.0e-14:
            print(seed, mode, goal, f, "miss", flush=True)
            break
        x, w, p, r, lam = body.decode(v)
        payload = dict(x=x, w=w, p=p, r=r, ids=ids, modes=data["modes"], q=goal)
        z = v
        row = pack(payload)
        try:
            lo, g = check(decode(row))
            registry[f"push-{mode}-{seed}"] = row
            path.write_text(json.dumps(registry, separators=(",", ":")) + "\n")
            np.savez(WORK / f"push-{mode}-{seed}.npz", **payload)
            print(
                seed, mode, goal, f, round(r, 8), min(lam), float(lo), float(g), "PASS", flush=True
            )
        except AssertionError:
            print(seed, mode, goal, f, "rejected", flush=True)


if __name__ == "__main__":
    for seed in (15, 0, 9):
        for mode in (1, 0):
            run(seed, mode)
