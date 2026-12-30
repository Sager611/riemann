"""Height-copy blockers near one. Test simultaneous unit pairs with equality."""

import json

import numpy as np

from exact import ROOT, check, decode
from make import pack
from search import WORK, Attack


def try_one(seed: int, margin: float) -> None:
    data = np.load(WORK / f"high-sep-{seed}.npz")
    attack = Attack(data["modes"].tolist(), data["ids"])
    attack.low = 0.316751
    attack.minweight = 0.00005
    attack.high = 0.362999
    attack.margin = margin
    z = attack.encode(data["x"], data["w"], data["p"])
    path = ROOT / "tests.json"
    registry = json.loads(path.read_text())
    for q in [
        0.991,
        0.992,
        0.993,
        0.994,
        0.995,
        0.996,
        0.997,
        0.998,
        0.999,
        0.9995,
        0.9999,
        0.99999,
        1.0,
    ]:
        attack.target = q
        f, v = attack.fit(z, 3500)
        x, w, p, r, lam = attack.decode(v)
        payload = dict(x=x, w=w, p=p, r=r, ids=attack.ids, modes=np.array(attack.modes), q=q)
        if f <= 1.0e-11:
            z = v
            row = pack(payload)
            try:
                lo, g = check(decode(row))
                registry[f"near-{seed}-{margin}"] = row
                path.write_text(json.dumps(registry, separators=(",", ":")) + "\n")
                np.savez(WORK / f"near{seed}.npz", **payload)
                print(
                    seed,
                    margin,
                    q,
                    f,
                    round(r, 8),
                    min(lam),
                    float(lo),
                    float(g),
                    "PASS",
                    flush=True,
                )
                continue
            except AssertionError:
                pass
        print(seed, margin, q, f, round(r, 8), min(lam), "miss", flush=True)
        if f > 1.0e-8:
            break


if __name__ == "__main__":
    for seed in (15, 0, 9):
        for margin in (1.0e-6, 1.0e-7):
            try_one(seed, margin)
