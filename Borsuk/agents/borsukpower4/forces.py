"""Report approximate spatial stress from SLSQP. Not an optimality certificate."""

import json

import numpy as np

from hard import ROOT, colour, geometry
from seed import WORK


def stats(k: str, row: list):
    data = np.load(WORK / f"north{k}.npz")
    e = data["e"]
    lower = data["dual"][: len(e)]
    upper = data["dual"][len(e) : len(e) + len(data["a"])]
    rim = data["dual"][len(e) + len(upper) :]
    x, _ = geometry(row)
    np.array(x, float)
    np.array(colour(x, row[4]))
    rows = []
    for group, edges, weight in [
        ("distant", e, lower),
        ("unit", np.c_[data["a"], data["b"]], upper),
        ("rim", np.c_[data["rim"], np.full(len(rim), -1)], rim),
    ]:
        for (i, j), w in zip(edges, weight, strict=True):
            if w > 1.0e-9:
                rows.append([group, int(i), int(j), round(float(w), 14)])
    return rows


def replay(k: str, row: list, rows: list):
    x, _ = geometry(row)
    z = np.array(x, float)
    p = colour(x, row[4])
    grads = np.zeros_like(z)
    stats = {}
    pairs = np.zeros((5, 5), np.int64)
    maxslack = {}
    weightsum = 0.0
    hist = np.zeros(5)
    for name, i, j, w in rows:
        assert w > 0
        stats[name] = stats.get(name, 0) + 1
        diff = z[i] - (z[j] if j >= 0 else 0)
        if name == "distant":
            vec = w * diff
            pairs[min(p[i], p[j]), max(p[i], p[j])] += 1
            aim = 0.9035837913
            weightsum += w
            hist[p[i]] += w
            hist[p[j]] += w
        else:
            assert name in ("unit", "rim")
            aim = 1.0 if name == "unit" else np.linalg.norm(z[0])
            vec = -w * diff
        maxslack[name] = max(maxslack.get(name, 0), abs(np.linalg.norm(diff) - aim))
        grads[i] += vec
        if j >= 0:
            grads[j] -= vec
    interior = grads[int(k) :]
    residual = np.max(np.abs(interior))
    print(k, stats, "pair matrix", pairs.tolist(), "per label", hist.round(5).tolist())
    print("weight", weightsum, "slack", maxslack, "resid", residual)
    assert residual < 1e-6 and min(maxslack.values()) >= 0 and max(maxslack.values()) < 1.0e-6
    assert abs(weightsum - 1.0) < 1.0e-6


if __name__ == "__main__":
    bank = json.loads((ROOT / "hard.json").read_text())
    path = ROOT / "forces.json"
    if path.exists():
        out = json.loads(path.read_text())
    else:
        out = {k: stats(k, row) for k, row in bank.items()}
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    for k, row in bank.items():
        replay(k, row, out[k])
