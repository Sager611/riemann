"""Aggregate search outcomes; tables contain thresholds in thousandths."""

import json
import sys
from pathlib import Path

import numpy as np
from frames import constraints
from hybrid import NAMES
from paint import ROOT, RS


def file(kind: str, a: int, b: int) -> Path:
    return ROOT / f"{kind}{a}-{b}.json"


def pack() -> None:
    names = [f"{t}{k}-{i}" for t in "abc" for k in (1, 2, 3) for i in range(6)]
    names.extend(f"{t}{n}-{i}" for t in "hd" for n in (4, 5) for i in range(6))
    row = {name: json.loads((ROOT / (name + ".json")).read_text()) for name in names}
    (ROOT / "records.json").write_text(json.dumps(row, separators=(",", ":")) + "\n")


def tables(data: dict) -> str:
    names = ["centre", "outer", "random", "volume", "tabu"]
    rows = [
        "| r | k | centre | outer | random | volume | tabu | adjusted maximum |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    worst = np.zeros((3, 6), int)
    for i, r in enumerate(RS):
        for k in (1, 2, 3):
            y = data[f"c{k}-{i}"]
            l = data[f"b{k}-{i}"][-1]
            assert l[1] == "U"
            cells = []
            for tag in names:
                z, ts = y[tag]
                assert constraints(np.array(z), k, r).min() >= -1e-10
                unsat = data[f"a{k}-{i}"][tag] if any(z) else l[0]
                assert unsat < ts[0]
                cells.append(f"{unsat}/{ts[1]}")
                worst[k - 1, i] = max(worst[k - 1, i], ts[1] + 24)
            rows.append(f"| {r:.6f} | {k} | " + " | ".join(cells) + f" | {worst[k - 1, i]} |")
    return "\n".join(rows)


def combos(data: dict) -> str:
    rows = [
        "| Data | Parameters | .310 | .322 | 1/3 | .345 | .355 | .366 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for k, m in enumerate([1, 3, 6], 1):
        estimates = [max(q[1][-1] for q in data[f"c{k}-{i}"].values()) + 24 for i in range(6)]
        rows.append(f"| C{k} | {m} | " + " | ".join(map(str, estimates)) + " |")
    for n in (4, 5):
        for f, m in zip(NAMES, [5, 4, 7, 7, 5 if n == 4 else 6, 9], strict=True):
            if f == "all" and n == 4:
                continue
            numbers = []
            for i, r in enumerate(RS):
                cases = data[f"h{n}-{i}"][f]
                assert len(cases) >= 2
                for _, _, _, case in cases:
                    p, b, u, B = case
                    p, b = np.array(p), np.array(b)
                    full = np.vstack((p, b))
                    assert np.abs((p * p).sum(1) - r).max() < 1e-8
                    assert ((full * full).sum(1)).max() <= r + 1e-8
                    assert np.linalg.norm(full[:, None] - full, axis=2).max() < 1 + 1e-8
                    w = np.linalg.lstsq(
                        np.vstack((p.T, np.ones(n))), np.r_[np.zeros(4), 1.0], rcond=None
                    )[0]
                    assert min(w) > 0 and np.linalg.norm(w @ p) < 1e-7 and np.diff(w).max() <= 1e-8
                    keep = len(p) if f=="all" else int(f[1])
                    assert np.allclose(p[:keep],b[:keep],atol=1e-9,rtol=0.)
                    if f in ("H1BB","H2B","H3B","H3P"):
                        k = 2 if f=="H1BB" else 1
                        plus,minus = b[keep:keep+k],b[keep+k:]
                        axes = plus-minus
                        midpoints = (plus+minus)/2
                        assert np.abs(axes@axes.T-np.eye(k)).max()<1e-8
                        ref = p[:keep] if keep<3 else p[1:3]-p[0]
                        assert np.abs(ref@axes.T).max()<1e-8
                        if f=="H1BB":
                            assert abs(axes[0]@midpoints[1])<1e-8
                        if f!="H3P":
                            assert np.abs(np.diag(axes@midpoints.T)).max()<1e-8 and not B
                        else:
                            basis=np.array(u)
                            assert B>=.5 and np.abs(basis@basis.T-np.eye(2)).max()<1e-8
                            assert np.abs(ref@basis.T).max()<1e-8
                            assert np.linalg.norm(plus@basis.T@basis-B*axes)<1e-8
                            assert np.linalg.norm(full@basis.T,axis=1).max()<=B+1e-8
                refine = data[f"d{n}-{i}"]
                coarse = max(row[0] for row in cases)
                if f in ("H3P", "H4"):
                    coarse = max(coarse, refine["overlap"])
                adjusted = coarse + 24
                if f in refine:
                    adjusted = max(adjusted, refine[f] + 14)
                numbers.append(adjusted)
            rows.append(f"| {n}·{f} | {m} | " + " | ".join(map(str, numbers)) + " |")
    return "\n".join(rows)


if __name__ == "__main__":
    if "--pack" in sys.argv:
        pack()
    doc = json.loads((ROOT / "records.json").read_text())
    for func in (tables, combos):
        block = func(doc)
        if "--verify" in sys.argv:
            assert block in (ROOT / "MAP.md").read_text()
            print(func.__name__, "verified")
        else:
            print(block)
