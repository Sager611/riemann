"""Control archive: earlier certificates, capped completion sets, and a rational crux split."""

import gzip
import json
import os
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent
A = NDArray[np.float64]
IntArray = NDArray[np.int64]
Vec = tuple[Q, ...]
Z = Q()
GR = 10**9
BANK = ROOT / "bank"
WORK = ROOT / "work"
WORK.mkdir(exist_ok=True)
if not __debug__:
    raise RuntimeError("use assertions")


def crux(k: int) -> list[Vec]:
    """Two bottom contact sites retain unit separation; split the north pole."""
    d = json.loads((BASE / "cex4" / "out" / "tstar_r333_cert.json").read_text())
    t = Q(1732050807568, 10**12)
    R = (t + 1 / t) / 4
    h = (t - 1 / t) / 4
    assert 3 * R * R < 1 and h * h + Q(1, 4) == R * R
    a = Q(1, 10**9)
    u = R * (1 - a * a) / (1 + a * a)
    b = R * 2 * a / (1 + a * a)
    p = [(-Q(1, 2), -h, Z, Z), (Q(1, 2), -h, Z, Z), (Z, u, b, Z)]
    if k == 4:
        p.append((Z, u, -b, Z))
    elif k == 5:
        for sign in (-1, 1):
            p.append((Z, u, -3 * b / 5, sign * 4 * b / 5))
    else:
        raise ValueError(k)
    for row in d["points"][3:]:
        assert all(Q(v) == 0 for _, v in row)
        p.append(tuple(Q(v) * Q(99999999, 10**8) for v, _ in row))
    return p


def prior5(name: str) -> list[Vec]:
    d = json.loads((BASE / "low5" / "exact" / (name + ".json")).read_text())
    return [tuple(map(Q, row)) for row in d["contacts"]] + [
        tuple(Q(v, int(d["SCALE"])) for v in row) for row in d["points"]
    ]


def nn(x: A, n: int, initial: int) -> IntArray:
    if n >= len(x):
        return np.arange(len(x))
    q = (x * x).sum(1)
    ids = []
    d = np.full(len(x), 1.0e20)
    for i in range(n):
        best = i if i < initial else int(np.argmax(d))
        ids.append(best)
        d = np.minimum(d, q + q[best] - 2 * x @ x[best])
    return np.array(ids)


def save(name: str, x: A, k: int, n: int = 80, r: float | None = None) -> None:
    assert x.shape[1] == 4 and np.isfinite(x).all()
    q = (x * x).sum(1)
    r = r if r is not None else float(q[0])
    assert np.max(q) <= r + 1.0e-5, (name, q.max(), r)
    ids = nn(x, n, k)
    v = x[ids]
    d = (v * v).sum(1)
    assert (d[:, None] + d[None, :] - 2 * v @ v.T).max() <= 1 + 1e-5, name
    y = np.rint(v * GR).astype(np.int64)
    assert y.min() > -GR and y.max() < GR
    data = [k, r, y.tolist()]
    (BANK / (name + ".json")).write_text(json.dumps(data, separators=(",", ":")) + "\n")


def bank4() -> None:
    # Separate old namespaces to avoid two different modules named exact.
    sys.path.insert(0, str(BASE / "borsukcap4"))
    from rings import inputs
    from stencil import maximal, positions

    pts = positions()
    for name, p, x in inputs():
        save("cap-" + name, np.array(x, float), len(p))
    stencil = np.array(
        [[float(a) + float(b) / np.sqrt(3) for a, b in zip(u, v, strict=True)] for u, v in pts]
    )
    groups = list(maximal(pts))
    assert len(groups) == 405
    for i, ids in enumerate(groups):
        save(f"ball-{i:03d}", stencil[ids], 4)


def bank_lift() -> None:
    sys.path.insert(0, str(BASE / "borsuklift4"))
    from exact import decode

    for name, row in json.loads((BASE / "borsuklift4" / "tests.json").read_text()).items():
        c = decode(row)
        save("lift-" + name, np.array(c.p + c.x, float), 4, n=110)


def bank5() -> None:
    for f in sorted((BASE / "open5b" / "certs").rglob("*.json")):
        d = json.loads(f.read_text())
        if "contacts5" not in d or not ("x" in d or "blockers" in d):
            continue
        pts = d["contacts5"]
        for blk in d.get("blockers", [d]):
            pts = pts + blk["x"] + blk["y"]
        x = np.array([list(map(Q, v)) for v in pts], float)
        assert np.max(np.abs(x.sum(1))) < 1.0e-10
        basis = np.linalg.qr(np.eye(5)[:, :4] - 0.2)[0]
        save("open5b-" + f.stem, x @ basis, 5)
    for f in sorted((BASE / "open5" / "kkm").glob("certx_pow*.json")):
        d = json.loads(f.read_text())
        pts = d["contacts"] + d["x"] + d["y"]
        x = np.array([list(map(Q, v)) for v in pts], float)
        save("pow-" + f.stem, x, 5)
    save("low5-crux", np.array(prior5("crux5_r333"), float), 5)


def other() -> None:
    for f in sorted((BASE / "borsukcomplete45" / "data").glob("*.gz")):
        d = json.loads(gzip.decompress(f.read_bytes()))
        x = np.array(d[6], float) / 10**7
        save("complete-" + f.stem, x, len(d[5]))
    sys.path.insert(0, str(BASE / "borsukarc4"))
    os.chdir(BASE / "borsukarc4")
    from core import cases

    for name, rows in cases().items():
        for seed in [191, 747]:
            f = BASE / "borsukarc4" / "data" / f"{name}-{seed}.gz"
            x = np.loadtxt(f, delimiter=None) / np.sqrt(3) * 1.0e-8
            save(f"arc-{name}-{seed}", x, 3)
            if seed == 191:
                save(f"arc-core-{name}", x[: len(rows)], 3, 500)
    for k in (4, 5):
        save(f"split{k}", np.array(crux(k), float), k)


if __name__ == "__main__":
    BANK.mkdir(exist_ok=True)
    for key in sys.argv[1:]:
        {"cap": bank4, "lift": bank_lift, "five": bank5, "other": other}[key]()
        print(key, len(list(BANK.glob("*.json"))), flush=True)
