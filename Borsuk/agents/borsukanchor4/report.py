"""Report sample brackets and label alignment to the old ordered rule."""

import gzip
import json
import subprocess
import sys
from itertools import permutations

import numpy as np
from anchor import (
    I64,
    KINDS,
    KISSAT,
    RADII,
    ROOT,
    colorable,
    distances,
    lens,
    lower,
    verify_lens,
)


def verify(x: I64, labels: str, t: int) -> None:
    assert len(x) == len(labels) and set(labels) == set("01234")
    assert x.min() > -(10**7) and x.max() < 10**7
    a = np.frombuffer(labels.encode(), dtype=np.uint8) - 48
    for i in range(5):
        h = x[a == i]
        for j in range(0, len(h), 64):
            d = h[j : j + 64, None] - h
            assert int((d * d).sum(axis=2).max()) <= (10000 * t) ** 2


def stats(
    x: I64,
    r: str,
    name: str,
    labels: str,
    frame: list[list[int]] | None = None,
) -> tuple[int, int]:
    p = lens(r, name)[0] if frame is None else np.array(frame) / 1e13
    a = np.frombuffer(labels.encode(), dtype=np.uint8) - 48
    u, _, v = np.linalg.svd((np.eye(4) - 0.25) @ p[:, :3], full_matrices=False)
    score = x[:, :3] @ (u @ v).T
    zs = -np.diff(np.sort(-score, axis=1), axis=1)
    baseline = np.argmax(score, axis=1)
    z = -zs
    cut = x[:, 3] - z @ np.array([0.44722252, 0.44341916, 0.20698235]) >= 0.00509663 * 10**7
    baseline[cut] = 4
    matrix = np.zeros((5, 5), int)
    np.add.at(matrix, (a, baseline), 1)
    align = max(permutations(range(5)), key=lambda b: sum(matrix[j, k] for j, k in enumerate(b)))
    actual = np.array(align)[a]
    mismatch = actual != baseline
    off = mismatch & (actual != 4) & (baseline != 4)
    return int(mismatch.sum()), int(off.sum())


def one(i: int, kind: str, proof: bool) -> None:
    f = ROOT / "graph" / f"{i}-{kind}.json"
    r, name, results, trials = json.loads(f.read_text())
    assert r == RADII[i] and name == kind and trials[-1][1] == "U"
    frame, rows = json.loads(gzip.decompress((ROOT / "points.gz").read_bytes()))[f"{i}-{name}"]
    x = np.array(rows, np.int64)
    assert x.shape == (16000 if i == 2 and name in ("regular", "one") else 5000, 4)
    verify_lens(r, name, x, frame)
    if len(x) == 16000:
        rr, kind0, val, col = json.loads((ROOT / f"dense-{name}.json").read_text())
        assert (r, name) == (rr, kind0)
        verify(x, col, val)
    x = x[:5000]
    a, b = results
    verify(x[:1200], a[1], a[0])
    verify(x, b[1], b[0])
    m, c = stats(x, r, name, b[1], frame)
    t = trials[-1][0]
    if proof:
        assert colorable(distances(x[:1200]), t, 10000)[0] == "U"
        cnf = ROOT / "far.cnf"
        try:
            lower(x[:1200], t, cnf)
            run = subprocess.run([KISSAT, "-q", cnf], capture_output=True, timeout=60)
            assert run.returncode == 20 and b"UNSATISFIABLE" in run.stdout
        finally:
            cnf.unlink(missing_ok=True)
    print(
        f"| {r} | {name} | {t / 1000:.3f} | {a[0] / 1000:.3f} | {b[0] / 1000:.3f} | {m} | {c} |",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    if len(sys.argv) > 2:
        one(int(sys.argv[1]), sys.argv[2], True)
    else:
        for i in range(3):
            for name in KINDS:
                if "--verify" in sys.argv:
                    subprocess.run([sys.executable, "-B", __file__, str(i), name], check=True)
                else:
                    one(i, name, False)
