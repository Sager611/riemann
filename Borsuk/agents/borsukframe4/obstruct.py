"""Verify a unit-threshold obstruction on a centred k-chord lens by direct CNF and DRAT."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from bound import KISSAT, colorable, distances, pointset
from paint import I64, ROOT, SCALE, dirs

DRAT = os.environ.get("DRAT_TRIM", "drat-trim")
if not __debug__:
    raise RuntimeError("run with assertions")


def surface(k: int, n: int) -> I64:
    # Oversample near the seams by keeping the outer ball active and clamping
    # the first k coordinates until the remaining radial budget fits.
    x = dirs(n, 2661).copy()
    margin = 0.384 - 1e-6
    L = 0.366 - 1e-6
    lock = np.zeros_like(x, dtype=bool)
    for _ in range(k):
        x = np.where(
            lock,
            x,
            np.sqrt((L - ((x * lock) ** 2).sum(1)) / ((x * ~lock) ** 2).sum(1))[:, None] * x,
        )
        lock[:, :k] |= np.abs(x[:, :k]) >= margin
        x[lock] = np.sign(x[lock]) * margin
    x = np.where(
        lock, x, np.sqrt((L - ((x * lock) ** 2).sum(1)) / ((x * ~lock) ** 2).sum(1))[:, None] * x
    )
    return np.unique(np.rint(SCALE * x).astype(np.int64), axis=0)


def verify(x: I64, k: int) -> None:
    assert x.ndim == 2 and x.shape[1] == 4 and np.abs(x).max() < SCALE
    q = (x * x).sum(1)
    assert 500 * int(q.max()) <= 183 * SCALE**2
    assert (q[:, None] + SCALE * np.abs(x[:, :k])).max() <= 3 * SCALE**2 // 4


def cnf(x: I64, f: Path) -> int:
    # Build edges without a floating distance comparison. Use colour symmetry
    # by ordering the vertices with a greedily chosen clique first.
    edges = []
    n = len(x)
    for i in range(n):
        edges.append(set(map(int, np.flatnonzero(((x[i] - x) ** 2).sum(1) > 10**14))))
    clique: list[int] = []
    for i in sorted(range(n), key=lambda j: -len(edges[j])):
        if all(j in edges[i] for j in clique):
            clique.append(i)
    order = clique + [i for i in range(n) if i not in clique]
    count = sum(map(len, edges)) // 2
    with f.open("w") as stream:
        stream.write(f"p cnf {n * 5} {n + 5 * count}\n")
        for idx, i in enumerate(order):
            stream.write(" ".join(str(5 * i + 1 + j) for j in range(min(idx + 1, 5))) + " 0\n")
            for j in sorted(edges[i]):
                if j >= i:
                    break
                for a in range(1, 6):
                    stream.write(f"-{5 * i + a} -{5 * j + a} 0\n")
    return count


def certify(path: Path, k: int) -> None:
    x = np.loadtxt(path, dtype=np.int64)
    verify(x, k)
    if path.stem.endswith("-355"):
        assert int((x * x).sum(1).max()) * 1000 <= 355 * SCALE**2
    inst, proof = ROOT / "unit.cnf", ROOT / "unit.drat"
    try:
        count = cnf(x, inst)
        plain = k==3 or path.stem.endswith("-355")
        args = ["--plain"] if plain else []
        z = subprocess.run([KISSAT, "-q", *args, inst, proof], text=True, capture_output=True, timeout=140)
        assert z.returncode == 20 and "s UNSATISFIABLE" in z.stdout, (z.returncode, z.stderr[:150])
        print(path.name, count, "direct UNSAT", flush=True)
        mode = ["-f","-p","-U","-w"] if plain else []
        check = subprocess.run([DRAT, inst, proof,*mode], capture_output=True, timeout=180 if plain else 420)
        assert check.returncode == 0 and b"s VERIFIED" in check.stdout, check.stdout[-220:]
        print(path.name, len(x), count, "DRAT VERIFIED", flush=True)
    finally:
        inst.unlink(missing_ok=True)
        proof.unlink(missing_ok=True)


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1].endswith(".txt"):
        path = ROOT / sys.argv[1]
        certify(path, int(path.stem.split("-")[1]))
    elif len(sys.argv) == 1:
        for path in sorted(ROOT.glob("unit-*.txt")):
            certify(path, int(path.stem.split("-")[1]))
    else:
        k = int(sys.argv[1])
        x = surface(k, 1200) if k > 1 else pointset(k, 5, 1200)
        verify(x, k)
        result = colorable(distances(x), 1000, 13000)
        print(k, len(x), result, flush=True)
        if result[0] == "U":
            np.savetxt(ROOT / f"unit-{k}.txt", x, fmt="%d")
