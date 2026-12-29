"""Transport both 16k label stencils in their archived Cartesian frames."""

import gzip
import json
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukanchor4"
A = NDArray[np.float64]
EDGES = list(zip(*np.triu_indices(4, 1), strict=True))


def target(kind: str, step: int = 0) -> tuple[A, A, A]:
    data = json.loads(gzip.decompress((OLD / "points.gz").read_bytes()))
    sites, x = data["2-" + kind]
    p = np.array(sites, dtype=float) * 1e-13
    s = 0.360 if kind == "regular" else 0.357
    s -= step * 0.003
    a = 16 * (0.375 - s)
    d = (
        np.full(6, a / 6)
        if kind == "regular"
        else np.array([a / (1 - a / 2), 0.0, 0.0, 0.0, 0.0, 0.0])
    )
    # Match the polar frame of the archived sample. Its original regular S is .357.
    D = np.ones((4, 4)) - np.eye(4)
    for (i, j), v in zip(EDGES, d, strict=True):
        D[i, j] = D[j, i] = 1 - v
    P = np.eye(4) - 0.25
    e, W = np.linalg.eigh(-0.5 * P @ D @ P)
    B = (W[:, 1:] * np.sqrt(e[1:])) @ W[:, 1:].T
    u, _, v = np.linalg.svd(B.T @ p, full_matrices=False)
    y = B @ u @ v
    return d, y, np.array(x) / 1e7


def write(kind: str, step: int = 0, center: bool = False) -> None:
    d, sites, x = target(kind, step)
    _, k, _, labels = json.loads((OLD / f"dense-{kind}.json").read_text())
    assert k == kind and len(labels) == len(x) == 16000
    if center:
        origin = np.linalg.pinv(2 * sites) @ np.sum(sites**2, axis=1)
        x[:, :3] += origin
    key = "centre" if center else kind
    with (ROOT / f"{key}{step}.in").open("w") as f:
        np.savetxt(f, d[None], fmt="%.16g")
        np.savetxt(f, sites, fmt="%.16g")
        np.savetxt(f, np.linalg.pinv(sites.T).T, fmt="%.16g")
        f.write(str(len(x)) + "\n")
        np.savetxt(f, x, fmt="%.9g")
        f.write(labels + "\n")


if __name__ == "__main__":
    for kind in ("regular", "one"):
        write(kind)
    write("one", center=True)
