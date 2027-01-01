"""Direct continuous and shared adaptive support panels. Numerical estimates only."""

from __future__ import annotations

import sys
import time
from collections.abc import Iterator
from pathlib import Path

import numpy as np

from model import ROOT, WORK, A, axes, frames, numbers, prep, score, test

# model adds the sibling support modules to sys.path.
# isort: split
import cases
import core
import test as repo
from cases import paired, polar
from core import Case
from scipy.spatial.distance import cdist

core.WORK = cases.WORK = WORK
assert Path(repo.__file__).resolve().parent == ROOT.parent / "borsukweight4"


def records() -> Iterator[Case]:
    keys = set()
    for path in ("stress", "holdout", "confirm"):
        keys.update((ROOT.parent / f"borsukweight4/{path}.txt").read_text().splitlines())
    yield from repo.named(keys)
    from extra import cyclic

    for r in (0.345, 0.366):
        yield cyclic(r)
    for name in ("simplex4", "simplex5", "short", "opposite"):
        yield polar(0.366, name, 547)
    for key in ("lift", "power", "cap"):
        xs = list(c for c in cases.blockers() if c.key.startswith(key))
        if xs:
            yield max(xs, key=lambda c: len(c.x))


def fixed(kind: int, r: float, p: A) -> dict[str, A]:
    return prep(p, kind, r)


def support_set(c: Case, p: A) -> tuple[dict[str, A], float]:
    n = len(p)
    d = np.hstack((p, axes(p, "edge"), axes(p, "mid")))
    z = paired(c, 25 * n, 40985, d.reshape(-1, 4).copy())
    y = z.x[len(c.x) :].reshape(n, 25, 2, 4)
    assert np.abs(y[:, :, 0] - y[:, :, 1] - d).max() < 1e-8
    for i in range(0, len(z.x), 64):
        if cdist(z.x[i : i + 64], z.x, "sqeuclidean").max() > 1 + 2e-8:
            raise ValueError(f"joint distance failed {c.key}")
    v = y[:, :5].transpose(0, 2, 1, 3).reshape(n, 10, 4)
    e = y[:, 5:15].reshape(n, 20, 4)
    m = y[:, 15:].reshape(n, 20, 4)
    r = float((c.x * c.x).sum(1).max())
    k = c.contacts
    if k == 0 or k > 10:
        k = 0
    contacts = c.x[:k]
    if k and (np.abs((contacts * contacts).sum(1) - r) > 1e-6).any():
        k = 0
    a = np.broadcast_to(c.x[:k], (n, k, 4))
    return {
        "v": v,
        "vc": np.hstack((v, a)),
        "ve": np.hstack((v, e)),
        "vm": np.hstack((v, m)),
        "vce": np.hstack((v, a, e)),
        "vcm": np.hstack((v, a, m)),
        "vem": np.hstack((v, e, m)),
        "vcem": np.hstack((v, a, e, m)),
    }, r


def process(name: str, r: float, p: A, data: dict[str, A], out: Path, depth: int) -> None:
    w = score(p, data["v"])
    t: dict[str, A] = {}
    for key, x in data.items():
        t[key] = test(p, x, r, depth)
    np.savez_compressed(WORK / (out.stem + "-" + name + ".npz"), p=p, w=w, x=data["vcem"], **t)
    for key, u in t.items():
        lower = numbers(u[:, 0], w)
        upper = numbers(u[:, 0] + u[:, 1], w)
        for key2, q in t.items():
            if set(key) <= set(key2):
                assert np.all(u[:, 0] + u[:, 1] >= q[:, 0])
        with out.open("a") as f:
            print(
                name,
                f"{r:.9f}",
                key,
                len(w),
                data[key].shape[1],
                *(
                    f"{float(v):.7f}"
                    for v in (
                        w.mean(),
                        w.sum() ** 2 / (w @ w),
                        u[:, 2].mean(),
                        u[:, 1].mean(),
                        *lower,
                        *upper,
                    )
                ),
                sep="\t",
                file=f,
            )


def run(group: str, N: int, seed: int, depth: int) -> None:
    p = frames(N, seed)
    t0 = time.monotonic()
    out = ROOT / f"{group}.tsv"
    out.write_text(
        "body\tr\tset\tframes\tpoints\tmeanW\tESS\trigid\tamb"
        + "".join(
            "\t" + x + y
            for y in ("Lo", "Hi")
            for x in ("mean", "pGood", "loss", "credit", "ratio", "weighted", "se")
        )
        + "\n"
    )
    if group == "CONTROL":
        for k, r in [(0, 1 / 3), (1, 0.366), (2, 0.366)]:
            process(f"m{k}", r, p, fixed(k, r, p), out, depth)
            print(k, "done", time.monotonic() - t0, flush=True)
    else:
        for i, c in enumerate(records()):
            name = c.key.replace(" ", "_")
            print(i, name, round(time.monotonic() - t0, 2), flush=True)
            data, r = support_set(c, p)
            process(name, r, p, data, out, depth)


if __name__ == "__main__":
    run(sys.argv[1], *[int(v) for v in sys.argv[2:]])
