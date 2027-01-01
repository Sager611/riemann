"""Buffered numerical max–min search for the R_n pilot; see RESULT.md."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from time import monotonic
from typing import TypeAlias

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Arr: TypeAlias = NDArray[np.float64]
Scalar: TypeAlias = float | int | str
Record: TypeAlias = dict[str, Scalar | list[float] | list[list[float]]]
ROOT = Path(__file__).resolve().parent
NS = (4, 6, 8, 12)
SLABS = ((.322, .3277, .30), (.3277, .331, .29), (.331, 1 / 3, .285))
W = np.deg2rad(120.04)
PAD = 2e-8
FIELDS = ("n", "slab", "minimum", "word", "r", "g", "gap0", "gap1", "gap2",
          "site_norm2_excess", "site_d2_excess", "site_contact_d2_excess",
          "contact_d2_excess", "height_shortfall", "window_deg_excess",
          "triangle_gap_deg_excess", "restart", "retraction", "completed",
          "apex_weight_max", "r_position")
TWO_PI = 2 * np.pi
D2_CAP = 1 - PAD


class Model:
    def __init__(self, n: int, slab: int, word: str, edge: int | None):
        self.n, self.slab, self.word, self.edge = n, slab, word, edge
        self.lo, self.hi, self.g = SLABS[slab]
        self.m = 4 * n
        self.pair = np.arange(self.m).reshape(-1, 2)
        self.left, self.right = self.pair.T
        self.starts = np.repeat([np.deg2rad(120 * (j / n + k))
                                 for j in range(n) for k in range(3)
                                 if k != int(word[j])], 2)
        self.bounds = [(-.59, .59), (-.59, .59), (self.g + PAD, .59),
                       (PAD, W - PAD)] * self.m + [(0., 1.), (0., 1.), (0., 1.)]
        if edge is not None:
            self.bounds[-2] = (0., 0.)

    def triangle(self, z: Arr) -> tuple[float, Arr, Arr, Arr, Arr]:
        t, s, q = z[-3:]
        r = self.lo + (self.hi - self.lo) * t
        a = np.arccos(1 - .5 / r)
        a_r = -.5 / (r * r * np.sin(a))
        u = np.array([s, (1 - s) * q, (1 - s) * (1 - q)])
        du_s, du_q = np.array([1., -q, q - 1]), np.array([0., 1 - s, s - 1])
        if self.edge is not None:
            u, du_s, du_q = (np.roll(v, self.edge) for v in (u, du_s, du_q))
        e = 3 * a - TWO_PI
        gaps = a - e * u
        bearings = np.array([0., gaps[0], gaps[0] + gaps[1]])
        dv = np.array([a_r * (1 - 3 * u), -e * du_s, -e * du_q])
        db = np.column_stack((np.zeros(3), dv[:, 0], dv[:, :2].sum(axis=1)))
        return r, gaps, u, bearings, db

    def geometry(self, z: Arr) -> tuple[float, Arr, Arr, Arr, Arr, Arr, Arr]:
        r, gaps, u, bearings, db = self.triangle(z)
        v = z[:-3].reshape(-1, 4)
        angles = self.starts + v[:, 3]
        dirs = np.column_stack((np.cos(angles), np.sin(angles)))
        X = np.zeros((self.m + 3, 4))
        X[:self.m, :2] = v[:, :2]
        X[:self.m, 2:] = v[:, 2, None] * dirs
        X[self.m:, :2] = np.sqrt(r) * np.column_stack((np.cos(bearings), np.sin(bearings)))
        return r, gaps, u, angles, db, dirs, X

    def objective(self, z: Arr, target2: float) -> tuple[float, Arr]:
        r, _, _, _, db, dirs, X = self.geometry(z)
        norms = np.einsum("ij,ij->i", X, X)
        d2 = norms[:, None] + norms - 2 * (X @ X.T)
        e = np.maximum(d2 - D2_CAP, 0.)
        e[self.m:, self.m:] = 0.
        short = np.minimum(d2[self.left, self.right] - target2, 0.)
        e[self.left, self.right] += short
        e[self.right, self.left] += short
        outside = np.maximum(norms[:self.m] - r + PAD, 0.)
        loss = .125 * np.einsum("ij,ij->", e, e) + .25 * (outside @ outside)
        dx = e.sum(axis=1)[:, None] * X - e @ X
        dx[:self.m] += outside[:, None] * X[:self.m]
        site = dx[:self.m]
        contact = X[self.m:, :2]
        cg = dx[self.m:, :2]
        grad = np.empty_like(z)
        grad[:-3].reshape(-1, 4)[:] = np.column_stack(
            (site[:, :2], np.einsum("ij,ij->i", site[:, 2:], dirs),
             X[:self.m, 2] * site[:, 3] - X[:self.m, 3] * site[:, 2]))
        grad[-3:] = db @ (contact[:, 0] * cg[:, 1] - contact[:, 1] * cg[:, 0])
        grad[-3] += ((contact * cg).sum() / (2 * r) - .5 * outside.sum())
        grad[-3] *= self.hi - self.lo
        return float(loss), grad

    def start(self, seed: int, mode: int, warm: Arr | None) -> Arr:
        rng = np.random.default_rng(seed)
        v = np.empty((self.m, 4))
        offsets = rng.uniform(.002, .24, (2 * self.n, 2))
        v[::2, 3], v[1::2, 3] = offsets[:, 0], W - offsets[:, 1]
        phases = rng.uniform(0, TWO_PI, 2 * self.n)
        if mode % 4 == 1:
            phases = self.starts[::2] + rng.uniform(-.3, .3)
        if mode % 4 == 2:
            phases = np.full(2 * self.n, rng.uniform(0, TWO_PI))
        dirs = np.column_stack((np.cos(phases), np.sin(phases)))
        ends = rng.uniform(.16, .30, (2 * self.n, 2))
        v[::2, :2], v[1::2, :2] = dirs * ends[:, :1], -dirs * ends[:, 1:]
        v[:, 2] = rng.uniform(max(self.g + .02, .38), .51, self.m)
        if warm is not None:
            v = warm[:-3].reshape(-1, 4) + rng.normal(0., .045, v.shape)
        shape = rng.dirichlet([1.25, 1.25, 1.25])
        tri = ([.08, .50, .92][mode % 3], shape[0], shape[1] / (1 - shape[0]))
        z = np.r_[v.ravel(), tri]
        limits = np.array(self.bounds)
        return np.clip(z, limits[:, 0], limits[:, 1])

    def witness(self, z: Arr, restart: int) -> Record:
        r, gaps, u, angles, _, dirs, X = self.geometry(z)
        # Keep bearings fixed and move each site towards safe (0,0,h0*dir).
        h0 = self.g + .005
        Y = X.copy()
        Y[:self.m, :2] = 0.
        Y[:self.m, 2:] = h0 * dirs
        iu, ju = np.triu_indices(len(X), 1)
        keep = iu < self.m
        ii, jj = iu[keep], ju[keep]
        norms = (X[:self.m] ** 2).sum(axis=1)
        nz = (X[ii] - X[jj])
        d2 = (nz * nz).sum(axis=1)
        yn = (Y[:self.m] ** 2).sum(axis=1)
        yz = Y[ii] - Y[jj]
        yd2 = (yz * yz).sum(axis=1)
        alpha = max(0., float(np.max((norms - r + PAD) / np.maximum(norms - yn, 1e-12))),
                    float(np.max((d2 - D2_CAP) / np.maximum(d2 - yd2, 1e-12))))
        assert 0. <= alpha < 1.
        if alpha > 0.:
            alpha = min(1., alpha + 2e-12)
            X += alpha * (Y - X)
        delta = X[self.left] - X[self.right]
        minimum = float(np.sqrt(np.einsum("ij,ij->i", delta, delta).min()))
        v = z[:-3].reshape(-1, 4)
        heights = (1 - alpha) * v[:, 2] + alpha * h0
        sites = np.column_stack((X[:self.m, :2], heights, np.rad2deg(angles)))
        d = X[iu] - X[ju]
        excess = np.einsum("ij,ij->i", d, d) - 1.
        gap_deg = np.rad2deg(gaps)
        ang_off = np.rad2deg(angles - self.starts)
        a_deg = np.rad2deg(np.arccos(1 - .5 / r))
        return dict(n=self.n, slab=self.slab, minimum=minimum, word=self.word, r=float(r),
                    g=self.g, gap0=float(gap_deg[0]), gap1=float(gap_deg[1]),
                    gap2=float(gap_deg[2]), sites=sites.tolist(), weights=u.tolist(),
                    site_norm2_excess=float((X[:self.m] ** 2).sum(axis=1).max() - r),
                    site_d2_excess=float(excess[ju < self.m].max()),
                    site_contact_d2_excess=float(excess[(iu < self.m) & (ju >= self.m)].max()),
                    contact_d2_excess=float(excess[iu >= self.m].max()),
                    height_shortfall=float(self.g - heights.min()),
                    window_deg_excess=float(max(-ang_off.min(), ang_off.max() - 120.04)),
                    triangle_gap_deg_excess=float(max(gap_deg.max() - a_deg,
                                                       360 - 2 * a_deg - gap_deg.min())),
                    restart=restart, retraction=alpha,
                    apex_weight_max=float(u.max()), r_position=float(z[-3]))


def omissions(n: int, slab: int) -> list[str]:
    rng = np.random.default_rng(945301 + 100 * n + slab)
    words = ["2" * n] * 4
    words += ["".join(str((j + off) % 3) for j in range(n)) for off in (0, 1)]
    words += ["".join(str(2 * j // n) for j in range(n))]
    while len(words) < 12:
        word = "".join(str(i) for i in rng.integers(0, 3, n))
        if word not in words and len(set(word)) > 1:
            words.append(word)
    return words


def save(best: dict[str, Record], structured: dict[str, Record], varied: dict[str, Record]) -> None:
    for name, rows in (("best", best), ("structured", structured), ("varied", varied)):
        path = ROOT / f"{name}.json"
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(rows, separators=(",", ":"), allow_nan=False) + "\n")
        tmp.replace(path)
    with (ROOT / "pilot.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, FIELDS, dialect="excel-tab", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(best.values())


def run() -> None:
    since = monotonic()
    best: dict[str, Record] = {}
    structured: dict[str, Record] = {}
    varied: dict[str, Record] = {}
    # Interleave radii within n; save at every restart for crash recovery.
    for n in NS:
        for slab in range(len(SLABS)):
            key = f"{n}-{slab}"
            warm: Arr | None = None
            for restart, word in enumerate(omissions(n, slab)):
                edge = {2: 0, 5: 1, 9: 2}.get(restart)
                m = Model(n, slab, word, edge)
                seed = 12081 + 1000 * n + 100 * slab + restart
                z = m.start(seed, restart, warm if restart == 3 else None)
                if (n, slab, restart) == (4, 0, 0):
                    rng = np.random.default_rng(1)
                    direction = rng.normal(size=z.shape)
                    direction /= np.linalg.norm(direction)
                    f, grad = m.objective(z, .99993**2)
                    fd = (m.objective(z + 1e-6 * direction, .99993**2)[0] -
                          m.objective(z - 1e-6 * direction, .99993**2)[0]) / 2e-6
                    assert np.isfinite(f) and abs(fd - grad @ direction) < 1e-7
                pick = m.witness(z, restart)
                target = .99993
                upper = float(np.sqrt(D2_CAP) - 5e-9)
                for step in range(7):
                    res = minimize(m.objective, z, args=(target * target,), jac=True,
                                   bounds=m.bounds, method="L-BFGS-B",
                                   options=dict(maxiter=650 if step == 0 else 520, maxcor=12,
                                                ftol=2e-17, gtol=1e-10))
                    z = res.x
                    w = m.witness(z, restart)
                    if float(w["minimum"]) > float(pick["minimum"]):
                        pick = w
                    lower = float(pick["minimum"])
                    if lower >= upper - 1e-8:
                        break
                    if float(w["minimum"]) >= target - 6e-8:
                        target = .5 * (lower + upper)
                    else:
                        upper = min(upper, target + 1e-7)  # search heuristic, not a bound on R_n
                        target = lower + .35 * (upper - lower)
                subset = structured if restart < 4 else varied
                pick["completed"] = restart + 1
                if key not in subset or float(pick["minimum"]) > float(subset[key]["minimum"]):
                    subset[key] = pick.copy()
                if key not in best or float(pick["minimum"]) > float(best[key]["minimum"]):
                    best[key] = pick.copy()
                    if restart < 4:
                        warm = z.copy()
                best[key]["completed"] = restart + 1
                save(best, structured, varied)
                print(key, restart, word, f'{float(pick["minimum"]):.10f}',
                      f'{monotonic() - since:.1f}', flush=True)


if __name__ == "__main__":
    run()
