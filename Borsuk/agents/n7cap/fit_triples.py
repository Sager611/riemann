"""Numerical pair/triple pilots. No verdict on the joint system."""
# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import combinations
from sys import argv, stdout

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
Ints = NDArray[np.int64]
N = 7
HALF = N // 2
ALL = (1 << N) - 1
C = 433 / 625 - 0.00025
DET_FLOOR = 1e-10
LOGIT_CLIP = 30


def rotate(mask: int, shift: int) -> int:
    """Cycle labels by shift."""
    return ((mask << shift) | (mask >> (N - shift))) & ALL


def incidence(masks: list[int]) -> Vec:
    """Make palette incidence rows."""
    rows = [[(m >> i) & 1 for i in range(N)] for m in masks]
    return np.asarray(rows, dtype=np.float64)


def tri_min(g: Vec, a: Ints, b: Ints, d: Ints) -> tuple[Vec, Vec]:
    """Numerically minimize squared norm on each triangle of unit vectors."""
    ab, ad, bd = g[a, b], g[a, d], g[b, d]
    t, u, v = 1 - ab, 1 - ad, 1 + bd - ab - ad
    det = 4 * t * u - v * v
    safe = det > DET_FLOOR
    div = np.where(safe, det, 1.0)
    q, r = u * (2 * t - v) / div, t * (2 * u - v) / div
    p = 1 - q - r
    interior = safe & (p >= 0) & (q >= 0) & (r >= 0)
    edge = np.argmin(np.column_stack((bd, ad, ab)), axis=1)
    midpoint = 0.5 * (edge[:, None] != np.arange(3))
    weights = np.where(interior[:, None], np.column_stack((p, q, r)), midpoint)
    p, q, r = weights.T
    return (p * p + q * q + r * r + 2 * (p * q * ab + p * r * ad + q * r * bd), weights)


class Fit:
    """Radial face and antipodal cap variables with optional C7 restriction."""

    def __init__(self, *, free: bool, quartic: bool = False) -> None:
        """Construct mask orbit and constraint arrays."""
        self.free = free
        self.quartic = quartic
        self.order = 1 if free else N
        reps = [
            a
            for a in range(1, ALL)
            if a == min(rotate(a, k) for k in range(self.order))
        ]
        self.z = [a for a in reps if a.bit_count() <= HALF]
        self.w = reps
        vi = [self.z.index(1 << j) for j in range(N)] if free else [0] * N
        self.vi = np.asarray(vi, dtype=np.int64)
        self.faces = incidence(reps)
        self.regular = (np.eye(N) - 1 / N) * np.sqrt(N / (N - 1))
        masks = range(1, ALL)
        self.size = len(self.z) + len(self.w)
        keys = [(0, a) for a in masks] + [(1, a) for a in masks if a.bit_count() != 1]
        self.keys = keys
        key_id = {k: i for i, k in enumerate(keys)}
        axes = []
        for kind, mask in keys:
            low = kind == 0 and mask.bit_count() > HALF
            m = ALL ^ mask if low else mask
            orbit = self.w if kind else self.z
            rep = min(rotate(m, k) for k in range(self.order))
            idx = orbit.index(rep) + (len(self.z) if kind else 0)
            k = next(k for k in range(self.order) if rotate(rep, k) == m)
            axes.append((idx, k, (-1 if low != bool(kind) else 1)))
        self.idx, self.shift, self.sign = np.asarray(axes, dtype=np.int64).T
        self.cols = (np.arange(N) - self.shift[:, None]) % N
        self.back = (np.arange(N) + self.shift[:, None]) % N
        labels = np.asarray([m for _, m in keys], dtype=np.int64)
        palettes = [ALL ^ m if kind else m for kind, m in keys]
        shared = (labels[:, None] & labels) != 0
        disjoint = (np.asarray(palettes)[:, None] & np.asarray(palettes)) == 0
        kinds = np.asarray([kind for kind, _ in keys], dtype=np.int64)
        same = kinds[:, None] == kinds
        self.low = np.where(shared & same, -C, -2.0)
        self.high = np.minimum(
            np.where(shared & ~same, C, 2.0),
            np.where(disjoint, 2 * C * C - 1, 2.0),
        )
        perms = [
            [key_id[(t, rotate(a, k))] for t, a in keys] for k in range(1, self.order)
        ]
        triples = []
        for a, b, d in combinations(range(len(keys)), 3):
            pa, pb, pd = palettes[a], palettes[b], palettes[d]
            if pa & pb & pd or not ((pa & pb) and (pa & pd) and (pb & pd)):
                continue
            key = (a, b, d)
            if all(key <= tuple(sorted((s[a], s[b], s[d]))) for s in perms):
                triples.append(key)
        self.a, self.b, self.d = np.asarray(triples, dtype=np.int64).T
        self.base = incidence(self.z + self.w)
        self.loops = 0
        self.best = float("inf")
        self.stats = (0.0, 0.0)
        self.worst: tuple[int, int, int, int, int] = (0, 0, 0, 0, 0)
        stdout.write(
            f"{len(keys)} centres, {len(triples)} minimal triples, orbit {self.order}\n",
        )
        stdout.flush()

    def loss(self, flat: Vec) -> tuple[float, Vec]:
        """Pairwise/triple quadratic penalties with envelope derivatives."""
        x = flat.reshape(self.size, N).copy()
        nz = len(self.z)
        if not self.free:
            x[0] = self.base[0]
        wa = np.exp(np.clip(x[nz:], -LOGIT_CLIP, LOGIT_CLIP)) * self.faces
        wa /= wa.sum(axis=1, keepdims=True)
        zz = x[:nz] - x[:nz].mean(axis=1, keepdims=True)
        zn = np.maximum(np.linalg.norm(zz, axis=1, keepdims=True), 1e-16)
        zu = zz / zn
        vi = zu[self.vi] if self.free else self.regular
        wx = wa @ vi
        wn = np.maximum(np.linalg.norm(wx, axis=1, keepdims=True), 1e-16)
        wu = wx / wn
        base = np.concatenate((zu, wu))
        u = base[self.idx[:, None], self.cols] * self.sign[:, None]
        cost, du = self.penalty(u)
        raw = np.zeros_like(base)
        rotated = np.take_along_axis(du, self.back, axis=1) * self.sign[:, None]
        np.add.at(raw, self.idx, rotated)
        rg = raw[nz:]
        rw = (rg - wu * np.sum(rg * wu, axis=1, keepdims=True)) / wn
        if self.free:
            raw[self.vi] += wa.T @ rw
        rz = raw[:nz]
        rz[:] = (rz - zu * np.sum(rz * zu, axis=1, keepdims=True)) / zn
        rz -= rz.mean(axis=1, keepdims=True)
        if not self.free:
            raw[0] = 0
        gr = rw @ vi.T
        active = np.abs(x[nz:]) < LOGIT_CLIP
        raw[nz:] = wa * (gr - np.sum(gr * wa, axis=1, keepdims=True)) * active
        return cost, raw.ravel()

    def penalty(self, u: Vec) -> tuple[float, Vec]:
        """Evaluate pair/triple penalties in unit cap coordinates."""
        g = u @ u.T
        pair = np.minimum(g - self.low, 0) + np.maximum(g - self.high, 0)
        scale = 0.025**2
        if self.quartic:
            cost = float(np.sum(pair**4)) / (8 * scale)
            du = (pair**3) @ u / scale
        else:
            cost = float(np.sum(pair * pair)) / 4
            du = pair @ u
        a, b, d = self.a, self.b, self.d
        cand = g[a, b] + g[a, d] + g[b, d] > (9 * C * C - 3) / 2
        a, b, d = a[cand], b[cand], d[cand]
        mm, ww = tri_min(g, a, b, d)
        gap = np.maximum(0, mm - C * C)
        sel = gap > 0
        aa, bb, dd = a[sel], b[sel], d[sel]
        w = ww[sel]
        mid = u[aa] * w[:, 0, None] + u[bb] * w[:, 1, None] + u[dd] * w[:, 2, None]
        if self.quartic:
            cost += 2 * float(np.sum(gap**4)) / scale
            dg = 16 * (gap[sel, None] ** 3 * mid) / scale
        else:
            cost += 4 * float(gap @ gap)
            dg = 16 * (gap[sel, None] * mid)
        for j, ix in enumerate((aa, bb, dd)):
            np.add.at(du, ix, dg * w[:, j, None])
        self.loops += 1
        err = float(np.max(np.abs(pair))), float(np.max(gap, initial=0.0))
        if max(err) < self.best:
            self.best = max(err)
            self.stats = err
            i, j = np.unravel_index(np.argmax(np.abs(pair)), pair.shape)
            k = int(np.argmax(gap)) if gap.size else 0
            triple = (int(a[k]), int(b[k]), int(d[k])) if gap.size else (0, 0, 0)
            self.worst = (int(i), int(j), *triple)
        if self.loops % 100 == 0:
            stdout.write(f"call {self.loops}: {err}, best {self.stats}\n")
            stdout.flush()
        return cost, du


def lift(cyclic: Fit, fit: Fit, data: Vec) -> Vec:
    """Expand one cyclic fit into unconstrained label coordinates."""
    rows = data.reshape(cyclic.size, N).copy()
    rows[0] = cyclic.base[0]
    out = np.zeros_like(fit.base)
    for source, target, si, ti in (
        (cyclic.z, fit.z, 0, 0),
        (cyclic.w, fit.w, len(cyclic.z), len(fit.z)),
    ):
        for j, mask in enumerate(target):
            rep = min(rotate(mask, k) for k in range(N))
            shift = next(k for k in range(N) if rotate(rep, k) == mask)
            out[ti + j] = np.roll(rows[si + source.index(rep)], shift)
    return out


def main() -> None:
    """Run a deterministic, iteration-capped fit."""
    warm = argv[1:] == ["--warm"]
    fit = Fit(free=bool(argv[1:]), quartic=warm)
    rng = np.random.default_rng(20261209)
    if warm:
        cyclic = Fit(free=False)
        data = solve(cyclic, rng, steps=900)
        x = lift(cyclic, fit, data)
        x += 0.005 * rng.normal(size=x.shape)
    else:
        x = None
    solve(fit, rng, start=x, steps=1900 if warm else 900)


def solve(
    fit: Fit,
    rng: np.random.Generator,
    *,
    steps: int,
    start: Vec | None = None,
) -> Vec:
    """Fit using L-BFGS, with a directional derivative check."""
    if start is None:
        start = fit.base.copy()
        nz = len(fit.z)
        start[:nz] += 0.18 * rng.normal(size=start[:nz].shape)
        start[nz:] = 0.12 * rng.normal(size=start[nz:].shape)
    flat = start.ravel()
    h = rng.normal(size=flat.shape)
    h /= np.linalg.norm(h)
    _, g = fit.loss(flat)
    step = 1e-6
    secant = (fit.loss(flat + step * h)[0] - fit.loss(flat - step * h)[0]) / (2 * step)
    if abs(secant - g @ h) > 1e-6 * (1 + abs(secant)):
        msg = f"pilot gradient mismatch: {secant} versus {g @ h}"
        raise ArithmeticError(msg)
    res = minimize(
        fit.loss,
        flat,
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": steps, "gtol": 1e-10, "ftol": 1e-13},
    )
    stdout.write(f"status {res.status}, iterations {res.nit}, best {fit.stats}\n")
    worst = [fit.keys[i] for i in fit.worst]
    stdout.write(f"worst pair then triple (kind, membership): {worst}\n")
    return np.asarray(res.x, dtype=np.float64)


if __name__ == "__main__":
    main()
