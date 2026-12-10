# /// script
# dependencies = ["numpy", "scipy"]
# ///
"""Bounded numerical target continuation, with optional Boolean-only lift."""

# ruff: noqa: INP001
import argparse
import json
import sys
from pathlib import Path
from typing import Final

import numpy as np
from scipy.optimize import minimize  # type: ignore[import-untyped]
from separate import ROOT, Result, Vec, full_batch, model

from check_exchange import exchange
from pilot import normalize, pull, softmax  # noqa: E402
from verify_strong import cuts  # noqa: E402

N: Final = model.N
UNIT: Final = 10**9
MASS: Final = 10**8
STOP: Final = 1e-9
MAX_ROUNDS: Final = 12


class Lift(model.Fit):
    """Keep the simplex and radial witnesses in H; lift only Boolean rays."""

    def __init__(self, extra: int, c: float) -> None:
        """Reuse the pair intervals and cut evaluator independently of dimension."""
        super().__init__("joint", free=True, c=c)
        self.extra = extra
        self.width = N + extra
        key = {cap: i for i, cap in enumerate(self.keys)}
        self.active = {model.padded(sorted(key[t] for t in cut)) for cut in cuts()}
        self.prepare()

    def centres(self, x: Vec) -> tuple[Vec, Vec, Vec, Vec, Vec]:
        """Return cap unit vectors and intermediates for exact gradients."""
        tab = x.reshape(-1, self.width)
        axis = tab[:self.nz].copy()
        axis[:, :N] -= axis[:, :N].mean(axis=1, keepdims=True)
        axis[:N, N:] = 0
        uz, rz = normalize(axis)
        bw = softmax(np.where(self.wi, tab[self.nz:, :N], -np.inf))
        uw, rw = normalize(bw @ uz[:N])
        v = np.concatenate((uz, uw))
        return self.sig * v[self.ind], rz, bw, rw, v

    def loss(self, x: Vec, power: int) -> tuple[float, Vec]:
        """Rooted power loss on paired dots and active hull distances."""
        u, rz, bw, rw, v = self.centres(x)
        gram = u @ u.T
        e = np.minimum(0, gram - self.low) + np.maximum(0, gram - self.high)
        self.project(self.n, gram, len(self.cuts), self.cuts, self.d, self.p)
        h = np.maximum(0, self.d - self.c**2)
        self.stats = float(np.max(np.abs(e))), float(np.max(h, initial=0.0))
        f = np.sum(e**power) / (2 * power) + np.sum(h**power) / power
        du = (e**(power-1)) @ u
        y = (self.p[:, :, None] * u[self.cids]).sum(1)
        dy = 2 * (h**(power-1))[:, None] * y
        np.add.at(du, self.cids, self.p[:, :, None] * dy[:, None, :])
        dv = np.zeros_like(v)
        np.add.at(dv, self.ind, self.sig * du)
        uz, uw = v[:self.nz], v[self.nz:]
        dw = pull(uw, rw, dv[self.nz:])
        dv[:N] += bw.T @ dw
        dz = pull(uz, rz, dv[:self.nz])
        dz[:, :N] -= dz[:, :N].mean(axis=1, keepdims=True)
        dz[:N, N:] = 0
        db = dw @ uz[:N].T
        db = bw * (db - (bw * db).sum(1, keepdims=True))
        grad = np.concatenate((dz, np.pad(db, ((0, 0), (0, self.extra))))).ravel()
        if f <= 0:
            return float(f), grad
        score = float(f**(1/power))
        return score, grad / (power * score**(power-1))

    def export(self, path: Path, x: Vec) -> None:
        """Export integer rays and radial weights; no numerical pass is trusted."""
        _, _, bw, _, v = self.centres(x)
        raw = (v[:self.nz] * UNIT).round().astype(np.int64)
        raw[:, N-1] = -raw[:, :N-1].sum(1)
        axes = raw[:N, :N]
        w = bw * MASS / (np.linalg.norm(axes, axis=1) / UNIT)
        table = {"axes": axes.tolist(),
                 "z": {m: raw[i, :N].tolist() for i, m in enumerate(self.z) if i >= N},
                 "w": {m: w[i, self.wi[i]].round().astype(np.int64).tolist()
                       for i, m in enumerate(self.w)}}
        path.write_text(json.dumps(table) + "\n", encoding="utf-8")
        if self.extra:
            lifts = {m: raw[i, N:].tolist() for i, m in enumerate(self.z) if i >= N}
            path.with_suffix(".lift.json").write_text(json.dumps(lifts) + "\n",
                                                     encoding="utf-8")


def main() -> None:
    """Run one proposal sequence and export only candidates meeting the margin."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=ROOT / "five_6935.json")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--goal", type=float, default=.692795)
    p.add_argument("--extra", type=int, choices=(0, 4), default=0)
    p.add_argument("--scope", choices=("five", "mixed", "full"), default="five")
    p.add_argument("--rounds", type=int, choices=range(MAX_ROUNDS + 1), default=MAX_ROUNDS)
    p.add_argument("--dump", type=Path)
    p.add_argument("--exchange", action="store_true")
    args = p.parse_args()
    model.ROOT = ROOT
    fit = Lift(args.extra, args.goal)
    if args.exchange:
        key = {t: j for j, t in enumerate(fit.keys)}
        fit.active.update(model.padded(sorted(key[t] for t in c)) for c in exchange())
        fit.prepare()
    seed = (np.load(args.input) if args.input.suffix == ".npy" else
            fit.init(0, [args.input], 0.0, mid=False)).reshape(fit.nz + fit.nw, -1)
    if seed.shape[1] == N and args.extra:
        seed = np.pad(seed, ((0, 0), (0, args.extra)))
        seed[N:fit.nz, N:] = np.random.default_rng(433).normal(
            0.0, .007, (fit.nz - N, args.extra),
        )
    if seed.shape[1] != fit.width:
        sys.exit("wrong checkpoint dimension")
    x = seed.ravel()
    for step in range(args.rounds + 1):
        batch, (_, _, gap) = full_batch(fit, x, args.scope, near=.0006)
        fit.active.update(batch)
        fit.prepare()
        fit.loss(x, 4)
        sys.stdout.write(f"step={step}; pair,cut={fit.stats}; near={gap:.7g}; "
                         f"active={len(fit.active)}\n")
        sys.stdout.flush()
        strict = max(fit.stats) <= STOP
        if strict or step == args.rounds:
            if strict:
                fit.export(args.out, x)
            if args.dump is not None:
                np.save(args.dump, x)
            return
        power = 4 if step < args.rounds // 2 else 8
        result: Result = minimize(fit.loss, x, args=(power,), method="L-BFGS-B", jac=True,
                                  options={"maxiter": 190, "ftol": 1e-16, "gtol": 1e-12})
        x = np.asarray(result.x, dtype=np.float64)


if __name__ == "__main__":
    main()
