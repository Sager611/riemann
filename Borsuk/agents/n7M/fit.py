"""Numerical cut generation. Only a strict candidate merits exact replay."""

import argparse
import ctypes as ct
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from check_restricted import mixed_orbit_masks
from pilot import DP, N, REG, normalize, pull, softmax

ROOT = Path(__file__).parent
TARGET = 433 / 625
FULL = 127
Vec = NDArray[np.float64]
Ints = NDArray[np.int32]
Cut = tuple[int, ...]
DArray = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
IArray = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
Cap = tuple[str, int]


def padded(c: list[int]) -> Cut:
    return tuple(c + [-1] * (N - len(c)))


class Fit:
    def __init__(self, mode: str, free: bool, c: float, masks: set[int] | None = None) -> None:
        self.c, self.free = c, free
        iz = [1 << i for i in range(N)]
        nz_sizes = {"joint": (2, 3), "jointpairs": (2,), "boolean": (2, 3)}.get(mode, ())
        self.z = iz + [a for a in range(1, FULL) if a.bit_count() in nz_sizes
                       and (a.bit_count() != 3 or masks is None or a in masks)]
        ms = sorted(self.z + [a ^ FULL for a in self.z])
        self.w = [a for a in range(1, FULL) if a.bit_count() in {
            "trip": (3,), "four": (4,), "tripfour": (3, 4), "tripfourfive": (3, 4, 5),
            "faces": (2, 3, 4, 5, 6), "faces_fixed6": (2, 3, 4, 5),
            "joint": (2, 3, 4, 5), "jointpairs": (2, 3, 4, 5), "boolean": (),
        }[mode]]
        self.keys: list[Cap] = [("z", a) for a in ms] + [("w", a) for a in self.w]
        self.nz = len(self.z)
        self.nw = len(self.w)
        self.n = len(self.keys)
        self.mi = np.array([a for _, a in self.keys], dtype=np.int32)
        self.wi = np.array([[bool(a & (1 << j)) for j in range(N)] for a in self.w], dtype=bool).reshape(-1, N)
        ind: list[int] = []
        sig: list[int] = []
        for typ, a in self.keys:
            comp = typ == "z" and a.bit_count() > 3
            ind.append(self.nz + self.w.index(a) if typ == "w" else self.z.index(a ^ FULL if comp else a))
            sig.append(-1 if comp else 1)
        self.ind = np.array(ind, dtype=np.int32)
        self.sig = np.array(sig, dtype=np.float64)[:, None]
        self.low = np.where(np.bitwise_and.outer(self.mi, self.mi) != 0, -c, -2.0)
        self.high = np.where(np.bitwise_or.outer(self.mi, self.mi) == FULL, 2*c*c - 1, 2.0)
        self.active: set[Cut] = set()
        for k in (3, 4):
            for a in range(1, FULL):
                if a.bit_count() != k - 1:
                    continue
                p = [("w", a | (1 << i)) for i in range(N) if not a & (1 << i)]
                if all(x in self.keys for x in p):
                    self.active.add(padded(sorted(self.keys.index(x) for x in p)))
        lib = ct.CDLL(str(ROOT / "scan.dylib"))
        self.scan = lib.scan
        self.scan.argtypes = [ct.c_int, DArray, IArray, ct.c_double, ct.c_int, ct.c_int, ct.c_int, IArray, IArray, DArray]
        self.scan.restype = ct.c_int
        self.project = lib.project
        self.project.argtypes = [ct.c_int, DArray, ct.c_int, IArray, DArray, DArray]
        self.project.restype = None
        self.prepare()

    def prepare(self) -> None:
        self.cuts = np.array(sorted(self.active), dtype=np.int32).reshape(-1, N)
        self.cids = np.maximum(self.cuts, 0)
        self.d = np.empty(len(self.cuts), dtype=np.float64)
        self.p = np.empty((len(self.cuts), N), dtype=np.float64)

    def init(self, seed: int, prior: list[Path], noise: float, mid: bool) -> Vec:
        rng = np.random.default_rng(seed)
        x = np.zeros((self.nz + self.nw, N))
        u: dict[str, list[int]] = json.loads((ROOT.parent / "n7snap" / "boolean063.json").read_text(encoding="utf-8"))
        bw: dict[str, list[int]] = json.loads((ROOT.parent / "n7cap" / "face_candidate.json").read_text(encoding="utf-8"))
        x[:N] = REG
        for i, a in enumerate(self.z[N:], N):
            r = np.asarray(u[str(a)] if str(a) in u else [-y for y in u[str(a ^ FULL)]], dtype=np.float64)
            x[i] = r / np.linalg.norm(r)
        for i, a in enumerate(self.w):
            r = np.asarray(bw[str(a)], dtype=np.float64)
            idx = self.wi[i]
            x[self.nz+i, idx] = np.log((r[idx] - r.min()) / (-N*r.min()))
        path = ROOT / "triple_rays.json"
        if path.exists():
            m = [sum(1 << i for i in row) for row in combinations(range(N), 3)]
            b: list[list[int]] = json.loads(path.read_text(encoding="utf-8"))
            for a, beta in zip(m, b, strict=True):
                if a in self.w:
                    i = self.w.index(a)
                    x[self.nz+i, self.wi[i]] = np.log(np.asarray(beta, dtype=np.float64) / 1e8)
        saved: set[int] = set()
        for file in prior:
            data = json.loads(file.read_text(encoding="utf-8"))
            raw = np.asarray(data["axes"], dtype=np.float64)
            v, _ = normalize(raw)
            if self.free:
                x[:N] = v
            for j, a in enumerate(self.z[N:], N):
                if str(a) in data["z"]:
                    r = np.asarray(data["z"][str(a)], dtype=np.float64)
                    x[j] = r / np.linalg.norm(r)
                    saved.add(a)
                elif mid and a not in saved and str(a) in data["w"] and str(a ^ FULL) in data["w"]:
                    ids = np.array([bool(a & (1 << i)) for i in range(N)])
                    r = np.asarray(data["w"][str(a)], dtype=np.float64) @ raw[ids]
                    s = np.asarray(data["w"][str(a ^ FULL)], dtype=np.float64) @ raw[~ids]
                    z = r / np.linalg.norm(r) - s / np.linalg.norm(s)
                    x[j] = z / np.linalg.norm(z)
            for j, a in enumerate(self.w):
                if str(a) in data["w"]:
                    b0 = np.asarray(data["w"][str(a)], dtype=np.float64)
                    b0 *= np.linalg.norm(np.asarray(data["axes"], dtype=np.float64), axis=1)[self.wi[j]]
                    x[self.nz+j, self.wi[j]] = np.log(b0 / b0.sum())
        return (x + rng.normal(0, noise, size=x.shape)).ravel()

    def centres(self, x: Vec) -> tuple[Vec, Vec, Vec, Vec, Vec]:
        x = x.reshape(-1, N)
        uz, rz = normalize(x[:self.nz] @ DP)
        if not self.free:
            uz[:N] = REG
        bw = softmax(np.where(self.wi, x[self.nz:], -np.inf))
        uw, rw = normalize(bw @ uz[:N])
        combined = np.concatenate((uz, uw))
        return self.sig * combined[self.ind], rz, bw, rw, combined

    def loss(self, x: Vec, power: int) -> tuple[float, Vec]:
        u, rz, bw, rw, combined = self.centres(x)
        g = u @ u.T
        e = np.minimum(0, g - self.low) + np.maximum(0, g - self.high)
        self.project(self.n, g, len(self.cuts), self.cuts, self.d, self.p)
        h = np.maximum(0, self.d - self.c**2)
        self.stats = float(np.max(np.abs(e))), float(np.max(h, initial=0.0))
        f = np.sum(e**power) / (2 * power) + np.sum(h**power) / power
        du = (e**(power-1)) @ u
        if self.cids.size:
            y = (self.p[:, :, None] * u[self.cids]).sum(1)
            dh = 2 * (h**(power-1))[:, None] * y
            np.add.at(du, self.cids, self.p[:, :, None] * dh[:, None, :])
        dv = np.zeros_like(combined)
        np.add.at(dv, self.ind, self.sig * du)
        uz, uw = combined[:self.nz], combined[self.nz:]
        dw = pull(uw, rw, dv[self.nz:])
        dv[:N] += bw.T @ dw
        dz = pull(uz, rz, dv[:self.nz]) @ DP
        if not self.free:
            dz[:N] = 0
        db = dw @ uz[:N].T
        db = bw * (db - (bw * db).sum(1, keepdims=True))
        grad = np.concatenate((dz, db)).ravel()
        if power > 4 and f > 0:
            score = f**(1/power)
            return float(score), grad / (power * score**(power-1))
        return float(f), grad

    def separate(self, x: Vec, limit: int, keep: int, max_size: int = N) -> tuple[int, float, tuple[Cap, ...]]:
        u = self.centres(x)[0]
        g = u @ u.T
        counts = np.zeros(2, dtype=np.int32)
        out = np.empty((keep, N), dtype=np.int32)
        d = np.empty(keep, dtype=np.float64)
        n = int(self.scan(self.n, g, self.mi, self.c, limit, keep, max_size, counts, out, d))
        self.active.update(tuple(int(y) for y in row) for row in out[:n])
        self.prepare()
        if counts[0] >= limit:
            print(f"frontier: {counts[0]} tested, {counts[1]} conflicts in prefix", flush=True)
        worst = tuple(self.keys[j] for j in out[0] if j >= 0) if n else ()
        print(f"scan: {counts[0]} tested, {counts[1]} conflicts, worst={worst}", flush=True)
        return int(counts[0]), float(d[0] - self.c**2) if n else 0.0, worst

    def save(self, file: Path, x: Vec) -> None:
        _, _, bw, _, combined = self.centres(x)
        rays = (combined[:self.nz] * 10**9).round().astype(np.int64)
        rays[:, -1] = -rays[:, :-1].sum(1)
        axes = rays[:N] if self.free else (REG * np.sqrt(42)).round().astype(np.int64)
        w = bw * 1e8
        if self.free:
            w /= np.linalg.norm(axes, axis=1) / 1e9
        table = {"axes": axes.tolist(), "z": {a: rays[i].tolist() for i, a in enumerate(self.z) if i >= N},
                 "w": {a: w[i, self.wi[i]].round().astype(np.int64).tolist() for i, a in enumerate(self.w)}}
        file.write_text(json.dumps(table) + "\n", encoding="utf-8")


def main() -> None:
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("trip", "four", "tripfour", "tripfourfive", "faces", "faces_fixed6", "joint", "jointpairs", "boolean"))
    cli.add_argument("--c", type=float, default=TARGET - 1e-4)
    cli.add_argument("--free", action="store_true")
    cli.add_argument("--seed", type=int, default=9001)
    cli.add_argument("--steps", type=int, default=10)
    cli.add_argument("--iters", type=int, default=200)
    cli.add_argument("--limit", type=int, default=100_000)
    cli.add_argument("--keep", type=int, default=128)
    cli.add_argument("--warm", type=Path)
    cli.add_argument("--initial", type=Path, nargs="*", default=[])
    cli.add_argument("--noise", type=float, default=0.03)
    cli.add_argument("--mid", action="store_true")
    cli.add_argument("--extract", action="store_true", help="Export warm iterate for exact replay, without fitting.")
    cli.add_argument("--masks", type=int, nargs="+")
    cli.add_argument("--tag", default="")
    cli.add_argument("--repair-gap", type=float, default=0.)
    cli.add_argument("--gauge", action="store_true")
    cli.add_argument("--skeleton", action="store_true")
    cli.add_argument("--orbit", action="store_true")
    cli.add_argument("--augment", type=int, choices=range(2,N+1))
    args = cli.parse_args()
    if not args.tag.replace("_", "").isalnum() and args.tag:
        raise ValueError("invalid output tag")
    masks = set(args.masks) if args.masks is not None else None
    if masks is not None and (args.mode not in ("joint", "boolean") or any(not 0 < m < FULL or m.bit_count() != 3 for m in masks)):
        raise ValueError("--masks requires three-label masks in joint or Boolean mode")
    fit = Fit(args.mode, args.free, args.c, masks)
    if args.orbit and not args.skeleton:
        raise ValueError("--orbit requires --skeleton")
    if args.skeleton:
        if args.mode != "joint" or masks is not None:
            raise ValueError("skeleton requires all joint variables")
        for a in range(1,FULL):
            if a.bit_count() == 4:
                more = [("w",a|(1<<j)) for j in range(N) if not a&(1<<j)]
                core = [("z",FULL^(a^(1<<j))) for j in range(N) if a&(1<<j)]
                for keys in (more, core):
                    fit.active.add(padded(sorted(fit.keys.index(k) for k in keys)))
        if args.orbit:
            for ms in mixed_orbit_masks():
                fit.active.add(padded(sorted(fit.keys.index(("z",m)) for m in ms)))
        fit.prepare()
    x = np.load(args.warm) if args.warm else fit.init(args.seed, args.initial, args.noise, args.mid)
    stem = f"{args.mode}_{'free' if args.free else 'reg'}"
    if masks is not None:
        stem += "_" + "-".join(str(m) for m in sorted(masks))
    if args.tag:
        stem += "_" + args.tag
    if args.skeleton:
        stem += "_skeleton"
    if args.orbit:
        stem += "_orbit"
    if args.augment is not None:
        stem += f"_upto{args.augment}"
    search = not args.skeleton or args.augment is not None
    if args.extract:
        if not args.warm:
            raise ValueError("--extract requires --warm")
        fit.save(ROOT / f"{stem}.json", x)
        return
    if args.warm and search:
        tested, _, _ = fit.separate(x, args.limit, args.keep, args.augment or N)
        if tested >= args.limit:
            return
    for k in range(args.steps):
        modern = args.mode in ("faces_fixed6", "joint", "jointpairs") or args.mid
        power = (2 if k < 4 else 8) if modern else (2 if k % 3 != 2 else 4)
        if args.gauge:
            tab = x.reshape(-1,N)
            tab[:fit.nz], _ = normalize(tab[:fit.nz] @ DP)
            b = np.where(fit.wi, tab[fit.nz:], 0.)
            tab[fit.nz:] = np.where(fit.wi, b - b.sum(1,keepdims=True)/fit.wi.sum(1,keepdims=True), 0.)
        y = minimize(fit.loss, x, args=(power,), jac=True, method="L-BFGS-B",
                     options={"maxiter": args.iters, "ftol": 1e-16, "gtol": 1e-12, "maxcor": 20 if args.gauge else 10})
        x = y.x
        print(f"round {k}:{y.nit} loss={y.fun:.9f} pair={fit.stats[0]:.7f} active={fit.stats[1]:.7f}", flush=True)
        if search:
            tested, gap, _ = fit.separate(x, args.limit, args.keep, args.augment or N)
            gap = max(gap, fit.stats[1])
        else:
            tested, gap = len(fit.cuts), fit.stats[1]
        np.save(ROOT / f"{stem}.npy", x)
        print(f"separation squared gap={gap:.7f}, active set={len(fit.cuts)}", flush=True)
        if tested >= args.limit:
            break
        room = TARGET**2 - args.c**2
        if 0 < room and gap < .95*room and fit.stats[0] < .95*min(TARGET-args.c, 2*room):
            fit.save(ROOT / f"{stem}.json", x)
            break
        if max(fit.stats[0], gap) <= args.repair_gap:
            break


if __name__ == "__main__":
    main()
