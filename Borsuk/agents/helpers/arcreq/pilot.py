"""Numerical R_n pilot. Run from repo root with SciPy and NumPy; see RESULT.md."""
import csv
import json
from math import pi, sqrt
from pathlib import Path
from time import monotonic
from typing import Final

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from replay import CASES, NS, WIDTH, Witness, score

A = NDArray[np.float64]
P: Final = Path(__file__).parent
PAD: Final = 2e-8
ANGLE: Final = 2e-7
W: Final = np.deg2rad(WIDTH)
T: Final = .9999


def words(n: int) -> list[str]:
    rng = np.random.default_rng(180+n)
    return ["2"*n, "2"*n, "2"*n, "2"*(n//2)+"0"*(n//2),
            "2"*(3*n//4)+"1"*(n-3*n//4), "21"*(n//2),
            *("".join(map(str, rng.integers(0, 3, n))) for _ in range(2))]


def sq(x: A) -> A:
    return np.einsum("...i,...i->...", x, x)


class Problem:
    def __init__(self, n: int, r: float, g: float, word: str) -> None:
        self.n, self.r, self.g, self.word = n, r, g, word
        self.m = 4*n
        self.s = np.deg2rad(np.repeat(
            [120*j/n+120*k for j in range(n) for k in range(3) if k != int(word[j])], 2))
        a = np.arange(3)*2*pi/3
        self.p = np.column_stack((sqrt(r)*np.cos(a), sqrt(r)*np.sin(a), np.zeros((3, 2))))
        self.i, self.j = np.triu_indices(self.m, 1)
        self.trace = np.arange(self.m)

    def xy(self, z: A) -> tuple[A, A]:
        v = z.reshape(-1, 4)
        s = self.s + v[:, 3]
        d = np.column_stack((np.cos(s), np.sin(s)))
        return np.column_stack((v[:, :2], v[:, 2, None]*d)), d

    def init(self, rng: np.random.Generator, k: int) -> A:
        t = np.tile([.05, W-.05], 2*self.n) + rng.normal(0, .05, self.m)
        a = self.s + t
        off = rng.uniform(0, 2*pi)
        q = rng.uniform(.22, .30)*np.column_stack((np.cos(2*a+off), np.sin(2*a+off)))
        if k in (1, 4, 6):
            axis = rng.uniform(0, 2*pi, 2*self.n)
            q = .25*np.repeat(np.column_stack((np.cos(axis), np.sin(axis))), 2, axis=0)
            q[1::2] *= -1
        q += rng.normal(0, .04, (self.m, 2))
        h = rng.uniform(.42, .53, self.m)
        return np.column_stack((q, h, t)).ravel()

    def loss(self, z: A, target: float, factor: float) -> tuple[float, A]:
        x, d = self.xy(z)
        pair = x[::2]-x[1::2]
        short = np.minimum(sq(pair)-target**2, 0)
        over = np.maximum(sq(x)-(self.r-PAD), 0)
        dx = x[self.i]-x[self.j]
        far = np.maximum(sq(dx)-(1-PAD), 0)
        gap = np.maximum(sq(x[:, None]-self.p)-(1-PAD), 0)
        f = np.zeros((self.m, self.m))
        f[self.i, self.j] = f[self.j, self.i] = far
        grad = x*(f.sum(axis=1)+over+gap.sum(axis=1))[:, None]-f@x-gap@self.p
        grad *= factor
        grad[::2] += short[:, None]*pair
        grad[1::2] -= short[:, None]*pair
        val = short@short+factor*(over@over+far@far+np.sum(gap**2))
        angle = x[:, 2]*grad[:, 3]-x[:, 3]*grad[:, 2]
        return .25*float(val), np.column_stack((grad[:, :2],
            np.einsum("ij,ij->i", grad[:, 2:], d), angle)).ravel()

    def attain(self, x: A) -> tuple[float, A]:
        """Contract toward the small-height site with the same bearing if needed."""
        a = np.arctan2(x[:, 3], x[:, 2])-self.s-W/2
        t = np.clip(np.arctan2(np.sin(a), np.cos(a))+W/2, ANGLE, W-ANGLE)
        d = np.column_stack((np.cos(self.s+t), np.sin(self.s+t)))
        anchor = np.column_stack((np.zeros((self.m, 2)), (self.g+PAD)*d))
        y = np.column_stack((x[:, :2],
             np.maximum(self.g+PAD, np.hypot(x[:, 2], x[:, 3]))[:, None]*d))
        def fit(p: A) -> bool:
            return (sq(p).max() <= self.r-PAD and sq(p[self.i]-p[self.j]).max() <= 1-PAD
                    and sq(p[:, None]-self.p).max() <= 1-PAD)
        if not fit(y):
            lo, hi = 0., 1.
            for _ in range(38):
                mid = (lo+hi)/2
                if fit(anchor+mid*(y-anchor)):
                    lo = mid
                else:
                    hi = mid
            y = anchor+lo*(y-anchor)
        return sqrt(float(sq(y[::2]-y[1::2]).min())), y

    def restart(self, z: A) -> tuple[float, A]:
        u = sqrt(self.r)
        bounds = [(-u, u), (-u, u), (self.g+PAD, u), (ANGLE, W-ANGLE)]*self.m
        best = self.attain(self.xy(z)[0])
        cap = .9999998
        target = .99994
        for step in range(4):
            res = minimize(self.loss, z, args=(target, (1., 1., 4., 16.)[step]),
                           bounds=bounds, jac=True, method="L-BFGS-B",
                           options=dict(maxiter=(500, 650, 700, 650)[step], maxcor=16,
                                        ftol=2e-17, gtol=1e-10))
            z = res.x
            cur = self.attain(self.xy(z)[0])
            if cur[0] > best[0]:
                best = cur
            if best[0] >= .99999975:
                break
            if best[0] >= target-1e-6:
                target = cap if target > T else min(cap, target+.0005)
            else:
                target = max(best[0]+2e-6, (target+best[0])/2)
        return best

    def polish(self, best: tuple[float, A], seconds: float) -> tuple[float, A]:
        """Cartesian SLSQP polish from the best of the eight starts; keep checked fits."""
        m, p = self.m, self.p
        s, e = self.s+ANGLE, self.s+W-ANGLE
        begin = np.column_stack((-np.sin(s), np.cos(s)))
        end = np.column_stack((np.sin(e), -np.cos(e)))
        j0 = self.trace
        c0 = np.arange(3*m)
        di, dj = j0[::2], j0[1::2]
        rows = np.cumsum([0, m, len(self.i), 3*m, m, m, m, m//2])
        deadline = monotonic()+seconds

        def con(z: A) -> A:
            x = z[:-1].reshape(-1, 4)
            h = x[:, 2:]
            return np.concatenate((
                self.r-PAD-sq(x), 1-PAD-sq(x[self.i]-x[self.j]),
                (1-PAD-sq(x[:, None]-p)).ravel(), sq(h)-(self.g+PAD)**2,
                np.einsum("ij,ij->i", begin, h), np.einsum("ij,ij->i", end, h),
                sq(x[di]-x[dj])-z[-1]))

        def jac(z: A) -> A:
            x = z[:-1].reshape(-1, 4)
            out = np.zeros((rows[-1], m, 4))
            out[j0, j0] = -2*x
            a = rows[1]+np.arange(len(self.i))
            delta = 2*(x[self.i]-x[self.j])
            out[a, self.i], out[a, self.j] = -delta, delta
            out[rows[2]+c0, c0//3] = (-2*(x[:, None]-p)).reshape(-1, 4)
            out[rows[3]+j0, j0, 2:] = 2*x[:, 2:]
            out[rows[4]+j0, j0, 2:] = begin
            out[rows[5]+j0, j0, 2:] = end
            delta = 2*(x[di]-x[dj])
            a = rows[6]+np.arange(m//2)
            out[a, di], out[a, dj] = delta, -delta
            tail = np.zeros((rows[-1], 1))
            tail[rows[6]:] = -1
            return np.column_stack((out.reshape(rows[-1], -1), tail))

        def obj(z: A) -> tuple[float, A]:
            grad = np.zeros_like(z)
            grad[-1] = -1
            return -float(z[-1]), grad

        def cb(z: A) -> None:
            nonlocal best
            if np.isfinite(z).all() and np.max(np.abs(z)) < 10:
                checked = self.attain(z[:-1].reshape(-1, 4))
                if checked[0] > best[0]:
                    best = checked
            if monotonic() >= deadline:
                raise TimeoutError

        z = np.append(best[1].ravel(), best[0]**2)
        u = sqrt(self.r)
        try:
            res = minimize(obj, z, jac=True, method="SLSQP",
                           bounds=[(-u, u)]*(4*m)+[(0, 1-PAD)], callback=cb,
                           constraints=[dict(type="ineq", fun=con, jac=jac)],
                           options=dict(maxiter=70, ftol=8e-13))
            cb(res.x)
        except TimeoutError:
            pass
        return best

    def export(self, best: tuple[float, A]) -> Witness:
        w: Witness = dict(n=self.n, r=self.r, g=self.g, omission=self.word,
                          points=best[1].tolist(), minimum=best[0])
        m = score(w)
        w["minimum"] = m.pop("minimum")
        if min(m.values()) < 0:
            raise ValueError((w, m))
        return w


def row(w: Witness, label: str) -> dict[str, int | float | str]:
    return dict(n=w["n"], r=w["r"], g=w["g"], trial=label, omission=w["omission"],
                triangle_gaps_deg="120,120,120", **score(w))


def save_tsv(path: Path, rows: list[dict[str, int | float | str]]) -> None:
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main() -> None:
    cells = P/"cells"
    cells.mkdir(exist_ok=True)
    witnesses: list[Witness] = []
    summary: list[dict[str, int | float | str]] = []
    for n in NS:
        for i, (r, g) in enumerate(CASES):
            trials: list[dict[str, int | float | str]] = []
            best: tuple[float, A] | None = None
            lead: Problem | None = None
            winner = ""
            for k, word in enumerate(words(n)):
                pb = Problem(n, r, g, word)
                rng = np.random.default_rng(973211+1000*n+77*i+k)
                sol = pb.restart(pb.init(rng, k))
                trials.append(row(pb.export(sol), str(k+1)))
                if best is None or sol[0] > best[0]:
                    best, lead, winner = sol, pb, str(k+1)
            assert best is not None and lead is not None
            if best[0] < .99999975:
                polished = lead.polish(best, 14.)
                if polished[0] > best[0]:
                    best, winner = polished, winner+"+polish"
            w = lead.export(best)
            witnesses.append(w)
            last = row(w, winner)
            summary.append(last)
            save_tsv(cells/f"n{n}-{i+1}.tsv", trials+[row(w, "best:"+winner)])
            save_tsv(P/"cells.tsv", summary)
            (P/"witnesses.json").write_text(json.dumps(witnesses, separators=(",", ":"))+"\n")
            print(f"{n:2d} {r:.7f} {g:.3f} {w['minimum']:.12f} {lead.word} {winner}", flush=True)


if __name__ == "__main__":
    main()
