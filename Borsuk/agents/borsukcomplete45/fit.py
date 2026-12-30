"""Numerical fitting only. Replay tables rederive discrete labels and diameters."""

import subprocess as sp

import numpy as np

from core import DATA, ROOT, A
from map import timing
from rules import PILOT, fitlinear, regular
from sample import Sample, read


class Oracle:
    def __init__(self, x: A):
        self.proc = sp.Popen([ROOT / "pressure"], stdin=sp.PIPE, stdout=sp.PIPE, text=True)
        assert self.proc.stdin is not None
        self.proc.stdin.write(str(len(x)) + "\n")
        np.savetxt(self.proc.stdin, x, fmt="%.9g")

    def test(self, w: A, threshold: float, eps: float) -> tuple[float, float, int, A]:
        assert self.proc.stdin is not None and self.proc.stdout is not None
        self.proc.stdin.write(f"{threshold} {eps} " + " ".join(map(str, w.ravel())) + "\n")
        self.proc.stdin.flush()
        out = np.fromstring(self.proc.stdout.readline(), sep=" ")
        high, loss, count = out[:3]
        return float(np.sqrt(high)), float(loss), int(count), out[3:].reshape(5, 5)

    def close(self) -> None:
        self.proc.communicate()
        assert self.proc.returncode == 0


def optimize(
    s: Sample,
    init: A,
    fan: bool,
    n: int = 40,
    target: float = 0.930,
    trace: bool = False,
    zero: bool = False,
    rate: float = 0.055,
) -> tuple[float, A]:
    oracle = Oracle(s.floats)
    w = regular(init) if fan else init.copy()
    if zero:
        w[:, 4] = 0.0
    best = w.copy()
    bestscore = (2.0, 1e10)
    moment = np.zeros_like(w)
    try:
        for i in range(n):
            t = i / max(1, n - 1)
            goal = target + 0.012 * (1 - t)
            d, loss, num, g = oracle.test(w, goal, 0.004 + 0.004 * (1 - t))
            if trace and i % 8 == 0:
                print(i, round(d, 6), round(loss, 7), num, flush=True)
            if (d, loss) < bestscore:
                bestscore = (d, loss)
                best = w.copy()
            size = np.linalg.norm(g)
            if d < target or size < 1.0e-13:
                break
            moment = 0.5 * moment + g / size
            step = rate * 0.038**t
            w = w - step * moment
            if fan:
                w = regular(w)
                if zero:
                    w[:, 4] = 0.0
            else:
                w -= w.mean(0)
                w /= np.linalg.norm(w[:, :4], axis=1).mean()
    finally:
        oracle.close()
    return bestscore[0], best


if __name__ == "__main__":
    for key in PILOT:
        start = timing()
        s = read(DATA / (key + ".gz"))
        w = fitlinear(s.floats, np.array(list(map(int, s.labels))))
        for fan in (False, True):
            v, z = optimize(s, w, fan, 55, trace=True)
            print(key, fan, v, round(timing() - start, 3), flush=True)
