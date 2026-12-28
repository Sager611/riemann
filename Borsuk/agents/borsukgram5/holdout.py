"""Falsification of the optimistic numerical work model, not an extra proof."""

import json
from time import process_time

import numpy as np
from count import optimistic
from design import BITS, Tube, fit, normalize
from points import DEN, ROOT, P, model
from volume import integrate


def selected() -> list[list[int]]:
    x, _ = integrate(2**17, 67612)
    shapes: list[list[int]] = []
    g = np.random.default_rng(550)
    a = [0.30922, 0.322, 1 / 3, 0.35, 0.3659]
    b = [0.0, 0.04, 0.1, 0.2]
    for i in range(4):
        for j in range(3):
            y = x[
                (x[:, 0] >= a[i]) & (x[:, 0] < a[i + 1]) & (x[:, 1] >= b[j]) & (x[:, 1] < b[j + 1])
            ]
            z = g.choice(len(y), p=y[:, 3] / y[:, 3].sum())
            shapes.append(np.rint(DEN * (1 - y[z, 4:])).astype(int).tolist())
    return shapes


def run() -> None:
    output = ROOT / "holdout.json"
    stats = json.loads(output.read_text()) if output.exists() else []
    for idx, coords in enumerate(selected()):
        if idx < len(stats):
            continue
        r, p, lam = model(coords)
        m = float(np.linalg.eigvalsh(p.T @ P @ p).min())
        high = round(float(optimistic(np.array([r]))[0]) * 1e6)
        u, _, v = np.linalg.svd(P @ p, full_matrices=False)
        start = normalize(BITS @ u @ v)
        tests = []
        for w in [high, 250]:
            if m <= 2 * w / 1e6 + 2e-6:
                tests.append([w, False, 0.0, 0.0])
                continue
            t = process_time()
            ok, _, score = fit(Tube("holdout", w, 1, coords), start, 12)
            tests.append([w, ok, round(score, 6), round(process_time() - t, 3)])
        print(idx, round(r, 5), round(min(lam), 5), round(m, 5), tests, flush=True)
        stats.append([coords, r, float(min(lam)), m, tests])
        output.write_text(json.dumps(stats, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    run()
