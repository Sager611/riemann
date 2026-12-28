#!/usr/bin/env python3
"""Contact-only signed-axis finite relaxation, arbitrary angular cells."""

from dataclasses import dataclass
from itertools import permutations
from math import acos, cos, pi, sin, sqrt
from sys import argv, stdout
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

from witness import SITES

if TYPE_CHECKING:
    from types import TracebackType
    from typing import Self

    class _Solver:
        def __enter__(self) -> Self:
            """Open solver."""
            ...

        def __exit__(
            self,
            typ: type[BaseException] | None,
            err: BaseException | None,
            tb: TracebackType | None,
        ) -> None:
            """Free solver."""
            ...

        def add_clause(self, c: list[int]) -> None: ...
        def solve(self, assumptions: list[int]) -> bool: ...
        def get_model(self) -> list[int]: ...
        def get_core(self) -> list[int] | None: ...
else:
    from pysat.solvers import Cadical153 as _Solver

A = NDArray[np.float64]
Ids = NDArray[np.int64]
Action = tuple[tuple[int, ...], A]
GROUPS = 3
BLOCK = 192
ROUNDS = 50
CAP = 100000
ZERO = 1e-16
BASE = 2
HARD = 3
LIMIT = 0.00015
RADII = (0.295, 0.30, 0.31, 0.32, 1 / 3)


@dataclass
class _Lens:
    """Triangle contacts, symmetry operations, ray caps."""

    r: float
    reg: bool
    contacts: A
    sym: list[Action]

    @classmethod
    def create(cls, r: float, *, reg: bool) -> "_Lens":
        a = 2 * pi / 3 if reg else acos(1 - 1 / (2 * r))
        p = np.array([(cos(x), sin(x)) for x in (0.0, a, -a)])
        actions = []
        for perm in permutations(range(GROUPS)):
            if not reg and perm[0]:
                continue
            rot = np.eye(5)
            rot[:2, :2] = np.linalg.solve(p[:2], p[list(perm[:2])])
            rot[2:, 2:] = np.eye(GROUPS)[list(perm)]
            actions.append((perm, rot))
        return cls(r, reg, p, actions)

    def cut(self, x: A) -> A:
        h = x[:, :2] @ self.contacts.T
        t = np.min(h, axis=1)
        return x * np.minimum(1, t + np.sqrt(t * t + 1 / self.r - 1))[:, None]

    def masks(self, x: A, threshold: float = 1.0) -> NDArray[np.bool_]:
        centres = np.pad(self.contacts, ((0, 0), (0, 3)))
        d = self.r * np.sum((x[:, None] - centres) ** 2, axis=2)
        at_contact = d.min(axis=1) < ZERO
        allowed = (d < 1 - 1e-10) & (d <= threshold**2 + 1e-10)
        allowed[at_contact] = d[at_contact] < ZERO
        return allowed


def _octant(order: int) -> A:
    values = np.array(
        [(a, b, order - a - b) for a in range(order + 1) for b in range(order + 1 - a)],
        float,
    )
    full = np.vstack((values, np.eye(3) + 1, np.ones((1, 3)), 1 - np.eye(3)))
    unit: A = full / np.linalg.norm(full, axis=1)[:, None]
    return unit


def _rays(lens: _Lens, order: int) -> A:
    # Include the cap joins, contact axes, and the equator. Clip to the actual body.
    a = acos(lens.contacts[1, 0])
    c = 1 / (2 * lens.r) - 1
    angles = [0.0, pi - a] if lens.reg else [0.0, pi - a, a, pi]
    if order > BASE:
        angles.extend(np.linspace(0, pi / 3 if lens.reg else pi, order + 1).tolist())
    basis = _octant(order)
    rows = []
    for ang in angles:
        v = np.array([cos(ang), sin(ang)])
        seam = min(1.0, -c / np.min(lens.contacts @ v))
        ts = [0.0, seam, 1.0]
        if order > 1:
            ts.extend(np.linspace(0, 1, order + 2).tolist())
        for t in ts:
            row = np.column_stack(
                (np.tile(t * v, (len(basis), 1)), sqrt(max(0, 1 - t * t)) * basis),
            )
            rows.append(row)
    x = lens.cut(np.vstack(rows))
    return x[np.sort(np.unique(np.round(x, 10), axis=0, return_index=True)[1])]


def _mesh(lens: _Lens, n: int, seed: int) -> A:
    rng = np.random.default_rng(seed)
    m = 0.5 / lens.r - 1
    # Pure cap opposite a contact, familiar angular singularities and generic rays.
    rays = rng.normal(size=(n, 5))
    rays[:, 2:] = np.abs(rays[:, 2:])
    rays /= np.linalg.norm(rays, axis=1)[:, None]
    for j in range(3):
        part = rays[j * n // 6 : (j + 1) * n // 6]
        v = rng.normal(size=(len(part), 4))
        v /= np.linalg.norm(v, axis=1)[:, None]
        v *= sqrt(1 - m * m)
        u = lens.contacts[j]
        part[:, :2] = -m * u + v[:, :1] * np.array([-u[1], u[0]])
        part[:, 2:] = np.abs(v[:, 1:])
    part = rays[n // 2 : 3 * n // 4]
    phase = rng.random(len(part)) * pi
    b = rng.random(len(part)) * 2 - 1
    idx = rng.integers(3, size=len(part))
    for k, j in enumerate(idx):
        part[k, :2] = b[k] * lens.contacts[j]
        x = abs(np.cos(phase[k]))
        y = abs(np.sin(phase[k]))
        part[k, 2:] = sqrt((1 - b[k] ** 2) / 2) * y
        part[k, 2 + j] = sqrt(1 - b[k] ** 2) * x
    return np.vstack((_extra(lens), _rays(lens, 5), lens.cut(rays)))


def _tight(lens: _Lens, n: int) -> A:
    m = 0.5 / lens.r - 1
    span = sqrt(1 - m * m)
    points = []
    for j in range(1 if lens.reg else 2):
        p = lens.contacts[j]
        f = np.array([-p[1], p[0]])
        # Include zero transverse coordinates.
        t = np.linspace(-pi / 2, pi / 2, n + 1)
        for mask in (np.array([0, 1, 1]), np.array([1, 0, 1]), np.array([1, 1, 0])):
            for a in np.linspace(0, pi / 2, n + 1):
                u = -m * p + span * np.sin(t)[:, None] * f
                v = np.zeros((n + 1, 3))
                v[:, mask > 0] = (
                    span * np.cos(t)[:, None] * np.array([np.sin(a), np.cos(a)])
                )
                points.append(np.column_stack((u, np.roll(v, j, axis=1))))
        # Axis-fixed configurations.
        for b in np.linspace(-m, 1, 4 * n + 1):
            u = np.tile(b * p, (n + 1, 1))
            v = sqrt(1 - b * b) * np.column_stack(
                (
                    np.cos(t / 2 + pi / 4),
                    np.sin(t / 2 + pi / 4) / sqrt(2),
                    np.sin(t / 2 + pi / 4) / sqrt(2),
                ),
            )
            points.append(np.column_stack((u, np.roll(v, j, axis=1))))
    candidate = lens.cut(np.vstack((_extra(lens), _rays(lens, 3), *points)))
    return candidate[
        np.sort(np.unique(np.round(candidate, 9), axis=0, return_index=True)[1])
    ]


def _extra(lens: _Lens) -> A:
    basis = np.eye(3)
    m = 0.5 / lens.r - 1
    t = m / sqrt(2 - m * m)
    points = []
    for p, w in zip(lens.contacts, basis, strict=True):
        points.append(np.r_[-m * p, sqrt(1 - m * m) * w])
        points.append(np.r_[-t * p, sqrt((1 - t * t) / 2) * (1 - w)])
        points.append(np.r_[-m * p, sqrt((1 - m * m) / 6) * (1 + w)])
    return np.array(points)


def _orbits(lens: _Lens, x: A, lab: Ids) -> list[A]:
    result = []
    for perm, rot in lens.sym:
        mat = np.array(perm)
        result.append(np.column_stack((x @ rot, mat[lab])))
    return result


def _cut(
    lens: _Lens,
    x: A,
    choice: Ids,
    t: float,
) -> tuple[float, set[tuple[int, int]]]:
    y = np.vstack(_orbits(lens, x, choice))
    yvar = np.tile(3 * np.arange(len(x)) + choice + 1, len(lens.sym))
    a = np.sum(x * x, axis=1)
    cuts: set[tuple[int, int]] = set()
    peak = 0.0
    for j in range(3):
        ii = np.flatnonzero(choice == j)
        idx = np.flatnonzero(y[:, 5] == j)
        if not len(idx):
            continue
        z = y[idx, :5].copy()
        z[:, 2:] *= -1
        z[:, 2 + j] *= -1
        b = np.sum(z * z, axis=1)
        for start in range(0, len(ii), BLOCK):
            ix = ii[start : start + BLOCK]
            d = -2 * (x[ix] @ z.T)
            d += b
            d += a[ix, None]
            k = d.argmax(axis=1)
            h = d[np.arange(len(ix)), k] * lens.r
            peak = max(peak, float(h.max()))
            bad = np.flatnonzero(h > t * t + 1e-10)
            cuts.update(
                (int(3 * ix[u] + j + 1), int(yvar[idx[k[u]]])) for u in bad.tolist()
            )
    return sqrt(peak), cuts


def _decision(lens: _Lens, x: A, t: float, lab: Ids) -> tuple[str, float, Ids, int]:
    n = len(x)
    masks = lens.masks(x, t)
    ids = list(range(3 * n + 1, 4 * n + 1))
    count = 0
    best = 10.0
    with _Solver() as sat:
        for i, mask in enumerate(masks):
            sat.add_clause([3 * i + j + 1 for j in range(3) if mask[j]] + [-ids[i]])
        for _ in range(ROUNDS):
            if not sat.solve(assumptions=ids):
                core = np.array(sat.get_core() or ids) - 3 * n - 1
                return "U", best, core, count
            model = np.asarray(sat.get_model()[: 3 * n]).reshape(n, 3)
            ok = (model > 0) & masks
            if not np.all(ok.any(axis=1)):
                raise ArithmeticError
            j = np.where(ok[np.arange(n), lab], lab, ok.argmax(axis=1))
            radius, cuts = _cut(lens, x, j, t)
            best = min(best, radius)
            if not cuts:
                return "S", radius, j, count
            for a, b in sorted(cuts):
                sat.add_clause([-a, -b])
            count += len(cuts)
            if count > CAP:
                break
    return "?", best, lab, count


def _chain(r: float, k: float) -> tuple[float, A]:
    """Maximize c-b on one fixed cap for A,D,C,B propagation."""
    m = 0.5 / r - 1
    w = sqrt(1 - m * m)
    h = sqrt(3) * m / 2
    s = k - m * m / 2
    n = h * h + w * w
    delta = w * w - s * s / n
    z = sqrt(1 - 1.5 * k * k)
    offset = sqrt(delta / (1 + h * h / n)) * h / n
    t = s * h / n + offset * w
    b = s * w / n - offset * h
    c = sqrt(max(0, w * w - t * t - b * b))
    p = sqrt((1 - z * z) / 2)
    return m * z + (c - b) * p - k, np.array(
        [[-m, 0.0, 0.0, b, c], [-z / 2, sqrt(3) * z / 2, p, 0.0, p]],
    ) + np.array([[0, t, 0, 0, 0], [0.0, 0.0, 0.0, 0.0, 0.0]])


def _special(r: float) -> tuple[float, A]:
    lo, hi = 0.52, 0.68
    for _ in range(40):
        mid = (lo + hi) / 2
        if _chain(r, mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    _, pts = _chain(r, lo)
    return sqrt(2 * r * (1 + lo)), pts


def _regular(r: float) -> A:
    """Cap and limiting-contact orbit obstructions."""
    m = 0.5 / r - 1
    low, high = 0.4, 0.7
    for _ in range(50):
        k = (low + high) / 2
        t = sqrt(2 + 2 * k) - sqrt(3) * m
        c = sqrt(max(0, 1 - m * m - t * t))
        p = sqrt(0.75) * k
        z = sqrt(1 - 2 * p * p)
        if m * z + c * p > k:
            low = k
        else:
            high = k
    k = low
    t = sqrt(2 + 2 * k) - sqrt(3) * m
    c = sqrt(1 - m * m - t * t)
    p = sqrt(0.75) * k
    z = sqrt(1 - 2 * p * p)
    _, rows = _special(r)
    pts = np.array(
        [
            [-m, t, 0.0, 0.0, c],
            [-z / 2, sqrt(0.75) * z, p, 0.0, p],
            [0.0, 0.0, *([sqrt(1 / 3)] * 3)],
        ],
    )
    if m >= sqrt(0.4):
        pts = np.vstack(
            (
                pts,
                [-sqrt(0.4), 0.0, sqrt(0.6), 0.0, 0.0],
                [-0.5, 0.0, 0.0, sqrt(0.375), sqrt(0.375)],
            ),
        )
    return np.vstack((pts, rows))


def _extreme(r: float) -> A:
    """Five-orbit lower construction."""
    m = 0.5 / r - 1
    p = sqrt(1 - m * m)
    z, b, x, a, h, u, v, e = next(
        np.array(row[1:]) / 1e7 for row in SITES if row[0] == round(r * 1e5)
    )
    y = m * (1 - x) / p
    w = 1 - p * h / m
    c = sqrt((1 - z * z - b * b) / 2)
    d = sqrt(1 - x * x - y * y - a * a)
    g = sqrt(1 - w * w - h * h)
    f = sqrt(1 - u * u - v * v - e * e)
    return np.array(
        [
            [-m, 0.0, p, 0.0, 0.0],
            [z, 0.0, b, c, c],
            [x, -y, a, 0.0, d],
            [w, -h, g, 0.0, 0.0],
            [-u, v, e, 0.0, f],
        ],
    )


def _data(lens: _Lens, mode: int, seed: int) -> A:
    if mode == 0:
        return _rays(lens, 3)
    if mode == 1:
        return _mesh(lens, 0, seed)
    x = np.vstack((_tight(lens, 13), _mesh(lens, 900, seed)))
    if mode == HARD:
        w = _regular(lens.r) if lens.reg else _extreme(lens.r)
        x = np.vstack((x, w))
    _, idx = np.unique(np.round(x, 9), axis=0, return_index=True)
    return x[np.sort(idx)]


def _check(lens: _Lens, x: A, lab: Ids, goal: float) -> None:
    if np.max(np.sum(x * x, axis=1)) > 1 + 1e-8:
        raise ArithmeticError
    d = lens.r * np.sum(
        (x[:, None] - np.pad(lens.contacts, ((0, 0), (0, 3)))) ** 2,
        axis=2,
    )
    if np.max(d) > 1 + 1e-8 or not np.all(lens.masks(x, goal)[np.arange(len(x)), lab]):
        raise ArithmeticError
    # Compare every transformed pair directly, without the separation oracle.
    for perm, rot in lens.sym:
        for i, j in enumerate(perm):
            a = x[lab == i] @ rot
            b = x[lab == j]
            if not len(a) or not len(b):
                continue
            a[:, 2:] *= -1
            a[:, j + 2] *= -1
            norms = np.sum(b * b, axis=1)
            for n in range(0, len(a), 128):
                part = a[n : n + 128]
                sq = np.sum(part * part, axis=1)[:, None] + norms - 2 * (part @ b.T)
                if sq.max() * lens.r > goal**2 + 1e-8:
                    raise ArithmeticError


def _measure(lens: _Lens, mode: int, seed: int, start: float) -> float:
    x = _data(lens, mode, seed)
    hi, lo = 1.16, 0.85
    logs = []
    s = x[:, :2] @ lens.contacts.T
    lab = np.where(lens.masks(x), s + 1.35 * x[:, 2:], -10).argmax(axis=1)
    proven = False
    for trial in range(14):
        guesses = [start + 0.004, start - 0.00001, 0.99, start + 0.012, start - 0.012]
        goal = guesses[trial] if trial < len(guesses) else (hi + lo) / 2
        if not lo < goal < hi:
            continue
        verdict, ach, v, _ = _decision(lens, x, goal, lab)
        logs.append(f"{goal:.6f}{verdict}")
        if verdict == "U":
            lo = goal
        elif verdict == "S":
            lab = v
            cap = lens.r * np.max(
                np.sum((x[:, :2] - lens.contacts[lab]) ** 2, axis=1)
                + np.sum(x[:, 2:] ** 2, axis=1),
            )
            hi = min(hi, max(ach, sqrt(cap)) + 1e-8)
            proven = True
        elif trial >= len(guesses):
            break
        if hi - lo < LIMIT:
            break
    if proven:
        _check(lens, x, lab, hi)
    stdout.write(
        f"{lens.r:.7f} {int(lens.reg)} {mode} {len(x)} {lo:.7f} "
        f"{hi if proven else 0:.7f} {' '.join(logs)}\n",
    )
    stdout.flush()
    return hi


if __name__ == "__main__":
    for ii in map(int, argv[1].split(",")):
        for shape in (True, False):
            if ii == len(RADII) - 1 and not shape:
                continue
            lens = _Lens.create(RADII[ii], reg=shape)
            estimate = (
                (0.984314, 0.989684, 1.00752, 1.027235, 1.052438)[ii]
                if shape
                else (0.989327, 0.995448, 1.0073, 1.0266, 1.052438)[ii]
            )
            for level in map(int, argv[2]):
                _measure(lens, level, 815 if level != HARD else 321, estimate)
