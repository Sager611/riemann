"""Bounded wave-2 pilot: exact admissible d=4 cliques, sampled frames only."""
# ruff: noqa: INP001

from itertools import product
from sys import argv, stdout

import numpy as np
from numpy.typing import NDArray

IntArray = NDArray[np.int64]
BoolArray = NDArray[np.bool_]


def _force_cover(ae: BoolArray, compatible: BoolArray, labels: IntArray) -> None:
    pairs = np.argwhere(np.triu(ae, 1))
    masks: list[int] = []
    kept: list[int] = []
    for i, (x, y) in enumerate(pairs.tolist()):
        mask = sum(1 << j for j, lab in enumerate(labels) if lab[x] == lab[y] == 0)
        if mask:
            masks.append(mask)
            kept.append(i)
    pairs = pairs[kept]
    full = (1 << len(labels)) - 1
    rng = np.random.default_rng(611)
    record = -1
    for restart in range(128):
        remaining = full
        avail = np.ones(len(pairs), dtype=np.bool_)
        jitter = rng.uniform(0.8, 1.3, size=len(pairs))
        n = 0
        while remaining and np.any(avail):
            gain = np.array([(mask & remaining).bit_count() for mask in masks])
            value = np.where(avail, jitter * gain, -1)
            selected = int(np.argmax(value))
            if gain[selected] == 0:
                break
            x, y = pairs[selected]
            allowed = compatible[x] & compatible[y]
            avail &= allowed[pairs[:, 0]] & allowed[pairs[:, 1]]
            remaining &= ~masks[selected]
            n += 1
        covered = len(labels) - remaining.bit_count()
        if covered > record:
            record = covered
            stdout.write(f"Restart {restart}: {covered}/{len(labels)} ({n} pairs)\n")
            stdout.flush()
        if not remaining:
            break
    stdout.write(f"{len(pairs)} sampled-active forced-cone pairs\n")


def _solve(count: int, a_edges: IntArray, edges: IntArray, labels: IntArray) -> bool:
    graph: list[list[int]] = [[] for _ in range(2 * count)]
    rev: list[list[int]] = [[] for _ in range(2 * count)]

    def arc(u: int, v: int) -> None:
        graph[u].append(v)
        rev[v].append(u)

    for x, y in a_edges.tolist():
        if labels[x] == labels[y] == 0:
            return False
        arc(x, y + count)
        arc(y, x + count)
    for x, y in edges.tolist():
        if labels[x] == labels[y] and labels[x] != 0:
            arc(x + count, y)
            arc(y + count, x)
    for x in np.flatnonzero(labels == 0).tolist():
        arc(x + count, x)

    return _consistent(graph, rev)


def _consistent(graph: list[list[int]], rev: list[list[int]]) -> bool:
    order: list[int] = []
    visited = [False] * len(graph)

    def forward(x: int) -> None:
        if visited[x]:
            return
        visited[x] = True
        for y in graph[x]:
            forward(y)
        order.append(x)

    component = [-1] * len(graph)

    def backward(x: int, root: int) -> None:
        component[x] = root
        for y in rev[x]:
            if component[y] == -1:
                backward(y, root)

    for k in range(len(graph)):
        forward(k)
    for k in reversed(order):
        if component[k] == -1:
            backward(k, k)
    count = len(graph) // 2
    return all(component[i] != component[i + count] for i in range(count))


def _main() -> None:
    den = 4
    vv = [
        (*lam, *u)
        for lam in product(range(den + 1), repeat=4)
        if sum(lam) == den
        for u in product(range(-den, den + 1), repeat=3)
        if sum(x * x for x in (*lam, *u)) == den * den and any(u)
    ]
    pts: IntArray = np.array(vv, dtype=np.int64)
    gram = pts @ pts.T
    w = pts[:, :4]
    maxima = (w == w.max(axis=1, keepdims=True)).astype(np.int64)
    ae = (gram == 0) & ((maxima @ maxima.T) > 0)
    be = gram == 0
    compatible = gram >= 0
    rng = np.random.default_rng(4105)
    sites = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    frames = []
    for _ in range(128):
        q, r = np.linalg.qr(rng.normal(size=(3, 3)))
        frames.append(q * np.where(np.diag(r) < 0, -1, 1))
    labels = np.array(
        [np.argmax(pts[:, 4:] @ frame @ sites.T, axis=1) for frame in frames],
    )
    if "--force-cover" in argv:
        _force_cover(ae, compatible, labels)
        return
    worst = -1
    for attempt in range(128):
        avail = np.ones(len(pts), dtype=np.bool_)
        chosen: list[int] = []
        scores = (ae.sum(axis=0) + 1).astype(np.float64)
        while np.any(avail):
            ranks = np.where(avail, scores * rng.random(len(pts)), -1)
            index = int(np.argmax(ranks))
            chosen.append(index)
            avail &= compatible[index]
            avail[index] = False
            scores += 5 * ae[index] + be[index]
        through = np.ix_(chosen, chosen)
        ax = np.argwhere(np.triu(ae[through], 1))
        bx = np.argwhere(np.triu(be[through], 1))
        wins = sum(_solve(len(chosen), ax, bx, frame[chosen]) for frame in labels)
        if 128 - wins > worst:
            worst = 128 - wins
            stdout.write(
                f"pool {attempt}, size {len(chosen)}, clauses {len(ax)}/{len(bx)}, "
                f"sampled failures {worst}/128\n",
            )
            stdout.flush()
        if not wins:
            stdout.write(f"candidate rows: {pts[chosen].tolist()}\n")
            return
    stdout.write(f"No all-sample candidate; denominator {den}, pool {len(pts)}\n")


if __name__ == "__main__":
    _main()
