"""Certify a true regular-simplex fan has exactly the recorded assignments."""

import numpy as np

from core import IntArray, M


def certify(x: IntArray, w: IntArray) -> tuple[IntArray, int, int]:
    # Inputs: |x|_infinity<10^7 and |W|_infinity<=10^8. Score products
    # are <5e15; W^T W products <5e16. Both fit int64.
    assert x.min() > -M and x.max() < M and x.shape[1] == 4
    assert w.shape == (5, 5) and w.min() >= -(10**8) and w.max() <= 10**8
    s = x @ w[:, :4].T + M * w[:, 4]
    labels = s.argmax(1)
    ordered = np.partition(s, 3, axis=1)
    gap = int(np.min(ordered[:, 4] - ordered[:, 3]))
    y = w[:, :4]
    gram = y.T @ y
    total = y.sum(0)
    # H=Y^T P Y. Bound ||5H-5L²I||_2 by the absolute row sum.
    L = 10**8
    error = max(
        sum(
            abs(5 * int(gram[i, j]) - int(total[i]) * int(total[j]) - 5 * L * L * int(i == j))
            for j in range(4)
        )
        for i in range(4)
    )
    assert error < 5 * L * L
    # ||P Y-LQ||_2 <= ||H-L²I||_2/L. Centre subtraction is common.
    # Since ||x||<=2M, score differences move by <=4M*error/(5L).
    assert 5 * L * gap > 4 * M * error, (gap, error)
    return labels, gap, error
