"""Independent exact check including contacts, near ties and unseen boundary rays."""

import gzip
import json
from fractions import Fraction as Q
from math import isqrt

import numpy as np

from core import KINDS, ROOT, F, IntArray, M, inv, radius, verify
from map import diameters
from rigid import certify
from sample import Sample, known, read

L = 10**8
NAMES = ["contact", "medoid", "far", "swaps", "logit", "affine", "moved", "fixed"]


def apex(w: IntArray) -> Q:
    # s_i = a_i . x + b_i; unweighted sites = common apex plus
    # a uniformly scaled cospherical shift of the score normals.
    v = w.tolist()
    rows = [[Q(u - z) for u, z in zip(row, v[0], strict=True)] for row in v[1:]]
    mat = inv([row[:4] for row in rows])
    z = [-sum(a * b[4] for a, b in zip(row, rows, strict=True)) for row in mat]
    return sum((q * q for q in z), Q())


def squared_apex(w: IntArray) -> Q:
    shift = [int(v) for v in w[:, 4]]
    return Q(5 * sum(v * v for v in shift) - sum(shift) ** 2, 5 * L * L)


def test_matrix(x: IntArray, w: IntArray, fan: bool) -> tuple[IntArray, IntArray]:
    assert w.shape == (5, 5) and w.min() >= -L and w.max() <= L and w.dtype == np.int64
    score = x @ w[:, :4].T + M * w[:, 4]
    delta = 0
    if fan:
        y = w[:, :4].tolist()

        # Pairwise differences formula for 5 times the centred Gram.
        def entry(i: int, j: int) -> int:
            return sum(
                (a[i] - b[i]) * (a[j] - b[j]) for k, a in enumerate(y) for b in y[:k]
            ) - 5 * L * L * (i == j)

        error = max(sum(abs(entry(i, j)) for j in range(4)) for i in range(4))
        assert error < 5 * L * L
        delta = (4 * M * error + 5 * L - 1) // (5 * L)
        assert delta <= 26 * L
    return score, score.max(1)[:, None] - score <= delta


def verify_case(s: Sample) -> dict:
    # Recheck both the seed points and every rounded continuation.
    path = s.name + ".json"
    dims = len(s.basis)
    suffix, values = json.loads(gzip.decompress((ROOT / "holdout" / (s.name + ".gz")).read_bytes()))
    assert len(suffix) == 2048
    x = np.vstack((s.x, np.array(suffix, dtype=np.int64)))
    _ = verify(radius(s.i, s.j), KINDS[s.j], s.basis, x)
    for i, p in enumerate(s.basis):
        assert (
            sum((int(x[i, j]) * F - a * M) ** 2 for j, a in enumerate(p + [0] * (5 - dims)))
            <= (20 * F) ** 2
        )
    v, raw, _, _, base = json.loads((ROOT / "rules" / path).read_text())
    ids, site_result = json.loads((ROOT / "sites" / path).read_text())
    z, top = json.loads((ROOT / "best" / path).read_text())
    mat = [np.array(w, dtype=np.int64) for w in z]
    assert not np.any(mat[2][:, 4])
    labels = []
    flags = []
    for group in [*v, ids]:
        assert len(set(group)) == len(group) == 5 and min(group) >= 0 and max(group) < s.n
        score = -np.stack([np.sum((x - x[i]) ** 2, axis=1) for i in group], axis=1)
        best = score.max(1)[:, None]
        valid = score == best
        valid[:dims] = best[:dims] - score[:dims] <= 120 * M
        flags.append(valid)
        labels.append(score.argmax(1))
    for k, w in enumerate([np.array(raw, np.int64), *mat]):
        score, valid = test_matrix(x, w, k >= 2)
        if k >= 2:
            labels0, _, _ = certify(x[: s.n], w)
            assert np.array_equal(labels0, score[: s.n].argmax(1))
        valid[:dims] |= score[:dims].max(1)[:, None] - score[:dims] <= 110 * L
        flags.append(valid)
        labels.append(score.argmax(1))
    # The direct training scores use the lowest-index winner. Below we
    # include every additional incidence permitted by the tie strips.
    init = diameters(x[: s.n], ["".join(map(str, y[: s.n])) for y in labels])
    assert init == base[:8] + [site_result, base[8], *top]
    ext = diameters(x, ["".join(map(str, y)) for y in (labels[8], *labels[-3:])])
    assert ext == values
    masks = np.stack([m @ np.array([1, 2, 4, 8, 16], np.int64) for m in flags])
    extras = np.zeros((len(flags), len(x)), dtype=np.int64)
    for k, f in enumerate(flags):
        ambiguous = np.flatnonzero(f.sum(1) > 1)
        for i in ambiguous:
            mask = (masks[k] & masks[k, i]) != 0
            extras[k, i] = np.sum((x[mask] - x[i]) ** 2, axis=1).max()
    # Score the four final rules on extensions. Handle possible additional
    # labels at true contacts and polar rounding by the union of cells.
    upp = []
    for k, t in zip((8, 10, 11, 12), values, strict=True):
        upp.append(isqrt(max(t[0], int(extras[k].max()))) + 1 + 42)
    a = apex(mat[0])
    c = squared_apex(mat[1])
    r = radius(s.i, s.j)
    assert max(a, c) < 1 + r and (1 + r - max(a, c)) ** 2 > 4 * r
    assert a < Q('.34')**2 and c < Q('.195')**2
    return {
        "train": [isqrt(r[0]) + 1 for r in init],
        "extended": upp,
        "apex": [isqrt(q.numerator * M * M // q.denominator) + 1 for q in (a, c)],
        "ambiguous": int((extras > 0).sum()),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    out = ROOT / "exact"
    out.mkdir(exist_ok=True)
    for path in known():
        dest = out / (path.stem + ".json")
        row = verify_case(read(path))
        if dest.exists():
            assert row == json.loads(dest.read_text())
        else:
            dest.write_text(json.dumps(row, separators=(",", ":")) + "\n")
        print(path.stem, *row["extended"], *row["apex"], row["ambiguous"], flush=True)
