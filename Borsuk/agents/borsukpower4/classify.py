"""One exact primal or circuit certificate per optimal graph colouring."""

import gzip
import json
import sys
import time
from collections import Counter

import numpy as np

from circuits import kernel
from count import enumerate_labels
from exactlp import alternative, comparisons, coordinates, dot, verify
from fit import sep, separate
from hard import ROOT, geometry


def run(k: str, row: list, cap: int):
    t0 = time.process_time()
    x, _ = geometry(row)
    z = np.array([[float(v) for v in q] + [1.0] for q in x])
    h = coordinates(x)
    len(x)
    cache = []
    counts = Counter()
    path = ROOT / f"fast{k}.jsonl.gz"
    with gzip.open(path, "wt", compresslevel=5) as f:
        for i, y in enumerate(enumerate_labels(row, cap)):
            cols = comparisons(h, y)
            proof = None
            for need, c in cache:
                if all(y[j] == v for j, v in need):
                    proof = (None, c)
                    counts["cache"] += 1
                    break
            if proof is None:
                lab = np.array(y, np.int64)
                w, s, _margin = separate(z, lab)
                if w is not None:
                    b = np.rint(w[:4].ravel() * 1.0e12).astype(np.int64).tolist()
                    if all(dot(a, b) > 0 for a in cols):
                        proof = (b, None)
                        counts["float"] += 1
                if s is not None:
                    ids = [4 * int(v) + int(j) - (int(c) < int(j)) for v, c, j in s]
                    try:
                        weights = kernel([cols[j] for j in ids])
                        proof = (None, list(map(list, zip(ids, weights, strict=True))))
                        counts["kernel"] += 1
                    except (AssertionError, StopIteration):
                        pass
                if proof is None:
                    near = sep(z, lab)[0]
                    _, _, vt = np.linalg.svd(near, full_matrices=False)
                    # Positive dependence certificates in singular rows are often
                    # limits of nearby strictly separated winner assignments.
                    priority = list(
                        dict.fromkeys(
                            (ids if s is not None else [])
                            + [int(t) for t in np.argsort(abs(near @ vt[-1]))]
                        )
                    )
                    try:
                        proof = alternative(cols, priority)
                    except RuntimeError:
                        proof = alternative(cols)
                    counts["exact"] += 1
                if proof[1] is not None:
                    cache.append((sorted({(j // 4, y[j // 4]) for j, a in proof[1]}), proof[1]))
            verify(cols, proof)
            counts["primal" if proof[0] is not None else "dual"] += 1
            f.write(json.dumps(proof, separators=(",", ":")) + "\n")
            if i % 250 == 249:
                print(k, i + 1, dict(counts), round(time.process_time() - t0, 2), flush=True)
    print("done", k, dict(counts), round(time.process_time() - t0, 2), flush=True)


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    for k in sys.argv[1:]:
        run(k, data[k], 20000)
