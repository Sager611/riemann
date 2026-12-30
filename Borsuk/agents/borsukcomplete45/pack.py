"""Compress each closed-cell certificate to only the lattice witnesses it actually uses."""

import json

from core import ROOT, radius
from sample import known, read

DEST = ROOT / "cert"


def main() -> None:
    DEST.mkdir(exist_ok=True)
    for path in known():
        name = path.stem + ".json"
        t, cuts = json.loads((ROOT / "outer" / name).read_text())
        s = read(path)
        score = ROOT / "replacement" / name
        w = (
            json.loads(score.read_text())
            if score.exists()
            else json.loads((ROOT / "best" / name).read_text())[0][0]
        )
        ids = sorted({p[0] for group in cuts for p in group if p[0] >= 0})
        index = {p: i for i, p in enumerate(ids)}
        index[-1] = -1
        for group in cuts:
            for p in group:
                p[0] = index[p[0]]
        r = radius(s.i, s.j)
        result = [r.numerator, r.denominator, t, w, s.x[ids].tolist(), cuts]
        (DEST / name).write_text(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
