"""Preserve integer point sets and rounded anchor frames for portable SAT replay."""

import gzip
import json

from anchor import KINDS, RADII, ROOT, frame, points, verify_lens
from report import verify


def pack() -> None:
    rows = {}
    for i, r in enumerate(RADII):
        for k in KINDS:
            name = f"{i}-{k}"
            path = ROOT / "graph" / (name + ".json")
            a, b = json.loads(path.read_text())[2]
            extra = i == 2 and k in ("one", "regular")
            x = points(r, k, 16000 if extra else 5000)
            p = frame(r, k)
            verify_lens(r, k, x, p)
            verify(x[:1200], a[1], a[0])
            verify(x[:5000], b[1], b[0])
            if extra:
                _, _, t, lab = json.loads((ROOT / f"dense-{k}.json").read_text())
                verify(x, lab, t)
            rows[name] = [p, x.tolist()]
    (ROOT / "points.gz").write_bytes(
        gzip.compress(json.dumps(rows, separators=(",", ":")).encode(), mtime=0),
    )


if __name__ == "__main__":
    pack()
