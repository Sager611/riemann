"""Fast seed ranking. Approximate scores only; use pilot.py for checking."""

import json
import re
import sys
import tempfile
from pathlib import Path

from pilot import BOXES, ROOT, WORK, mesh, nearby, shape

OUT = ROOT / "screen"


def run(key: str, num: int) -> None:
    OUT.mkdir(exist_ok=True)
    box = shape(key)
    f = OUT / (key + ".json")
    got = json.loads(f.read_text()) if f.exists() else []
    near = nearby(box)
    picks = []
    for i in near:
        if all((i == j or BOXES[i][:8] != BOXES[j][:8]) for j in picks):
            picks.append(i)
        if len(picks) == num:
            break
    for i in picks:
        if any(s[1] == i for s in got):
            continue
        with tempfile.TemporaryDirectory(dir=WORK) as d:
            m = mesh(box, 8, i, Path(d))
            result = re.search(r"T=([0-9.]+)", m.line)
            t = float(result[1]) if result else 9.0
            got.append([t, i, m.cpu])
            f.write_text(json.dumps(sorted(got), separators=(",", ":")) + "\n")
    print(key, len(got), sorted(got)[:3], flush=True)


if __name__ == "__main__":
    for key in sys.argv[2:]:
        run(key, int(sys.argv[1]))
