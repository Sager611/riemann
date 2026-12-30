"""One a posteriori growth check on all support meshes. Keep only nondominated cubes."""

import json
from contextlib import redirect_stdout
from io import StringIO
from time import process_time

from clip import ROOT, verify


def valid(data):
    with redirect_stdout(StringIO()):
        try:
            verify(data)
        except AssertionError:
            return False
    return True


def run() -> None:
    begin = process_time()
    count = 0
    cubes = []
    for f in sorted(ROOT.glob("tile-*.json")):
        data = json.loads(f.read_text())
        d, lo, _, _ = data
        hi = lo + min(2000, lo // 2)
        while hi - lo > 1:
            test = (hi + lo) // 2
            data[1] = test
            if valid(data):
                lo = test
            else:
                hi = test
            count += 1
        data[1] = lo
        assert valid(data)
        cubes.append((d - lo, d + lo, d, data))
    kept = []
    for left, h, d, vals in cubes:
        if any(a <= left and b >= h and dd != d for a, b, dd, _ in cubes):
            continue
        kept.append(vals)
    print(len(kept), count, round(process_time() - begin, 3), flush=True)
    (ROOT / "tiles.json").write_text(json.dumps(kept, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    run()
