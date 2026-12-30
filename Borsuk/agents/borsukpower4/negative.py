"""Receipt controls, never changing the data on disk."""

import json
from copy import deepcopy

from audit import verify
from balance import code
from exactlp import coordinates
from hard import ROOT, check, geometry

if not __debug__:
    raise RuntimeError("use assertions")


def rejects(f):
    try:
        f()
    except (AssertionError, ZeroDivisionError, StopIteration):
        return
    raise RuntimeError("accepted corruption")


def main():
    data = json.loads((ROOT / "hard.json").read_text())
    for key, original in data.items():
        subset = json.loads((ROOT / f"essential{key}.json").read_text())
        for defect in range(5):
            row = deepcopy(original)
            if defect == 0:
                row[0][0][0][1] += 1
            if defect == 1:
                row[1][0][0] = 10**12
            if defect == 2:
                row[1][1] = row[1][0]
            if defect == 3:
                row[2:4] = [0, 1]
            if defect == 4:
                row[4] = [[0] * 5] * 5
            rejects(lambda r=row: check(r))
            rejects(lambda r=row, key=key, subset=subset: verify(int(key), r, subset))
        b = deepcopy(subset)
        b[0][2] = [[0] * 5] * 5
        rejects(lambda key=key, original=original, b=b: verify(int(key), original, b))
        print(key, "five common corruptions and one isolation error rejected")
    x, _ = geometry(data["4"])
    h = coordinates(x)
    _, _, support, weights = next(
        z for z in json.loads((ROOT / "hardstress.json").read_text())["4"] if z[2]
    )
    weights[1] += 1
    rejects(lambda: code(h, support, weights))
    print("stress corruption rejected")


if __name__ == "__main__":
    main()
