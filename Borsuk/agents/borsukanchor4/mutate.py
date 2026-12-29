"""Falsification controls: both checkers must reject each corrupted record."""

import json
from copy import deepcopy
from pathlib import Path

import clip
import walk

ROOT = Path(__file__).resolve().parent


def main() -> None:
    record = json.loads((ROOT / "rule363000.json").read_text())
    for name in (
        "radius",
        "target",
        "ordinary plane",
        "mixed plane",
        "rank",
        "vertical",
        "missing supports",
    ):
        trial = deepcopy(record)
        if name == "radius":
            trial[0][0] = 362500
        elif name == "target":
            trial[0][3] = 999500
        elif name == "ordinary plane":
            trial[2][0] += 500
        elif name == "mixed plane":
            trial[10][-1] += 200000
        elif name == "rank":
            trial[5][3] += 3000000
        elif name == "vertical":
            trial[3][3] += 1
        else:
            del trial[10:]
        for test in (clip.validate, walk.verify):
            try:
                test(trial)
            except AssertionError:
                continue
            raise RuntimeError(f"{test.__module__} accepted {name}")
        print(name, "rejected twice", flush=True)


if __name__ == "__main__":
    main()
