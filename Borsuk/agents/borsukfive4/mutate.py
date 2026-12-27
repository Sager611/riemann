"""Destructive controls, in memory. Both replays must reject each change."""

import json
from copy import deepcopy
from pathlib import Path

import check
import cross


def main() -> None:
    original: list[check.Cell] = json.loads(Path(__file__).with_name("cells.json").read_text())
    for name in ("hole", "penalty", "horizontal", "cap", "score", "cuts"):
        cells = deepcopy(original)
        if name == "hole":
            cells[1][0][0] += 1
        elif name == "penalty":
            cells[0][1] = [0] * 9
        elif name == "horizontal":
            cells[1][2][2] += 1000
        elif name == "cap":
            cells[1][6][4] += 1000
        elif name == "score":
            cells[0][0][5] -= 2000000
        elif name == "cuts":
            cells[0][-1] = []
        for replay in (check.check, cross.check):
            try:
                replay(cells)
            except AssertionError:
                continue
            raise RuntimeError(f"{replay.__module__} accepted {name}")
        print(name, "rejected twice")


if __name__ == "__main__":
    main()
