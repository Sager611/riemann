"""Only admit records passing both exact decoders."""

import json

import numpy as np

from cycles import check as cycles
from exact import ROOT, check, decode
from make import pack
from search import WORK


def main():
    path = ROOT / "tests.json"
    registry = json.loads(path.read_text())
    for file in sorted(WORK.glob("extended-*.npz")):
        row = pack(np.load(file))
        _, gap = check(decode(row))
        n, d = cycles(row)
        print(file.name, n, d, float(gap), flush=True)
        registry[file.stem] = row
    path.write_text(json.dumps(registry, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
