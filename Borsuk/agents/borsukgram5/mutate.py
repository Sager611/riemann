"""Negative controls. No certificate is changed on disk."""

import json
from copy import deepcopy

import check
import corners
import cross
import span
from points import ROOT


def main() -> None:
    original = json.loads((ROOT / "cert/light.json").read_text())
    for name in ["box", "eigenvalue", "frame", "sign", "cuts", "cap"]:
        data = deepcopy(original)
        if name == "box":
            data[2] *= 2
        if name == "eigenvalue":
            data[3] += 100
        if name == "frame":
            data[5][0][2] += 8
        if name == "sign":
            data[7][2] = [-a for a in data[7][2]]
        if name == "cuts":
            data[8][0] = []
        if name == "cap":
            data[6][1] -= 100
        for verify in (check.check, cross.check):
            try:
                verify(json.dumps(data))
            except AssertionError:
                continue
            raise RuntimeError(f"{verify.__module__} accepted {name}")
        print(name, "rejected twice")
    for change in (-1000, 400000000):
        data = [json.loads(path.read_text()) for path in sorted((ROOT / "supports").glob("*.json"))]
        data[2 if change < 0 else 4][1] += change if change < 0 else 400000000
        try:
            span.verify([(span.BASIS[k], item[1]) for k, item in enumerate(data)])
        except AssertionError:
            pass
        else:
            raise RuntimeError("accepted support")
        try:
            corners.certify([json.dumps(block) for block in data])
        except AssertionError:
            pass
        else:
            raise RuntimeError("accepted support")
        print("support", change, "rejected twice")


if __name__ == "__main__":
    main()
