"""Negative controls. No writes to the witness bank."""

import json

import cycles
import dsatur
from exact import ROOT, check, decode


def main():
    for key in ("radius", "direction", "collision", "codes", "swap", "duplicate"):
        row = json.loads((ROOT / "tests.json").read_text())["compact-1"]
        if key == "radius":
            row[0] = 10**11
        if key == "direction":
            row[1][0][-1] = 0
        if key == "collision":
            row[2][0][0] = 10**11
        if key == "codes":
            row[3][0] = row[3][1]
        if key == "swap":
            row[4][0][0], row[4][0][1] = row[4][0][1], row[4][0][0]
        if key == "duplicate":
            row[4][0][0] = row[4][0][1]
        for verifier in (lambda r: check(decode(r)), cycles.check):
            try:
                verifier(row)
            except (AssertionError, ZeroDivisionError):
                continue
            raise RuntimeError(f"accepted {key}")
        print(key, "rejected twice")
    row = json.loads((ROOT / "tests.json").read_text())["compact-1"]
    row[5][0][0] = 10**11
    try:
        check(decode(row))
    except AssertionError:
        pass
    else:
        raise RuntimeError("invalid offset accepted")
    col = json.loads((ROOT / "free.json").read_text())["compact-1"]
    col[0] = [0] * len(col[0])
    try:
        dsatur.audit(row, col)
    except AssertionError:
        pass
    else:
        raise RuntimeError("invalid free labelling accepted")
    print("offset and colour corruptions rejected")


if __name__ == "__main__":
    main()
