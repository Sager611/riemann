"""Replay all score strips, aggregate worst-case lengths and random panels."""

import json
import sys
from math import isqrt

import numpy as np

from assess import NAMES4, NAMES5, verify
from cloud import FILES, ROOT, M, read


def report(replay: bool) -> None:
    output = []
    top = {}
    cases = {4: [], 5: []}
    for path in FILES:
        key = path.stem
        rows, values = json.loads((ROOT / "scores" / (key + ".json")).read_text())
        k = 4 if int(key.split("-")[1]) < 6 else 5
        names = NAMES4 if k == 4 else NAMES5
        assert list(rows) == names and len(names) == len(values)
        if k == 4:
            z, v = json.loads((ROOT / "tilt" / (key + ".json")).read_text())
            assert z["pure"][0] == 60000000 and not z["pure"][6] and v[0] == v[1]
            rows["axis"] = rows["free"] = z["pure"]
            values[2] = values[3] = v[0]
        if replay:
            x, p = read(path)
            w = (p + 50000) // 100000
            assert np.abs(p - 10**5 * w).max() <= 50000
            assert len(p) == k and verify(x, w, rows) == values
        for name, val in zip(names, values, strict=True):
            high = isqrt(val[0]) + 1
            if name not in top or high > top[name][0]:
                top[name] = (high, key)
        panel = list(map(int, (ROOT / "rotations" / (key + ".txt")).read_text().split()))
        assert len(panel) == 7
        assert 0 <= panel[1] <= panel[2] <= panel[3] <= 1024
        assert 0 <= panel[4] <= panel[5] <= panel[6] <= 1024
        cases[k].append(panel)
        output.append(
            "\t".join(
                map(
                    str,
                    [
                        key,
                        k,
                        *[(isqrt(v[0]) + 1) for v in values],
                        *(["-"] * (5 - len(values))),
                        *panel,
                    ],
                )
            )
        )
    assert len(cases[4]) == 96 and len(cases[5]) == 93
    for name, (high, key) in top.items():
        print(name, high / M, key)
    for k, data in cases.items():
        a = np.array(data, np.int64)
        print(k, len(data), a.min(0).tolist(), a.mean(0).round(2).tolist(), a.max(0).tolist())
    raw = (
        "key\tk\tcap-or-nearest\tper-or-weighted\taxis\tfree\tshift\tedges\t9999lo\t9999nom\t9999hi\t995lo\t995nom\t995hi\n"
        + "\n".join(output)
        + "\n"
    )
    path = ROOT / "TABLE.tsv"
    if path.exists():
        assert path.read_text() == raw
    else:
        path.write_text(raw)


if __name__ == "__main__":
    report("--quick" not in sys.argv)
