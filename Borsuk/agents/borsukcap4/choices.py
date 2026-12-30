"""Count how few frame choices already cover the exact bank; no claim of global minimality."""

import json
from fractions import Fraction as Q
from itertools import combinations, product

from exact import ROOT
from finite import fit
from rings import inputs


def main() -> None:
    modes = list(product([0, 5, 6, 7, 8], [60, -60]))
    rows = {}
    for name, p, x in inputs():
        row = {}
        for k, m in enumerate(modes):
            r = fit(p, x, Q(".95"), [m])
            if r:
                row[k] = r[0][2]
        rows[name] = row
        print(name, sorted(row), flush=True)
    for n in range(1, 11):
        choices = [
            v for v in combinations(range(10), n) if all(set(v) & set(row) for row in rows.values())
        ]
        if choices:
            print(n, choices[:10])
            break
    out = ROOT / "choices.json"
    data = json.dumps(rows, separators=(",", ":")) + "\n"
    if out.exists():
        assert out.read_text() == data
    else:
        out.write_text(data)


if __name__ == "__main__":
    main()
