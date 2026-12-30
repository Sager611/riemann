"""Falsification sweep. Select by free threshold after two unrelated initializations."""

import json

from core import ROOT, WORK, generate
from map import diameters, free, measure
from sample import known, read

PILOTS = ROOT / "pilots.json"


def sweep() -> None:
    if PILOTS.exists():
        rows = json.loads(PILOTS.read_text())
    else:
        rows = []
    # Distinct worst families among the 4- and 5-site cases.
    cases = [
        read(f)
        for f in known()
        if int(f.stem.split("-")[2]) in (37, 313, 757) and f.stem.endswith("-8192")
    ]
    selected = []
    for group in [0, 1]:
        candidates = sorted([s for s in cases if (s.j >= 6) == bool(group)], key=lambda s: -s.high)
        used = set()
        for s in candidates:
            if s.j in used:
                continue
            selected.append([s.i, s.j])
            used.add(s.j)
            if len(used) == 2:
                break
    print("adverse", selected, flush=True)
    for i, j in selected:
        group = []
        for trial in range(10):
            seed = 4411 + trial * 157
            mode = [1, 3, 2, 0, 3][trial % 5]
            old = [z for z in rows if z[:3] == [i, j, seed]]
            if old:
                row = old[0]
            else:
                _, y, _, _ = generate(i, j, seed, mode, 2048)
                out = [free(WORK / "raw", [1024, 2048], seed + p) for p in (0, 79)]
                best = min(v[0] for v in diameters(y, out))
                row = [i, j, seed, mode, best]
                rows.append(row)
                PILOTS.write_text(json.dumps(rows, separators=(",", ":")) + "\n")
            group.append(row)
        for _, _, seed, mode, v in sorted(group, key=lambda row: -row[-1])[:2]:
            measure(i, j, seed, mode, 8192)
        worst = max(
            [read(f) for f in known() if f.name.startswith(f"{i}-{j}-")], key=lambda s: s.high
        )
        measure(i, j, worst.seed, worst.mode, 16384)


if __name__ == "__main__":
    sweep()
