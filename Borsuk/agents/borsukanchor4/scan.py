"""Nested graph thresholds on extreme tetrahedra."""

import json
import subprocess
import sys

from anchor import KINDS, RADII, ROOT, colorable, distances, points, verify_lens

if not __debug__:
    raise RuntimeError("assertions required")
OUT = ROOT / "graph"


def scan(i: int, k: int) -> None:
    r = RADII[i]
    name = KINDS[k]
    dest = OUT / f"{i}-{name}.json"
    if dest.exists():
        return
    x = points(r, name, 5000)
    verify_lens(r, name, x)
    raw = "\n".join(" ".join(map(str, row)) for row in x)
    tries = []
    for seed in [141, 211]:
        ans = subprocess.run(
            [ROOT / "paint"],
            input=f"5000 {seed} 1.0\n" + raw + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        ts = []
        for line in ans.stdout.splitlines():
            _, t, c = line.split()
            ts.append((int(t), c))
        tries.append(ts)
    results = [min(vals) for vals in zip(*tries, strict=True)]
    small = min(results[0][0], results[1][0])
    d = distances(x[:1200])
    trials = []
    for t in range(small - 5, small - 81, -5):
        val, *_ = colorable(d, t, 4000)
        trials.append((t, val))
        if val == "U":
            break
    assert trials[-1][-1] == "U"
    print(i, name, small, results[1][0], trials[-1], flush=True)
    dest.write_text(json.dumps([r, name, results, trials], separators=(",", ":")) + "\n")
    if trials[-1][0] >= 1000:
        raise RuntimeError("unit obstruction; stop")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    if len(sys.argv) > 1:
        scan(int(sys.argv[1]), int(sys.argv[2]))
    else:
        for i in [2, 1, 0]:
            for k in range(len(KINDS)):
                subprocess.run([sys.executable, "-B", __file__, str(i), str(k)], check=True)
