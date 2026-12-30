"""One row per contact geometry, worst observed free labels and exact lower stencil."""

import json

from core import KINDS, ROOT, radius
from sample import hardest, known
from subset import SUB


def main() -> None:
    cases = hardest()
    out = [
        "| r | sites | shape | cases | lower | attained upper | seed/mode/n |",
        "|---:|---:|---|---:|---:|---:|---|",
    ]
    for i, j in sorted(cases):
        s = cases[i, j]
        t = json.loads((SUB / (s.name + ".json")).read_text())[1]
        num = len([f for f in known() if f.name.startswith(f"{i}-{j}-")])
        out.append(
            f"| {float(radius(i, j)):.6f} | {4 if j < 6 else 5} | {KINDS[j]} | {num} | >{t / 1000:.3f} | {s.high:.7f} | {s.seed}/{s.mode}/{s.n} |"
        )
    (ROOT / "TABLE.md").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
