"""One larger point-set probe to check the sampling gap and colour correlations."""

import json
import subprocess

from anchor import ROOT, points, verify_lens
from report import stats, verify


def run(r: str, kind: str) -> None:
    x = points(r, kind, 16000)
    verify_lens(r, kind, x)
    raw = "\n".join(" ".join(map(str, row)) for row in x)
    ans = subprocess.run(
        [ROOT / "paint"],
        input="16000 141 1.0\n" + raw + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    _, t, c = ans.stdout.splitlines()[-1].split()
    verify(x, c, int(t))
    print(kind, t, stats(x, r, kind, c), flush=True)
    (ROOT / f"dense-{kind}.json").write_text(json.dumps([r, kind, int(t), c]) + "\n")


if __name__ == "__main__":
    for name in ["regular", "one"]:
        run(".357", name)
