"""Falsification controls for exact outer-body checks."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import clip
import walk
from core import ROOT


def run() -> None:
    ref = ROOT / "cert" / "1-2-313-2-8192.json"
    with TemporaryDirectory(dir=ROOT / "work") as folder:
        path = Path(folder) / ref.name
        for tag in [
            "lower target",
            "lost cell",
            "wrong sign",
            "support removed",
            "witness moved",
            "truncated",
            "radius",
        ]:
            row = json.loads(ref.read_text())
            if tag == "lower target":
                row[2] = 9100
            elif tag == "lost cell":
                row[3][0] = row[3][1]
            elif tag == "wrong sign":
                for p in row[5][0]:
                    p[1:] = [-v for v in p[1:]]
            elif tag == "support removed":
                row[5][0] = []
            elif tag == "witness moved":
                row[4] = [[0] * 4 for v in row[4]]
            elif tag == "truncated":
                row[5].pop()
            elif tag == "radius":
                row[0] = row[1]
            path.write_text(json.dumps(row))
            for verify in (clip.validate, walk.verify):
                try:
                    verify(path)
                except (AssertionError, StopIteration, ZeroDivisionError):
                    continue
                raise RuntimeError(f"{tag} passed {verify.__module__}")
            print(tag, "rejected twice", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    run()
