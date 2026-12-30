"""Adversarial controls: geometry, active pairs and score inequalities."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from all import verify
from cycles import check
from exact import ROOT
from rings import tilted
from small import verify as star


def main() -> None:
    with TemporaryDirectory(dir=ROOT) as folder:
        path = Path(folder) / "bad.json"
        for name in ("radius", "centre", "pair", "height", "assigned", "sign"):
            z = json.loads((ROOT / "all.json").read_text())
            if name == "radius":
                z[0] = 10**12
            if name == "centre":
                z[2][0][0] = 10**12
            if name == "pair":
                z[2][2][8] = 0
            if name == "height":
                z[1][0][2] = 10**10
            if name == "assigned":
                z[3][0], z[3][1] = z[3][1], z[3][0]
            if name == "sign":
                z[3][0:5], z[3][5:10] = z[3][5:10], z[3][0:5]
            path.write_text(json.dumps(z))
            for fun in (verify, check):
                try:
                    fun(path)
                except (AssertionError, ZeroDivisionError):
                    continue
                raise RuntimeError(f"{fun.__module__} accepted {name}")
            print(name, "rejected twice")
        z = json.loads((ROOT / "all.json").read_text())
        z[4][1][4] = 10**12
        path.write_text(json.dumps(z))
        try:
            verify(path)
        except AssertionError:
            pass
        else:
            raise RuntimeError("accepted invalid intercept")
        z = json.loads((ROOT / "seven.json").read_text())
        z[3][1] = z[3][0]
        try:
            star(z)
        except AssertionError:
            pass
        else:
            raise RuntimeError("accepted repeated leaf")
        z = json.loads((ROOT / "eighteen.json").read_text())
        z[3][3][4] = 10**12
        path.write_text(json.dumps(z))
        try:
            tilted(path)
        except AssertionError:
            pass
        else:
            raise RuntimeError("accepted bad tilt")
        print("bad intercept, repeated leaf and bad tilt rejected")


if __name__ == "__main__":
    main()
