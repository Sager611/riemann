"""Recheck the pilot, obstruction and negative controls."""

import subprocess
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

import barrier
import rigid
from obstruct import colour

ROOT = Path(__file__).resolve().parent


def mesh(path: Path, width: int, accept: bool) -> None:
    for binary in ["check", "verify"]:
        p = subprocess.run(
            [ROOT / binary, path, "regular", str(width)], capture_output=True, timeout=60
        )
        assert p.returncode in (0, 1, 101), p.returncode
        assert (p.returncode == 0) == accept and (b"PASS" in p.stdout) == accept, (
            p.stdout,
            p.stderr,
        )


def witness(k: int, s: Q, folder: Path) -> None:
    doc = (ROOT / f"polygon{k}.txt").read_text()
    pts = [tuple(map(int, v.split())) for v in doc.splitlines()]
    rigid.verify(k, s, pts)
    barrier.verify(k, s)
    d = 16 * (Q(3, 8) - s)
    adj = rigid.fixed([(x, 0, t) for x, t in pts], 10**9, d / (1 - d / 2))
    valid, calls = colour(adj)
    assert not valid
    print("full graph rejects five colours; search nodes", calls)
    for name in ("cap", "repeat", "height"):
        bad = pts.copy()
        bad[0] = {"cap": (0, -500000001), "repeat": bad[k], "height": (0, 1000000000)}[name]
        file = folder / "polygon.txt"
        file.write_text("".join(f"{x} {t}\n" for x, t in bad))
        for test in (lambda bad=bad: rigid.verify(k, s, bad), lambda file=file: barrier.verify(k, s, file)):
            try:
                test()
            except AssertionError:
                continue
            raise RuntimeError(f"missed {name}")
        print(k, name, "rejected twice")


def main() -> None:
    original = ROOT / "regular.mesh"
    mesh(original, 2985, True)
    mesh(original, 2986, False)
    print("regular box accepted twice; next grid width rejected twice", flush=True)
    data = original.read_text().splitlines()
    base, n, t, count = map(int, data[0].split())
    assert len(data) == 1 + base + n + t + count
    with TemporaryDirectory(dir=ROOT) as folder:
        path = Path(folder) / "mutant.mesh"
        for name, row, bad in [
            ("reference", 1, "0 0 0 0 0"),
            ("bad site", 2, "0 0 0 0 5"),
            ("carrier", base + 1, "0 0 0 0"),
            ("overflow", base + 2, "9999999999999999999999999 0 0 0"),
            ("face", base + n + 1, "1 1 1 1 0"),
            ("truncated", -1, ""),
        ]:
            lines = data.copy()
            lines[row] = bad
            path.write_text("\n".join(lines) + "\n")
            mesh(path, 2985, False)
            print(name, "rejected twice", flush=True)
        for k, r in [(5, Q(".357")), (24, Q(".359028"))]:
            witness(k, r, Path(folder))
    barrier.transfer()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    main()
