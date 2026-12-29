"""One integer grid step is 1e-7 per squared edge."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def test(prog: str, name: str, width: int) -> bool:
    p = subprocess.run(
        [ROOT / prog, ROOT / (name + ".mesh"), "regular", str(width)],
        capture_output=True,
        timeout=60,
    )
    if p.returncode not in (0, 1, 101):
        raise RuntimeError((prog, p.returncode, p.stderr[:200]))
    return p.returncode == 0 and b"PASS" in p.stdout


def solve(name: str) -> int:
    lo, hi = -1, 100000
    if not test("check", name, 0):
        print(name, "centre rejected")
        return -1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if test("check", name, m):
            lo = m
        else:
            hi = m
    assert test("verify", name, lo)
    assert not test("verify", name, hi)
    print(name, lo, "pass;", hi, "rejected", flush=True)
    return lo


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    for s in sys.argv[1:] or ["regular"]:
        solve(s)
