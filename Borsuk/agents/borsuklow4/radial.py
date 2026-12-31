"""Rational recheck of the separate fixed-angle transfer from the repaired R2 receipts."""

import gzip
import hashlib
import sys
from fractions import Fraction as F

from build import OLD, ROOT, digest
from reuse import BOXES, FILES, TARGET, bounds, parse

sys.path.insert(0, str(OLD))
import cover_check as ck

COVER = "80444125f34fa69d4de7b26c0676cdb3f0022b7efc7be06d8f8725c2e54e0e2c"
RAD = ROOT / "radial"
RANGES = ((5, "0.314", "0.31408"), (4, "0.31675", "0.3168247"))
if not __debug__:
    raise RuntimeError("use assertions")
assert digest(OLD / "cover_check.py") == COVER
sys.setrecursionlimit(10000)


def extents() -> list[F]:
    body = gzip.decompress((RAD / "r2.txt.gz").read_bytes())
    assert hashlib.sha256(body).hexdigest() == FILES["work/r2/cert.log"]
    rows = body.decode().splitlines()
    assert len(rows) == 4 * len(BOXES)
    result = []
    for i, box in enumerate(BOXES):
        a, b = rows[4 * i + 2 : 4 * i + 4]
        for j, t in enumerate((a, b), 1):
            assert t.startswith(f"check{j} {FILES['work/r2/bin/check' + str(j)]} exit 0 ACCEPTED ")
        q = parse(i, a.split("exit 0 ")[1], b.split("exit 0 ")[1])
        result.append(F(box[1]) * TARGET**2 / q)
    return result


def setup(mode: int) -> None:
    ck.MODE = mode
    ck.W = (F(1, 100), F(20), F(20), F(20))
    ck.leaves = ck.cut = 0


def domain(lo: F, hi: F) -> tuple[F, ...]:
    return lo, hi, F(0), F(25), F(120), F(180), F(240), F(360)


def check(create: bool = False) -> None:
    if create:
        RAD.mkdir(exist_ok=True)
        assert (OLD / "work/r2/VERDICT").read_text().startswith("PASS 1233/1233")
        seeds = bounds()
        (RAD / "r2.txt.gz").write_bytes(
            gzip.compress((OLD / "work/r2/cert.log").read_bytes(), mtime=0)
        )
        assert extents() == seeds
    u = extents()
    output = []
    for mode, a, b in RANGES:
        lo, hi = F(a), F(b)
        eligible = [i for i, box in enumerate(BOXES) if F(box[0]) <= lo <= F(box[1]) and u[i] >= hi]
        accepted = [(lo, hi, *map(F, BOXES[i][2:8])) for i in eligible]
        setup(mode)
        assert ck.covered(domain(lo, hi), accepted)
        output.append(
            f"PASS mode={mode} r=[{a},{b}] T=0.9998 boxes={len(accepted)} inside={ck.leaves} excluded={ck.cut}"
        )
    text = "\n".join(output) + "\n"
    path = RAD / "VERDICT"
    if create:
        path.write_text(text)
    assert path.read_text() == text
    print(text, end="")


if __name__ == "__main__":
    check("--create" in sys.argv)
