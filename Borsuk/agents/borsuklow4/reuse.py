"""Audit R2 and derive extensions by exact radial contraction at fixed angles."""

import re
from fractions import Fraction as F

from build import OLD, ROOT, digest
from pilot import BOXES

TARGET = F(4999, 5000)
FILES = {
    "check1.cpp": "6a8bf3a88bfcbb59ec22d50ca0c18d828e0ff3fdab1487104e7539b7dc87beef",
    "check2.rs": "7bafdff48f4277855584ceeaaff3df3c65fde7e3fb1e238721ce1afbeb68107f",
    "work/r2/bin/check1": "ce65aac2feebb28feb89ffe25e457f963eb48c4b757da85f12a616f989325ff4",
    "work/r2/bin/check2": "e44478a8b519030d98f98d157807f0238012d394592f867a67a4a59c8c00a284",
    "work/r2/cert.log": "26e0b4635e198f75ba9051c8bf6fc41ef85db91a5c93aceebe9bc79107f1d281",
    "work/r2/build.sha256": "a6ff7e44aaee1f479d6072ce3365fd42d1b3705c0bc5cb9eb15e40c035cca85d",
}
if not __debug__:
    raise RuntimeError("use assertions")


def parse(i: int, a: str, b: str) -> F:
    def fields(text: str, unit: str) -> list[str]:
        t = text.split()
        assert t[0] == "ACCEPTED" and t[13] == unit and t[-2] == "degree" and abs(int(t[-1])) == 1
        assert [t[j] for j in (2, 3, 5, 6, 8, 9, 11, 12)] == BOXES[i][:8]
        assert re.fullmatch(r"[0-9]\.[0-9]{6}", t[14])
        return t

    t = F(fields(a, "T")[14])
    D = F(fields(b, "D^2")[14])
    tol = F(2, 10**6)
    assert 0 < t < 1 and 0 < D < 3 and abs(t * t - D / 3) < tol
    return min(F("0.9997") ** 2, max((t + tol) ** 2, (D + tol) / 3))


def bounds() -> list[F]:
    for k, v in FILES.items():
        assert digest(OLD / k) == v, k
    lines = (OLD / "work/r2/cert.log").read_text().splitlines()
    assert len(lines) == 4 * len(BOXES)
    result = []
    for i, box in enumerate(BOXES):
        head, packed, a, b = lines[4 * i : 4 * i + 4]
        assert re.fullmatch(rf"{i} sha256 [0-9a-f]{{64}}", head)
        assert re.fullmatch(rf"build {FILES['work/r2/build.sha256']} packed [0-9a-f]{{64}}", packed)
        for chk, txt in ((1, a), (2, b)):
            assert txt.startswith(
                f"check{chk} {FILES['work/r2/bin/check' + str(chk)]} exit 0 ACCEPTED "
            )
        T2 = parse(i, a.split("exit 0 ")[1], b.split("exit 0 ")[1])
        result.append(F(box[1]) * TARGET**2 / T2)
    return result


def line(box: list[str], cap: F) -> str:
    u = cap * 10**10
    return " ".join([box[0], f"0.{int(u):010d}", *box[2:8]])


if __name__ == "__main__":
    top = bounds()
    for lo, hi, beta in [
        (F(".314"), F(".317"), F("24.0949")),
        (F(".31675"), F(".3208"), F("19.4713")),
    ]:
        selected = [i for i, b in enumerate(BOXES) if F(b[0]) <= lo <= F(b[1]) and F(b[2]) < beta]
        print(
            "at",
            lo,
            "total",
            len(selected),
            "short",
            sum(top[i] < hi for i in selected),
            flush=True,
        )
        for i in sorted(selected, key=top.__getitem__)[:5]:
            print(i, BOXES[i][:8], float(top[i]), flush=True)
    (ROOT / "lifted.txt").write_text(
        "".join(line(b, upper) + "\n" for b, upper in zip(BOXES, top, strict=True))
    )
