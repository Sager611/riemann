"""Production geometry. Integer nanounit splits. Final check forgets search tree."""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterator
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from build import BIN, LIMIT, OLD, ROOT, T, digest
from pilot import BOXES, SEEDS
from radial import ck, domain, extents, setup

U = 10**9
Box = tuple[int, ...]
Ledger = tuple[Box, int, int, str, str]
RECORDS = ROOT / "receipts"
UPSTREAM = ROOT / "UPSTREAM.sha256"
MANIFEST = ROOT / "build.sha256"
SLICES = (
    ("A1", 5, 314000000, 315000000),
    ("A2", 5, 315000000, 316000000),
    ("A3", 5, 316000000, 317000000),
    ("B1", 4, 316750000, 317500000),
    ("B2", 4, 317500000, 318250000),
    ("B3", 4, 318250000, 319000000),
)
if not __debug__:
    raise RuntimeError("use assertions")
assert F(T) == F(4999, 5000) and F(LIMIT) == 3 * F(T) ** 2


def fmt(a: int) -> str:
    return f"{a // U}.{a % U:09d}".rstrip("0").rstrip(".")


def show(b: Box) -> list[str]:
    return list(map(fmt, b))


def exact(b: Box) -> tuple[F, ...]:
    return tuple(F(a, U) for a in b)


def integers(row: list[str]) -> Box:
    b = tuple(int(F(t) * U) for t in row)
    assert len(b) == 8 and all(F(t) == F(a, U) for a, t in zip(b, row, strict=True))
    return b


def geometry(b: Box) -> None:
    assert len(b) == 8 and all(type(i) is int for i in b)
    assert b[0] >= 300000000 and b[1] <= 334000000 and b[2] >= 0 and b[3] <= 24200000000
    assert b[4] >= 120 * U and b[5] <= 180 * U and b[6] >= 240 * U and b[7] <= 360 * U
    assert all(0 < b[i + 1] - b[i] <= (6100000000 if i else 10000000) for i in range(0, 8, 2))


def lift(b: Box, raw1: str, raw2: str, old: bool = False) -> Box:
    t = F(raw1.split()[14])
    d = F(raw2.split()[14])
    assert abs(t * t - d / 3) < F(2, 10**6)
    # Round up the two printed values; never weaken direct checker acceptance.
    pad = F(2, 10**6)
    capped = min(F(".9997" if old else T) ** 2, max((t + pad) ** 2, (d + pad) / 3))
    return (b[0], int(b[1] * F(T) ** 2 / capped), *b[2:])


@lru_cache(maxsize=1)
def legacy() -> list[Box]:
    return [
        (v[0], int(r * U), *v[2:])
        for b, r in zip(BOXES, extents(), strict=True)
        if (v := integers(b[:8]))
    ]


def linehash(line: str) -> str:
    return hashlib.sha256(line.encode()).hexdigest()


def serial(row: list) -> str:
    return json.dumps(row, separators=(",", ":"), ensure_ascii=True)


def write(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".part")
    tmp.write_text(text)
    tmp.replace(path)


def manifest(paths: list[Path], base: Path) -> str:
    return "".join(f"{digest(p)}  {p.relative_to(base)}\n" for p in sorted(paths))


def inputs() -> str:
    return manifest(
        [
            OLD / name
            for name in (
                "cover_check.py",
                "boxes.txt",
                "seeds.bin",
                "check1.cpp",
                "check2.rs",
                "PROOF.md",
                "gen/complex.h",
                "gen/box.cpp",
                "gen/mesh.cpp",
            )
        ],
        OLD,
    )


def binaries() -> str:
    return manifest(
        [
            BIN / k
            for k in (
                "check1",
                "check2",
                "gmesh",
                "gbox",
                "pmesh",
                "pbox",
                "smallg",
                "smallp",
                "check1.cpp",
                "check2.rs",
            )
        ],
        BIN,
    )


def validate(b: Box, n: int, i: int, mode: str, seal: str, log: list) -> None:
    geometry(b)
    assert n in (6, 8, 10) and mode in ("g", "p", "x") and 0 <= i < len(BOXES)
    assert len(log) == 9
    build, seed, number, sha, limit, s1, a, s2, c = log
    assert build == seal and seed == hashlib.sha256(SEEDS[2480 * i : 2480 * (i + 1)]).hexdigest()
    assert number > 216 and re.fullmatch("[a-f0-9]{64}", sha)
    assert limit == [T, LIMIT] and s1 == s2 == 0
    for code, unit in ((a, "T"), (c, "D^2")):
        tokens = code.split()
        assert "\n" not in code and tokens[:2] == ["ACCEPTED", "r"] and tokens[13] == unit
        assert [tokens[j] for j in (2, 3, 5, 6, 8, 9, 11, 12)] == show(b)
        assert tokens[-2] == "degree" and tokens[-1] in ("1", "-1")
        assert re.fullmatch("[0-9]\\.[0-9]{6}", tokens[14])
        assert 0 < F(tokens[14]) <= F(T if unit == "T" else LIMIT) + F(1, 10**6)
    assert lift(b, a, c)[1] >= b[1]


def load(path: Path, seal: str) -> Iterator[tuple[Box, int, int, str, Box, str]]:
    prev = "0" * 64
    with path.open() as f:
        for line in f:
            assert line.endswith("\n")
            row = json.loads(line)
            b, n, i, mode, log, link = row
            b = tuple(b)
            assert link == prev
            validate(b, n, i, mode, seal, log)
            prev = linehash(line)
            yield b, n, i, mode, lift(b, log[6], log[8]), log[3]


def blind(sid: int, source: list[Box]) -> str:
    name, k, lo, hi = SLICES[sid]
    setup(k)
    full = domain(F(lo, U), F(hi, U))
    keep = [exact(b) for b in source if b[0] < hi and b[1] > lo]
    assert ck.covered(full, keep), name
    return f"PASS {name} mode={k} r=[{fmt(lo)},{fmt(hi)}] T={T} boxes={len(keep)} inside={ck.leaves} excluded={ck.cut}"


def check(sid: int) -> str:
    assert inputs() == UPSTREAM.read_text()
    seal = digest(MANIFEST)
    source = legacy().copy()
    outputs = []
    for j in range(sid + 1):
        p = RECORDS / (SLICES[j][0] + ".jsonl")
        winners = list(load(p, seal))
        source.extend(row[4] for row in winners)
        # Reuse only from current or earlier slices.
        if j == sid:
            outputs.append(blind(j, source) + f" new={len(winners)} sha256={digest(p)}")
    return outputs[-1]


def full() -> str:
    result = [check(j) for j in range(len(SLICES))]
    return "\n".join(result) + "\n"


if __name__ == "__main__":
    print(full(), end="")
