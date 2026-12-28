#!/usr/bin/env python3
"""Authenticate the full replay: build, raw certificate and both checker results."""

from __future__ import annotations

import fcntl
import hashlib
import re
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

from pack import archive

HERE = Path(__file__).resolve().parent
WORK = HERE / "work" / "r2"
BIN = WORK / "bin"
CACHE = WORK / "cache"
COUNT = 1233
CHECKERS = ("check1", "check2")
FIELDS = (2, 3, 5, 6, 8, 9, 11, 12)
SOURCES = ("check1.cpp", "check2.rs", "boxes.txt", "seeds.bin")
KEEP = 20
STRIDE = 25
INPUTS = tuple((HERE / "boxes.txt").read_text().splitlines()[1:])


def require(*, ok: bool) -> None:
    """Reject partial or inconsistent evidence, even under python -O."""
    if not ok:
        msg = "Invalid or incomplete replay"
        raise ValueError(msg)


def digest(path: Path) -> str:
    """Hash bytes without holding a whole box in RAM."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def manifest() -> str:
    """Pin checker binaries, checker sources and inputs, not replay tooling."""
    paths = [BIN / name for name in CHECKERS] + [HERE / name for name in SOURCES]
    return "".join(f"{digest(path)}  {path.relative_to(HERE)}\n" for path in paths)


def pinned() -> str:
    """Validate the pinned build before reading a checkpoint."""
    raw = (WORK / "build.sha256").read_text()
    require(ok=raw == manifest() and len(INPUTS) == COUNT)
    return hashlib.sha256(raw.encode()).hexdigest()


def check_output(i: int, output: str) -> None:
    """Match the printed decimal endpoints to the requested box."""
    fields = output.split()
    require(
        ok=fields[0] == "ACCEPTED"
        and [fields[j] for j in FIELDS] == INPUTS[i].split()[:8]
        and output.count("\n") == 0
        and fields[-2] == "degree"
        and abs(int(fields[-1])) == 1,
    )


def verified(i: int, record: str, tag: str, raw: Path | None) -> None:
    """Bind the uncompressed binary, archive, successful exits and checker hashes."""
    head, archive_line, a, b = record.splitlines()
    require(ok=re.fullmatch(rf"{i} sha256 [0-9a-f]{{64}}", head) is not None)
    require(
        ok=re.fullmatch(rf"build {tag} packed [0-9a-f]{{64}}", archive_line)
        is not None,
    )
    if raw is not None:
        require(ok=head == f"{i} sha256 {digest(raw)}")
        require(ok=archive_line == f"build {tag} packed {digest(CACHE / f'{i}.b4z')}")
    for checker, line in zip(CHECKERS, (a, b), strict=True):
        prefix = f"{checker} {digest(BIN / checker)} exit 0 "
        require(ok=line.startswith(prefix))
        check_output(i, line[len(prefix) :])


def retained(folder: Path) -> set[int]:
    """Keep every 25th index plus the lowest 20 common-unit margins."""
    scores: dict[int, Decimal] = {}
    for path in folder.glob("*.ok"):
        i = int(path.stem)
        _, _, a, b = path.read_text().splitlines()
        cpp, rust = (Decimal(line.split(" margin ")[1].split()[0]) for line in (a, b))
        scores[i] = min(cpp, rust / (1 << 24))
    ranked = sorted(scores, key=lambda i: (scores[i], i))
    return set(ranked[:KEEP]) | {i for i in scores if i % STRIDE == 0}


def prune(folder: Path) -> None:
    """Only accepted boxes outside the monotone retention set may be deleted."""
    with (WORK / "cache.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        keep = retained(folder)
        for file in CACHE.glob("*.b4z"):
            i = int(file.stem)
            receipt = folder / f"{i}.ok"
            if i not in keep and receipt.exists():
                verified(i, receipt.read_text(), folder.name, None)
                file.unlink()


def collect() -> str:
    """Require all 1233 receipts and rehash every retained certificate."""
    tag = pinned()
    checkpoint = WORK / "ok" / tag
    require(ok=len(list(checkpoint.glob("*.ok"))) == COUNT)
    keep = retained(checkpoint)
    rows = []
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        raw = Path(folder) / "readback.bin"
        for i in range(COUNT):
            record = (checkpoint / f"{i}.ok").read_text()
            if i in keep:
                archive(raw, CACHE / f"{i}.b4z", inverse=True)
            verified(i, record, tag, raw if i in keep else None)
            rows.append(record)
            if i % 50 == 0:
                sys.stderr.write(f"authenticated {i + 1}\n")
    require(ok=pinned() == tag)
    return "".join(rows)


if __name__ == "__main__":
    sys.stdout.write(collect())
