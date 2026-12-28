#!/usr/bin/env python3
"""Fresh build; cache-first, resumable independent certificate checks."""

from __future__ import annotations

import fcntl
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

import boxlib
from collect import (
    BIN,
    CACHE,
    CHECKERS,
    COUNT,
    HERE,
    INPUTS,
    WORK,
    check_output,
    digest,
    manifest,
    pinned,
    prune,
    require,
    verified,
)
from pack import archive


def build() -> None:
    """Force all four programs to be recompiled before pinning this replay."""
    BIN.mkdir(parents=True, exist_ok=True)
    (WORK / "build.sha256").unlink(missing_ok=True)
    for name in (*CHECKERS, "gmesh", "gbox"):
        (BIN / name).unlink(missing_ok=True)
    boxlib.build()
    (WORK / "build.sha256").write_text(manifest())
    sys.stdout.write(pinned() + "\n")


def _materialize(i: int, raw: Path, packed: Path, seed: bytes) -> None:
    if packed.is_file():
        archive(raw, packed, inverse=True)
        return
    require(ok=shutil.disk_usage(WORK).free > 12 * 2**30)
    fields = INPUTS[i].split()
    n = 4 * boxlib.NT
    values = struct.unpack_from(f"<{n}f", seed, i * n * 4)
    source = boxlib.run(
        fields[:8],
        int(fields[8]),
        values,
        f"r2_{i}",
        keep=True,
        generate_only=True,
    )
    if not isinstance(source, str):
        raise TypeError(i)
    Path(source).replace(raw)
    expected = digest(raw)
    archive(raw, packed)
    archive(raw, packed, inverse=True)
    require(ok=digest(raw) == expected)


def _box(i: int, tag: str, seed: bytes, folder: Path) -> None:
    packed = CACHE / f"{i}.b4z"
    receipt = folder / f"{i}.ok"
    if receipt.exists():
        verified(i, receipt.read_text(), tag, None)
        sys.stdout.write(f"{i} verified checkpoint\n")
        return
    require(ok=shutil.disk_usage(WORK).free > 12 * 2**30)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        tempfile.tempdir = tmp
        raw = Path(tmp) / "certificate.bin"
        cached = packed.exists()
        _materialize(i, raw, packed, seed)
        expected = digest(raw)
        output = [f"{i} sha256 {expected}", f"build {tag} packed {digest(packed)}"]
        for checker, target in zip(CHECKERS, (boxlib.T, boxlib.LIM), strict=True):
            binary = BIN / checker
            before = digest(binary)
            run = subprocess.run(  # noqa: S603 - pinned executable and fixed arguments
                [binary, raw, target],
                check=True,
                capture_output=True,
                text=True,
            )
            require(
                ok=run.returncode == 0
                and before == digest(binary)
                and digest(raw) == expected,
            )
            row = run.stdout.strip()
            check_output(i, row)
            output.append(f"{checker} {before} exit {run.returncode} {row}")
        record = "\n".join(output) + "\n"
        verified(i, record, tag, raw)
        tmpfile = receipt.with_suffix(".tmp")
        tmpfile.write_text(record)
        with (WORK / "cache.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            tmpfile.replace(receipt)
        prune(folder)
        method = "cached" if cached else "generated"
        sys.stdout.write(f"{i} {method} {expected} accepted\n")


def main(args: list[str]) -> None:
    """Check all boxes in one residue class, or a single numbered box."""
    boxlib.BIN = str(BIN)
    if args == ["build"]:
        build()
        return
    tag = pinned()
    folder = WORK / "ok" / tag
    folder.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    prune(folder)
    sys.stdout.write(f"build {tag} nice {os.getpriority(os.PRIO_PROCESS, 0)}\n")
    if args[0] == "all":
        k, n = map(int, args[1:]) if len(args) > 1 else (0, 1)
        require(ok=0 <= k < n)
        ids = range(k, COUNT, n)
    else:
        j = int(args[0])
        require(ok=0 <= j < COUNT)
        ids = range(j, j + 1)
    seed = (HERE / "seeds.bin").read_bytes()
    for i in ids:
        _box(i, tag, seed, folder)
    require(ok=pinned() == tag)


if __name__ == "__main__":
    main(sys.argv[1:])
