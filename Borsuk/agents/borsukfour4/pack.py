#!/usr/bin/env python3
"""Lossless differencing of the 16 corner arrays before single-threaded zstd."""

from __future__ import annotations

import struct
import subprocess
from shutil import which
from typing import TYPE_CHECKING, BinaryIO

import numpy as np

if TYPE_CHECKING:
    from pathlib import Path

    from numpy.typing import NDArray
_MAX = 200000

_HEADER = 216
_BLOCK = 16
_WORD = 4


def _prefix(data: bytes) -> int:
    magic, corners, cuts, cells, layers, types = struct.unpack_from("<6i", data)
    if (magic, layers, types) != (0x42345431, 16, 3) or not all(
        0 <= n <= _MAX for n in (corners, cuts, cells)
    ):
        msg = "Invalid certificate header"
        raise ValueError(msg)
    return int(_HEADER + 2 * corners + 17 * cuts + 20 * cells)


def _predict(v: NDArray[np.int32], *, inverse: bool) -> None:
    # First layer untouched. Derive which component to predict from it.
    normals = v.reshape(16, -1, 4)
    reference = normals[0]
    index = np.arange(len(reference))
    col = np.argmax(np.abs(reference.astype(np.int64)), axis=1)
    sign = np.sign(reference[index, col])
    for layer in normals[1:]:
        saved = layer[index, col].copy()
        layer[index, col] = 0
        total = 16777213**2 - np.sum(layer.astype(np.int64) ** 2, axis=1)
        total = np.maximum(total, 0)
        guess = np.sqrt(total.astype(np.float64)).astype(np.int64)
        # Exact root after integer correction.
        guess -= guess * guess > total
        guess += (guess + 1) ** 2 <= total
        if np.any(guess * guess > total) or np.any((guess + 1) ** 2 <= total):
            raise ArithmeticError
        layer[index, col] = saved + (
            (guess * sign - reference[index, col]) * (1 if inverse else -1)
        ).astype(np.int32)


def _difference(a: NDArray[np.uint32], *, inverse: bool) -> None:
    for bit in (1, 2, 4, 8):
        for i in range(_BLOCK):
            if i & bit:
                if inverse:
                    a[i] += a[i - bit]
                else:
                    a[i] -= a[i - bit]


def _transform(source: Path, dest: BinaryIO, *, inverse: bool) -> None:
    with source.open("rb") as stream:
        header = stream.read(_HEADER)
        n = _prefix(header)
        stream.seek(0)
        dest.write(stream.read(n))
        size = source.stat().st_size - n
        if size <= 0 or size % (_BLOCK * _WORD):
            msg = "Invalid payload size"
            raise ValueError(msg)
        _, corners, cuts = struct.unpack_from("<3i", header)
        first = (corners + cuts) * _BLOCK * 16
        for normal, length in enumerate((first, size - first)):
            if length <= 0:
                msg = "Empty payload"
                raise ValueError(msg)
            if inverse:
                b = np.fromfile(stream, np.uint8, count=length).reshape(_WORD, -1)
                a = (
                    b.reshape(4, 4, -1)
                    .transpose(2, 1, 0)
                    .copy()
                    .view("<u4")
                    .reshape(_BLOCK, -1)
                )
                a[:] = (a >> 1) ^ (np.uint32(0) - (a & 1))
            else:
                a = np.fromfile(stream, "<u4", count=length // _WORD).reshape(
                    _BLOCK,
                    -1,
                )
                if normal:
                    _predict(a.view(np.int32), inverse=False)
            _difference(a, inverse=inverse)
            if inverse:
                if normal:
                    _predict(a.view(np.int32), inverse=True)
                a.tofile(dest)
            else:
                a[:] = (a << 1) ^ (np.uint32(0) - (a >> 31))
                a.reshape(-1, 4, 1).view(np.uint8).transpose(2, 1, 0).tofile(dest)


def _zstd() -> str:
    path = which("zstd")
    if not path:
        raise FileNotFoundError
    return path


def archive(raw: Path, packed: Path, *, inverse: bool = False) -> None:
    """Atomically pack a certificate, or recover the original bytes."""
    temp = raw.with_suffix(".delta")
    out = raw if inverse else packed
    partial = out.with_suffix(".partial")
    try:
        if inverse:
            subprocess.run(  # noqa: S603 - fixed executable, private cache paths
                [
                    _zstd(),
                    "-qdf",
                    str(packed),
                    "-o",
                    str(temp),
                ],
                check=True,
            )
            with partial.open("wb") as stream:
                _transform(temp, stream, inverse=True)
        else:
            with temp.open("wb") as stream:
                _transform(raw, stream, inverse=False)
            subprocess.run(  # noqa: S603 - fixed executable, private cache paths
                [
                    _zstd(),
                    "-qf",
                    "--single-thread",
                    "-7",
                    str(temp),
                    "-o",
                    str(partial),
                ],
                check=True,
            )
        partial.replace(out)
    finally:
        temp.unlink(missing_ok=True)
        partial.unlink(missing_ok=True)
