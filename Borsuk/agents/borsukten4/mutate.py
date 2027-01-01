"""Independently exercise the certificate reader with invalid data."""

import subprocess
from pathlib import Path


def main() -> None:
    data = Path("work/blend.bin").read_bytes()
    i = data.index(2) + 1
    for bad in (
        b"",
        data[:-1],
        data + b"x",
        b"\x00",
        b"\x03" * 30,
        data[:i] + bytes([5]) + data[i + 1 :],
        data[: i + 1] + bytes([255]) * 4 + data[i + 5 :],
        data[: i + 1] + bytes(16) + data[i + 17 :],
        data[: i + 33] + data[i : i + 33] + data[i + 66 :],
        Path("work/pure.bin").read_bytes(),
    ):
        p = subprocess.run(["work/verify", "blend"], input=bad, capture_output=True, check=False)
        if p.returncode != 1:
            raise RuntimeError("mutation was not rejected cleanly")
    print("10 negative controls rejected")


if __name__ == "__main__":
    main()
