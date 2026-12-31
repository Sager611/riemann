"""Compile repaired upstream checkers with only the new threshold guards."""

import hashlib
import subprocess as sp
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukfour4"
WORK = ROOT / "work"
BIN = WORK / "bin"
T = "0.9998"
LIMIT = "2.99880012"
PATCH = {
    "check1.cpp": (
        "6a8bf3a88bfcbb59ec22d50ca0c18d828e0ff3fdab1487104e7539b7dc87beef",
        "target>999700000",
        "target>999800000",
    ),
    "check2.rs": (
        "7bafdff48f4277855584ceeaaff3df3c65fde7e3fb1e238721ce1afbeb68107f",
        "lim > 2998200270",
        "lim > 2998800120",
    ),
}


def digest(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build() -> None:
    assert Decimal(LIMIT) == 3 * Decimal(T) ** 2
    BIN.mkdir(parents=True, exist_ok=True)
    for name, (expected, a, b) in PATCH.items():
        src = OLD / name
        text = src.read_text()
        assert digest(src) == expected and text.count(a) == 1
        before, after = (
            ("hd[3]>200000", "hd[3]>300000")
            if name.endswith(".cpp")
            else ("1..=200000).contains(&nt)", "1..=300000).contains(&nt)")
        )
        assert text.count(before) == 1
        (BIN / name).write_text(text.replace(a, b).replace(before, after))
    cmds = [
        [
            "clang++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-Wall",
            "-Wextra",
            "-Wuninitialized",
            "-Werror",
            "check1.cpp",
            "-o",
            "check1",
        ],
        ["rustc", "-O", "-C", "overflow-checks=yes", "check2.rs", "-o", "check2"],
        *[
            [
                "clang++",
                "-O3",
                "-march=native",
                "-ffast-math",
                "-std=c++17",
                "-w",
                str(OLD / "gen" / (name + ".cpp")),
                "-o",
                "g" + name,
            ]
            for name in ("mesh", "box")
        ],
    ]
    for cmd in cmds:
        sp.run(cmd, check=True, cwd=BIN)
        print(digest(BIN / cmd[-1]), cmd[-1], flush=True)


if __name__ == "__main__":
    build()
