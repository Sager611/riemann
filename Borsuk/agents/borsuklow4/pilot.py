"""Local mesh pilots and evidence. No optimization output trusted without both checkers."""

from __future__ import annotations

import json
import math
import os
import resource
import shutil
import struct
import subprocess as sp
import sys
import tempfile
from pathlib import Path
from typing import NamedTuple

from build import BIN, LIMIT, OLD, ROOT, WORK, T, digest

REC = ROOT / "pilots"
TARGET = float(T)
NT = 155
ODD = [
    (d - a - b - c) % 2
    for d in (6, 5)
    for a in range(d, -1, -1)
    for b in range(d - a, -1, -1)
    for c in range(d - a - b, -1, -1)
] + [0, 0, 0, 0, 1] * 3
BOXES = [
    s.split() for s in (OLD / "boxes.txt").read_text().splitlines() if s and not s.startswith("#")
]
SEEDS = (OLD / "seeds.bin").read_bytes()
if not __debug__:
    raise RuntimeError("use assertions")
assert len(BOXES) == 1233 and len(SEEDS) == 1233 * 2480 and len(ODD) == 155
assert (
    digest(OLD / "boxes.txt") == "36d6c85e7f0fb4d2729824259f2cf8b1abfecf22657bf20845a64fb64e259887"
)
assert (
    digest(OLD / "seeds.bin") == "2f042a99f1480c91791e84e927151386dd92fddd2b5fdf05f1fcdc443533a8d0"
)


class Run(NamedTuple):
    status: int
    line: str
    cpu: float


def cpu() -> float:
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_stime + usage.ru_utime


def command(name: str, args: list[str], env: dict[str, str] | None = None) -> Run:
    if shutil.disk_usage(ROOT).free < 13 * 2**30:
        raise RuntimeError("disk <13 GiB")
    start = cpu()
    if os.environ.get("POLISH") and name in ("gmesh", "gbox"):
        name = "p" + name[1:]
    if name in ("gbox", "pbox") and os.environ.get("SMALL"):
        name = "small" + name[0]
    p = sp.run([str(BIN / name), *args], capture_output=True, text=True, env=env, timeout=420)
    return Run(p.returncode, (p.stdout + p.stderr).strip(), round(cpu() - start, 5))


def mid(box: list[str]) -> tuple[float, float, float, float]:
    return tuple(0.5 * (float(box[i]) + float(box[i + 1])) for i in range(0, 8, 2))


def nearby(box: list[str]) -> list[int]:
    r, b, p, q = mid(box)

    def score(i: int) -> float:
        x, h, u, v = mid(BOXES[i])
        return (max(0.0, r - x) * 450) ** 2 + (b - h) ** 2 + (p - u) ** 2 + (q - v) ** 2

    return sorted(range(len(BOXES)), key=score)


def mesh_args(box: list[str], n: int, i: int, folder: Path) -> list[str]:
    r, b, p, q = mid(box)
    br = math.radians(b)
    v = [
        c
        for a in (0.0, math.radians(p), math.radians(q))
        for c in (math.cos(br) * math.cos(a), math.cos(br) * math.sin(a), -math.sin(br))
    ] + [0.0, 0.0, 1.0]
    seed = struct.unpack_from("<620f", SEEDS, i * 2480)
    coeff = list(seed) + [-z if s else z for z, s in zip(seed[-NT:], ODD, strict=True)]
    src = folder / "mesh.c"
    src.write_text(f"{3 * r:.9f} 6 {NT}\n" + "\n".join(f"{a:.9g}" for a in coeff) + "\n")
    return [f"{3 * r:.12g}", str(n), str(src), str(folder / "mesh.cx"), *[f"{a:.12f}" for a in v]]


def mesh(box: list[str], n: int, i: int, folder: Path) -> Run:
    return command("gmesh", mesh_args(box, n, i, folder))


def decimal(v: float) -> str:
    return f"{v:.8f}".rstrip("0").rstrip(".")


def canonical(box: list[str]) -> list[str]:
    return [decimal(float(x)) for x in box]


def passing(box: list[str], output: Run) -> bool:
    f = output.line.split()
    return (
        output.status == 0
        and len(f) > 14
        and f[0] == "ACCEPTED"
        and [f[j] for j in (2, 3, 5, 6, 8, 9, 11, 12)] == box
        and f[-2] == "degree"
        and abs(int(f[-1])) == 1
        and "\n" not in output.line
    )


def case(box: list[str], n: int, idx: int, folder: Path) -> list:
    box = canonical(box)
    cx = folder / "mesh.cx"
    raw = folder / "proof.bin"
    for f in (cx, raw):
        f.unlink(missing_ok=True)
    m = mesh(box, n, idx, folder)
    if m.status or not cx.exists():
        return [box, n, idx, m]
    b = command("gbox", [*box, T, str(cx), str(raw)])
    base = [box, n, idx, m, b]
    if b.status or not raw.exists():
        return base
    pair = [command(name, [str(raw), limit]) for name, limit in [("check1", T), ("check2", LIMIT)]]
    result = base + pair + [digest(raw), raw.stat().st_size]
    if all(passing(box, out) for out in pair):
        raw.unlink()
    return result


def pilot(key: str, box: list[str], n: int, idx: int) -> None:
    REC.mkdir(exist_ok=True)
    name = REC / f"{'fine-' if os.environ.get('POLISH') else ''}{key}-n{n}-s{idx}.json"
    if name.exists():
        return
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        result = case(box, n, idx, Path(tmp))
        name.write_text(json.dumps(result, separators=(",", ":")) + "\n")
        print(
            key,
            n,
            idx,
            *[v.line[:120] for v in result[3:7]],
            sum(v.cpu for v in result[3:7]),
            flush=True,
        )


def shape(key: str) -> list[str]:
    family, radius = key.split("-")
    r = int(radius) / 100000
    beta = {
        "B": 19.4713,
        "A": 24.0949,
        "I": 19.4713,
        "J": 20.5706,
        "C": 16,
        "D": 12,
        "E": 6,
        "F": 0.01,
        "L": 23.5,
        "P": 17.5,
        "Q": 18.4,
        "U": 19.0,
        "V": 16,
        "W": 15,
        "Y": 21.5,
        "Z": 22.5,
        "S": 16,
        "T": 19.4713,
        "H": 20.57,
        "O": 24.0949,
        "M": 21.5,
        "N": 22.5,
        "K": 23.5,
        "R": 24.0949,
    }[family]
    if family in "IJPQUVWYZ":
        z = math.sin(math.radians(beta)) ** 2
        a = math.degrees(math.acos((1 - 1 / (2 * r) - z) / (1 - z)))
        p, q = a, 2 * a
    elif family == "L":
        p, q = 127.0, 254.0
    elif family in "MNKR":
        p = {"M": 140.0, "N": 134.0, "K": 128.0, "R": 120.0}[family]
        q = 2 * p
    elif family == "H":
        return list(map(decimal, [r - 0.00065, r, 20.07, 20.57, 141.0, 142.0, 282.0, 284.0]))
    elif family == "T":
        return list(map(decimal, [r - 0.00004, r, beta - 0.02, beta, 120.0, 120.03, 240.0, 240.03]))
    elif family == "S":
        return list(map(decimal, [r - 0.00008, r, 15.95, 16.0, 133.33, 133.39, 266.66, 266.78]))
    elif family == "O":
        return list(map(decimal, [r - 0.001, r, 23.0949, 24.0949, 120.0, 122.0, 240.0, 242.0]))
    else:
        p, q = 120.0, 240.0
    return list(
        map(
            decimal,
            [
                r - 0.00016,
                r,
                beta - 0.15 if beta > 0.15 else 0,
                beta,
                p - 0.12 if p > 120 else p,
                p + 0.12,
                q - 0.12 if q > 240 else q,
                q + 0.12,
            ],
        )
    )


def go(arg: str) -> None:
    key, n, i = arg.split(":")
    box = shape(key)
    idx = nearby(box)[int(i[1:])] if i.startswith("a") else int(i)
    pilot(key, box, int(n), idx)


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        if raw == "fine":
            os.environ["POLISH"] = "yes"
        elif raw == "p2":
            os.environ.update(POLISH="yes", CI="220", K1="60", KI="125", ROUNDS="3")
        elif raw == "small":
            os.environ["SMALL"] = "yes"
        else:
            go(raw)
