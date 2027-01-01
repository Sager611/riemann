"""Recheck raw signed integers and compare independent strict-fp replays."""
from fractions import Fraction
from pathlib import Path
import re
import sys
from typing import NamedTuple

BASE = Path(__file__).resolve().parent
ORIGINAL = BASE.parent / "rotratio"
ROW = re.compile(
    r"tile (\d+) depth (\d+) leaves (\d+) early (\d+) "
    r"Z (-?\d+) L (-?\d+) M (-?\d+) bps (-?\d+) sign (-?\d+)"
)


class Row(NamedTuple):
    tile: int
    depth: int
    leaves: int
    early: int
    z: int
    l: int
    m: int
    grid: int
    sign: int


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(message)


def read(path: Path, depth: int, tiles: tuple[int, ...], local: bool = False) -> dict[int, Row]:
    lines = path.read_text().splitlines()
    if local:
        require(lines[-1:] == ["exit 0"], f"{path.name}: incomplete/failed run")
    rows: dict[int, Row] = {}
    for line in lines:
        if not line.startswith("tile "):
            continue
        match = ROW.fullmatch(line)
        if match is None:
            raise SystemExit(f"{path.name}: malformed row")
        r = Row(*map(int, match.groups()))
        require(r.tile not in rows and r.depth == depth, f"{path.name}: duplicate/wrong depth")
        require(r.early == 0 and r.leaves == 2**depth, f"{path.name}: wrong leaf census")
        rows[r.tile] = r
    require(tuple(rows) == tiles, f"{path.name}: wrong tile sequence")
    return rows


def compare(actual: dict[int, Row], expected: dict[int, Row]) -> None:
    for tile, row in actual.items():
        require(row == expected[tile], f"tile {tile} replay mismatch:\nraw {expected[tile]}\nnew {row}")


def main() -> None:
    deep = read(ORIGINAL / "fixed26-tile1.log", 26, (1,))
    other = read(ORIGINAL / "fixed19.log", 19, tuple(range(1, 9)))
    compare(read(BASE / "replay.log", 26, (1,), local=True), deep)
    if "--all" in sys.argv[1:]:
        compare(read(BASE / "replay19.log", 19, tuple(range(2, 9)), local=True), other)
    rows = {**other, **deep}
    for r in rows.values():
        a = r.l + 2 * r.m
        d = r.z + r.l + r.m
        require(0 < d <= 2**101 and min(r.z, r.l, r.m) >= 0, f"tile {r.tile}: invalid bins")
        ratio = Fraction(a, d)
        grid = (10000 * ratio).__floor__() + 1
        sign = 10000 * a - grid * d
        at_target = 10000 * a - 8459 * d
        require((grid, sign) == (r.grid, r.sign) and sign < 0 and at_target < 0,
                f"tile {r.tile}: grid/sign/target mismatch")
        print(f"tile {r.tile} depth {r.depth}: exact ratio={ratio}, strict grid={grid}/10000, "
              f"grid sign={sign}, target sign={at_target}")


if __name__ == "__main__":
    main()
