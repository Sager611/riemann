"""Compare fixed-depth replays to the supplied reference logs (Python 3.9+)."""
from fractions import Fraction
from pathlib import Path
import re
import sys

KEYS = {(tile, 19) for tile in range(1, 17)}
FIXED = re.compile(r"fixed (\d+) (\d+) (\d+) (-?\d+) / 2\^94 ([a-f0-9]{16}) approx \S+ sec \S+")
TABLE = re.compile(r"([a-f0-9]{64})  tiles\.txt")


def records(log: Path, params: str, keys: set[tuple[int, int]]) -> tuple[str, dict[tuple[int, int], tuple[int, str]]]:
    lines = log.read_text().splitlines()
    if [line for line in lines if line.startswith("params ")] != [params]:
        raise ValueError(f"{log}: unexpected parameters")
    tables = [line for line in lines if TABLE.fullmatch(line)]
    if len(tables) != 1:
        raise ValueError(f"{log}: expected one table digest")
    rows: dict[tuple[int, int], tuple[int, str]] = {}
    for line in lines:
        if not line.startswith("fixed "):
            continue
        match = FIXED.fullmatch(line)
        if match is None:
            raise ValueError(f"{log}: malformed fixed record")
        a, b, c, n, fingerprint = match.groups()
        key = (int(a), int(b))
        if key not in keys or key in rows or int(c) != 1 << key[1]:
            raise ValueError(f"{log}: bad fixed record {key}")
        rows[key] = (int(n), fingerprint)
    if rows.keys() != keys:
        raise ValueError(f"{log}: missing fixed records {keys - rows.keys()}")
    return tables[0].split()[0], rows


def main() -> None:
    mode, original, replay = sys.argv[1:]
    if mode not in ("weak", "sharp"):
        raise ValueError("use weak or sharp")
    weak = mode == "weak"
    keys = KEYS | ({(9, 21)} if weak else set())
    params = f"params 1/100000 {'17/250' if weak else '78/625'}"
    digest, rows = records(Path(replay), params, keys)
    if (digest, rows) != records(Path(original), params, keys):
        raise ValueError("reference mismatch (digest, numerator or leaf fingerprint)")
    cover = {key for key in keys if key[0] != 1 and (not weak or key != (9, 19))}
    worst = max(sorted(cover), key=lambda key: rows[key][0])
    numerator = rows[worst][0]
    if numerator >= 0:
        raise ValueError("cover is not strictly negative")
    leaves = sum(1 << depth for _, depth in cover)
    bound = Fraction(9 * numerator, 20 * (1 << 94))
    print(f"{mode}: SHA-256 {digest}; {len(rows)} exact fingerprint/numerator matches")
    print(f"{len(cover)} tiles, {leaves} selected leaves, worst {worst}: {bound}")


if __name__ == "__main__":
    main()
