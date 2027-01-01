"""One ordered set of axes, projected midpoints, and certified count targets."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from typing import Final, TypedDict

HERE = Path(__file__).resolve().parent
RAW_SHA256: Final = "cf86d53ae72698bb12ff0d9b020a4876ff0433b70d99b8dab39eba7ceacac801"
NROWS, COORD_SCALE, EXPONENT, DEGREE_CUTOFF = 49, 10**14, 8, 41
SHRINK = 10**EXPONENT
DEN = 5 * COORD_SCALE * SHRINK
PAIRS = tuple(combinations(range(5), 2))
DIR = tuple((i,) for i in range(5)) + PAIRS + PAIRS
LABELS = tuple(
    ("p" if i < 5 else "d" if i < 15 else "s") + "".join(map(str, entry))
    for i, entry in enumerate(DIR)
)
# V = 5D: projected vertices, oriented differences, projected sums.
V = tuple(
    tuple(
        5 * (k == entry[0]) - 1 if i < 5
        else 5 * ((k == entry[0]) - (k == entry[1])) if i < 15
        else 5 * (k in entry) - 2
        for k in range(5)
    )
    for i, entry in enumerate(DIR)
)
Vec = tuple[int, ...]
Mid = tuple[Vec, ...]


class Inputs(TypedDict):
    degrees: list[int]
    counts: list[int]
    exponent: int
    labels: list[str]


class Witness(TypedDict):
    r: int
    contacts: list[list[int]]
    cells: list[int]
    ends: list[list[int]]


def require(ok: bool, why: str) -> None:
    if not ok:
        raise ValueError(why)


def int_vec(v: list[int]) -> bool:
    return type(v) is list and len(v) == 5 and all(type(t) is int for t in v)


def check_axes(labels: list[str]) -> None:
    require(tuple(labels) == LABELS and len(set(labels)) == 25, "direction labels/order")
    norms = tuple(sum(t*t for t in v) for v in V)
    require(norms == (20,)*5 + (50,)*10 + (30,)*10, "direction norms")
    require(all(sum(v) == 0 for v in V), "direction hyperplane")
    for i, j in combinations(range(25), 2):
        require(sum(x*y for x, y in zip(V[i], V[j], strict=True))**2 < norms[i]*norms[j],
                "direction axes distinct modulo sign")


def check_inputs(meta: Inputs) -> None:
    require(type(meta["exponent"]) is int and meta["exponent"] == EXPONENT,
            "contraction exponent")
    check_axes(meta["labels"])
    degrees, counts = meta["degrees"], meta["counts"]
    require(len(degrees) == len(set(degrees)) == 7, "degree count/distinctness")
    require(all(type(k) is int and 1 <= k <= DEGREE_CUTOFF for k in degrees), "degree cutoff")
    require(all(k % 2 == 1 for k in degrees), "degree parity")
    require(len(counts) == NROWS and all(type(c) is int and 0 <= c <= 5 for c in counts),
            "count range/shape")


def decode_raw(blob: bytes) -> list[list[list[int]]]:
    require(sha256(blob).hexdigest() == RAW_SHA256, "raw SHA-256")
    raw: list[list[list[int]]] = json.loads(blob)
    require(len(raw) == NROWS, "raw row count")
    return raw


def check_midpoint(raw: list[list[int]], mid: Mid) -> None:
    # Zero sum + the four contracted coordinate differences uniquely fix the projection.
    require(len(mid) == len(V), "midpoint direction count")
    for src, a in zip(raw, mid, strict=True):
        require(len(a) == 5 and sum(a) == 0, "midpoint hyperplane")
        require(all(a[k]-a[0] == 5*(SHRINK-1)*(src[k]-src[0]) for k in range(1, 5)),
                "midpoint contraction")


def midpoint(raw: list[list[int]]) -> Mid:
    require(len(raw) == len(V) and all(int_vec(v) for v in raw), "raw direction shape")
    mid = tuple(tuple((SHRINK-1)*(5*r-sum(row)) for r in row) for row in raw)
    check_midpoint(raw, mid)
    return mid


def load(blob: bytes) -> tuple[Inputs, list[list[list[int]]], list[Witness]]:
    meta: Inputs = json.loads((HERE/"inputs.json").read_text())
    check_inputs(meta)
    raw = decode_raw(blob)
    witnesses: list[Witness] = json.loads((HERE/"witness.json").read_text())
    require(len(witnesses) == len(raw), "witness row count")
    return meta, raw, witnesses
