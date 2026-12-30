"""One replay for the obstruction threshold, free optimum and independent-lift repair."""

import json
from fractions import Fraction as Q
from math import isqrt

from dsatur import audit
from exact import ROOT, check, decode, scalar
from repair import certify, frames


def floor(q: Q, d: int = 10**9) -> int:
    return isqrt(q.numerator * d * d // q.denominator)


def evaluate() -> None:
    bank = json.loads((ROOT / "tests.json").read_text())
    free = json.loads((ROOT / "free.json").read_text())
    repairs = json.loads((ROOT / "repair.json").read_text())
    assert len(bank) == 29 and bank.keys() == free.keys() == repairs.keys()
    header = "| Case | n | Frames | r | Min weight | Forced ≥ | Free optimum¹ | Lift ≤ |"
    lines = [header, "|---|---:|---:|---:|---:|---:|---:|---:|"]
    count = 0
    for name, row in bank.items():
        case = decode(row)
        x = case.p + case.x
        lo, _ = check(case)
        o, _ = audit(row, free[name])
        if lo == 1 and len(case.frames) > 1:
            count += 1
        for op, record in repairs[name].items():
            if record is None:
                continue
            desc, b, h = record
            w = next(w for d, w in frames(case.p, op) if d == desc)
            v = certify(x, w, b)
            assert floor(v, 10**7) + 1 == h and v < Q(19, 20) ** 2
        h = repairs[name]["replace"][2]
        r = scalar(case.p[0], case.p[0])
        lines.append(
            f"| {name} | {len(x)} | {len(case.frames)} | {float(r):.9f} | {float(min(case.weights)):.6f} | {floor(lo) / 1e9:.9f} | {o / 1e7:.7f} | {h / 1e7:.7f} |"
        )
        if name == "compact-1":
            assert lo == 1 and len(x) == 58 and len(case.frames) == 14 and o == 7394009
    assert count == 6
    lines.extend(
        [
            "",
            "¹ Lower endpoint rounded down. The exact free optimum is the square root of the squared distance at the two indices in free.json; add 0.0000001 for a strict upper bound. Radii and weights rounded for display. Case names describe warm starts, not constraints on the final shapes.",
        ]
    )
    file = ROOT / "TABLE.md"
    raw = "\n".join(lines) + "\n"
    if file.exists():
        assert file.read_text() == raw
    else:
        file.write_text(raw)
    print(
        len(bank),
        "entries,",
        count,
        "unit joint blockers. All free optima and replacement bounds replayed.",
    )


if __name__ == "__main__":
    evaluate()
