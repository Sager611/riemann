"""Aggregate stored checks. Units of 10^-7, no tolerance fits."""

import json

from core import ROOT, M
from sample import known

LABELS = [
    "Contact copies + one",
    "Medoids",
    "Farthest-first (best of six)",
    "Chosen five sample sites",
    "Initial affine fit",
    "Fitted affine",
    "Regular fan, moved",
    "Regular fan, centred",
]


def summary() -> None:
    cases = []
    for f in known():
        values = json.loads((ROOT / "exact" / (f.stem + ".json")).read_text())
        v = values["train"]
        cases.append(
            (f.stem, [v[0], v[1], min(v[2:8]), *v[8:]], values["extended"], values["apex"])
        )
    assert len(cases) == 189
    print("| Rule | Worst fit | Worst extended + sites | Worst fit sample |")
    print("|---|---:|---:|---|")
    for j, label in enumerate(LABELS):
        worst = max(cases, key=lambda row: row[1][j])
        k = [3, 5, 6, 7].index(j) if j in (3, 5, 6, 7) else -1
        score = f"{max(row[2][k] for row in cases) / M:.7f}" if k >= 0 else "—"
        print(f"| {label} | {worst[1][j] / M:.7f} | {score} | {worst[0]} |")
    print("\nApex maxima", *(max(row[3][j] for row in cases) / M for j in (0, 1)))
    for k in (0, 1, 2, 3):
        case = max(cases, key=lambda row: row[2][k])
        print(k, case[0], case[2][k] / M)


if __name__ == "__main__":
    summary()
